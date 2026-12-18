// Local stiffness, coordinate transformations and end releases.
// Save each eliminated equation to recover the member-side displacement.
use crate::{model::*, sparse::Factor};
use std::array::from_fn;

pub type Vector = [f64; 12];
type Matrix = [Vector; 12];
type Basis = [Three; 3];

pub fn cross([a, b, c]: Three, [x, y, z]: Three) -> Three {
    [b * z - c * y, c * x - a * z, a * y - b * x]
}
pub(crate) fn dot(a: Three, b: Three) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub(crate) fn unit(a: Three) -> Result<(Three, f64), Error> {
    let length = libm::sqrt(dot(a, a));
    require(length.is_finite() && length > 0., "invalid length or axis")?;
    Ok((a.map(|x| x / length), length))
}
fn basis(m: &Model, e: &Member) -> Result<(Basis, f64), Error> {
    let [a, b] = e.nodes.map(|i| m.nodes[i].xyz);
    let (x, l) = unit(from_fn(|i| b[i] - a[i]))?;
    let reference = e.reference.unwrap_or(if x[1].abs() > 0.999999 {
        [0., 0., 1.]
    } else {
        [0., 1., 0.]
    });
    let (z, size) = unit(cross(x, unit(reference)?.0))?;
    require(
        size > 1e-12 && e.roll.is_finite(),
        "parallel reference or invalid roll",
    )?;
    let y = cross(z, x);
    let (s, c) = (libm::sin(e.roll), libm::cos(e.roll));
    Ok((
        [
            x,
            from_fn(|i| c * y[i] + s * z[i]),
            from_fn(|i| c * z[i] - s * y[i]),
        ],
        l,
    ))
}

fn stiffness(l: f64, [ea, gj, ey, ez]: [f64; 4], phi: [f64; 2]) -> Matrix {
    let mut k = [[0.; 12]; 12];
    for (i, v) in [(0, ea / l), (3, gj / l)] {
        k[i][i] = v;
        k[i + 6][i + 6] = v;
        k[i][i + 6] = -v;
        k[i + 6][i] = -v;
    }
    for (ids, ei, sign) in [([1, 5, 7, 11], ez, 1.), ([2, 4, 8, 10], ey, -1.)] {
        let t = phi[ids[0] - 1];
        let d = ei / l / (1. + t);
        let b = sign * 6. * d / l;
        let a = 12. * d / l / l;
        let block = [
            [a, b, -a, b],
            [b, (4. + t) * d, -b, (2. - t) * d],
            [-a, -b, a, -b],
            [b, (2. - t) * d, -b, (4. + t) * d],
        ];
        for (i, row) in ids.into_iter().zip(block) {
            for (j, v) in ids.into_iter().zip(row) {
                k[i][j] = v;
            }
        }
    }
    k
}

pub struct Element {
    pub nodes: [usize; 2],
    pub l: f64,
    pub rigidity: [f64; 4],
    arms: [f64; 2],
    axes: Basis,
    pub axial: f64,
    pub shear: [f64; 2],
    pub phi: [f64; 2],
    polar: f64,
    k: Matrix,
    eliminated: Vec<(usize, Vector)>,
}
impl Element {
    pub fn new(m: &Model, e: &Member, axial: f64) -> Result<Self, Error> {
        require(
            e.nodes.iter().all(|&i| i < m.nodes.len())
                && e.material < m.materials.len()
                && e.section < m.sections.len(),
            "bad member index",
        )?;
        let (axes, l) = basis(m, e)?;
        let [a, b] = e.offsets;
        let l = l - a - b;
        require(a >= 0. && b >= 0. && l > 0., "invalid offsets")?;
        let mat = &m.materials[e.material];
        let s = &m.sections[e.section];
        let rigidity = [mat.e * s.a, mat.g * s.j, mat.e * s.iy, mat.e * s.iz];
        let shear = compliance(e, mat.g)?;
        let (rigidity, axial) = if let Some(k) = e.axial_spring {
            require(
                k.is_finite() && k > 0. && e.shear_areas.is_none(),
                "invalid axial spring",
            )?;
            ([k * l, 0., 0., 0.], 0.)
        } else {
            (rigidity, if e.inactive { 0. } else { axial })
        };
        let phi = from_fn(|i| 12. * rigidity[3 - i] * shear[i] / l / l);
        let mut k = stiffness(l, rigidity, phi);
        if axial != 0. {
            geometric(&mut k, l, axial, (s.iy + s.iz) / s.a);
        }
        let eliminated = release(&mut k, e)?;
        if e.inactive {
            k = [[0.; 12]; 12];
        }
        Ok(Self {
            shear,
            phi,
            arms: [a, -b],
            nodes: e.nodes,
            l,
            rigidity,
            axes,
            axial,
            polar: (s.iy + s.iz) / s.a,
            k,
            eliminated,
        })
    }
    pub fn local(&self, v: Three) -> Three {
        self.axes.map(|a| dot(a, v))
    }
    pub fn global(&self, mut v: Vector) -> Vector {
        for (i, r) in [0, 6].into_iter().zip(self.arms) {
            v[i + 5] += r * v[i + 1];
            v[i + 4] -= r * v[i + 2];
        }
        from_fn(|i| (0..3).map(|j| self.axes[j][i % 3] * v[i / 3 * 3 + j]).sum())
    }
    pub fn dof(&self, i: usize) -> usize {
        self.nodes[i / 6] * 6 + i % 6
    }
    pub fn coordinates(&self, u: &[Six]) -> Vector {
        let mut d: Vector = from_fn(|i| {
            let v = &u[self.nodes[i / 6]];
            dot(self.axes[i % 3], from_fn(|j| v[i % 6 / 3 * 3 + j]))
        });
        for (i, r) in [0, 6].into_iter().zip(self.arms) {
            d[i + 1] += r * d[i + 5];
            d[i + 2] -= r * d[i + 4];
        }
        d
    }
    pub fn initial(&self, u: &[Six], n: f64) -> Vector {
        let mut g = [[0.; 12]; 12];
        geometric(&mut g, self.l, n, self.polar);
        let mut d = self.coordinates(u);
        self.restore(&mut d, [0.; 12]);
        let mut f = g.map(|row| product(row, d));
        self.condense(&mut f);
        f
    }
    pub fn assemble(&self, f: &mut Factor) {
        for i in 0..12 {
            let row = self.global(from_fn(|j| {
                (0..3)
                    .map(|a| {
                        let p = i / 3 * 3 + a;
                        let r = self.arms[i / 6];
                        let extra = match p % 6 {
                            4 => -r * self.k[p - 2][j],
                            5 => r * self.k[p - 4][j],
                            _ => 0.,
                        };
                        self.axes[a][i % 3] * (self.k[p][j] + extra)
                    })
                    .sum()
            }));
            for (j, v) in row.into_iter().enumerate() {
                f.add(self.dof(i), self.dof(j), v);
            }
        }
    }
    pub fn condense(&self, p: &mut Vector) -> Vector {
        let mut offsets = [0.; 12];
        for &(i, row) in &self.eliminated {
            offsets[i] = p[i] / row[i];
            for (v, a) in p.iter_mut().zip(row) {
                *v -= a * offsets[i];
            }
            p[i] = 0.;
        }
        offsets
    }
    pub fn recover(&self, u: &[Six], p: Vector, offsets: Vector) -> (Vector, Vector) {
        let mut d = self.coordinates(u);
        let ends = from_fn(|i| product(self.k[i], d) - p[i]);
        self.restore(&mut d, offsets);
        (d, ends)
    }
    pub fn elastic(&self, d: Vector, mut f: Vector) -> Vector {
        if self.axial != 0. {
            let mut kg = [[0.; 12]; 12];
            geometric(&mut kg, self.l, self.axial, self.polar);
            for (v, row) in f.iter_mut().zip(kg) {
                *v -= product(row, d);
            }
        }
        f
    }
    pub fn restore(&self, d: &mut Vector, offsets: Vector) {
        for &(i, row) in self.eliminated.iter().rev() {
            d[i] = 0.;
            d[i] = offsets[i] - product(row, *d) / row[i];
        }
    }
}
fn product(a: Vector, b: Vector) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

// Integral of the initial force times the displacement gradient products.
fn geometric(k: &mut Matrix, l: f64, n: f64, polar: f64) {
    let scale = n / l;
    for (i, c) in [(0, 1.), (3, polar)] {
        for j in [i, i + 6] {
            k[j][j] += scale * c;
            k[j][2 * i + 6 - j] -= scale * c;
        }
    }
    for (ids, h) in [([1, 5, 7, 11], l), ([2, 4, 8, 10], -l)] {
        let b = h / 10.;
        let c = l * l / 30.;
        let block = [
            [1.2, b, -1.2, b],
            [b, 4. * c, -b, -c],
            [-1.2, -b, 1.2, -b],
            [b, -c, -b, 4. * c],
        ];
        for (i, row) in ids.into_iter().zip(block) {
            for (j, v) in ids.into_iter().zip(row) {
                k[i][j] += scale * v;
            }
        }
    }
}

fn release(k: &mut Matrix, e: &Member) -> Result<Vec<(usize, Vector)>, Error> {
    let mut eliminated = Vec::new();
    let scale: Vector = from_fn(|i| k[i][i]);
    for (p, &released) in e.releases.iter().enumerate() {
        if !released {
            continue;
        }
        let row = k[p];
        if row[p] <= 1e-12 * scale[p] {
            return Err(singular(e.nodes[p / 6] * 6 + p % 6));
        }
        eliminated.push((p, row));
        for (i, r) in k.iter_mut().enumerate() {
            for (j, v) in r.iter_mut().enumerate() {
                if i == p || j == p {
                    *v = 0.;
                } else {
                    *v -= row[i] * row[j] / row[p];
                }
            }
        }
    }
    Ok(eliminated)
}
fn compliance(e: &Member, g: f64) -> Result<[f64; 2], Error> {
    if e.axial_spring.is_some() {
        require(
            !e.releases.contains(&true) && e.offsets == [0.; 2],
            "invalid spring end conditions",
        )?;
    }
    if e.tension_only || e.compression_only {
        require(
            !e.releases[0] && !e.releases[6] && e.tension_only != e.compression_only,
            "invalid unilateral member",
        )?;
    }
    let Some(areas) = e.shear_areas else {
        return Ok([0.; 2]);
    };
    require(
        areas.iter().all(|x| x.is_finite() && *x > 0.),
        "invalid shear areas",
    )?;
    Ok(areas.map(|x| 1. / (g * x)))
}
