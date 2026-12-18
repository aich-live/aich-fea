// Flat bilinear shells in an element-attached Cartesian frame.
// Interpolate covariant transverse shear between opposing edge midpoints.
use crate::*;
mod assembly;
mod geometric;
pub(super) use assembly::{assemble, edge, loads, mass, recover, validate_geometry};
pub(crate) use geometric::{tangent, Tangent};

const CORNERS: [[f64; 2]; 4] = [[-1., -1.], [1., -1.], [1., 1.], [-1., 1.]];
const G: f64 = 0.5773502691896258;
const GAUSS: [[f64; 2]; 4] = [[-G, -G], [G, -G], [G, G], [-G, G]];
type Row = [f64; 24];
type Strain = [f64; 9];
struct Face<'a> {
    s: &'a Shell,
    mat: &'a Material,
    axes: [Three; 3],
    xy: [[f64; 2]; 4],
}
fn shape([r, t]: [f64; 2]) -> [Three; 4] {
    CORNERS.map(|[a, b]| {
        [
            (1. + a * r) * (1. + b * t) / 4.,
            a * (1. + b * t) / 4.,
            b * (1. + a * r) / 4.,
        ]
    })
}
impl<'a> Face<'a> {
    fn new(m: &'a Model, s: &'a Shell) -> Result<Self, Error> {
        require(
            s.nodes.iter().all(|&i| i < m.nodes.len()) && s.material < m.materials.len(),
            "invalid shell index",
        )?;
        require(
            [s.thickness, s.kx_mod, s.ky_mod]
                .iter()
                .all(|&x| x > 0. && x.is_finite()),
            "invalid shell property",
        )?;
        let origin = m.nodes[s.nodes[0]].xyz;
        let p = s.nodes.map(|i| from_fn(|j| m.nodes[i].xyz[j] - origin[j]));
        let (x, l) = unit(p[1])?;
        let z = unit(cross(x, p[3]))?.0;
        let y = cross(z, x);
        let xy = p.map(|v| [dot(v, x), dot(v, y)]);
        let tol = 1e-10 * l.max(xy[3][1]);
        require(dot(p[2], z).abs() <= tol, "warped shell")?;
        if s.plate {
            require(
                xy[3][0].abs() <= tol
                    && (xy[2][0] - l).abs() <= tol
                    && (xy[2][1] - xy[3][1]).abs() <= tol,
                "nonrectangular plate",
            )?;
        }
        let face = Self {
            s,
            mat: &m.materials[s.material],
            axes: [x, y, z],
            xy,
        };
        for q in CORNERS {
            let d = face.jac(q).2;
            require(d > 0. && d.is_finite(), "invalid shell Jacobian")?;
        }
        Ok(face)
    }
    fn jac(&self, q: [f64; 2]) -> ([f64; 2], [f64; 2], f64) {
        let n = shape(q);
        let tangent =
            |k: usize| from_fn(|j: usize| (0..4).map(|i| self.xy[i][j] * n[i][k]).sum::<f64>());
        let a: [f64; 2] = tangent(1);
        let b: [f64; 2] = tangent(2);
        (a, b, a[0] * b[1] - a[1] * b[0])
    }
    fn edge(&self, q: [f64; 2], k: usize) -> Row {
        let n = shape(q);
        let (a, b, _) = self.jac(q);
        let [x, y] = if k == 1 { a } else { b };
        let [ex, ey, ez] = self.axes;
        from_fn(|i| {
            let j = i % 3;
            if i % 6 < 3 {
                ez[j] * n[i / 6][k]
            } else {
                (x * ey[j] - y * ex[j]) * n[i / 6][0]
            }
        })
    }
    fn strains(&self, [r, t]: [f64; 2]) -> ([Strain; 24], f64) {
        let (a, b, d) = self.jac([r, t]);
        let grad = |u: f64, v: f64| [(b[1] * u - a[1] * v) / d, (a[0] * v - b[0] * u) / d];
        let n = shape([r, t]);
        let bottom = self.edge([0., -1.], 1);
        let top = self.edge([0., 1.], 1);
        let left = self.edge([-1., 0.], 2);
        let right = self.edge([1., 0.], 2);
        let [ex, ey, ez] = self.axes;
        let rows = from_fn(|i| {
            let [h, u, v] = n[i / 6];
            let [x, y] = grad(u, v);
            let j = i % 3;
            let (p, q) = (ex[j], ey[j]);
            let [sx, sy] = grad(
                ((1. - t) * bottom[i] + (1. + t) * top[i]) / 2.,
                ((1. - r) * left[i] + (1. + r) * right[i]) / 2.,
            );
            if i % 6 < 3 {
                [
                    x * p,
                    y * q,
                    y * p + x * q,
                    0.,
                    0.,
                    0.,
                    sx,
                    sy,
                    (y * p - x * q) / 2.,
                ]
            } else {
                [0., 0., 0., x * q, -y * p, y * q - x * p, sx, sy, h * ez[j]]
            }
        });
        (rows, d)
    }
    fn stress(&self, [a, b, c, x, y, z, u, v, w]: Strain) -> Strain {
        let m = self.mat;
        let t = self.s.thickness;
        let (kx, ky) = (self.s.kx_mod, self.s.ky_mod);
        let h = m.nu * libm::sqrt(kx * ky);
        let e = m.e * t / (1. - m.nu * m.nu);
        let g = m.g * t;
        let r = t * t / 12.;
        [
            e * (kx * a + h * b),
            e * (ky * b + h * a),
            g * c,
            e * r * (kx * x + h * y),
            e * r * (ky * y + h * x),
            g * r * z,
            g * u * 5. / 6.,
            g * v * 5. / 6.,
            g * w * 1e-4,
        ]
    }
    fn dof(&self, i: usize) -> usize {
        self.s.nodes[i / 6] * 6 + i % 6
    }
}
