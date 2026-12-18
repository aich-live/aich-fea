// Integrate surface loads and inertia using bilinear interpolation.
// Use identical strain operators for tangent and internal forces.
use super::*;

pub(crate) fn validate_geometry(m: &Model) -> Result<(), Error> {
    for s in &m.shells {
        Face::new(m, s)?;
    }
    Ok(())
}
fn product(a: Strain, b: Strain) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
pub(crate) fn assemble(m: &Model, f: &mut Factor) -> Result<(), Error> {
    for s in &m.shells {
        let face = Face::new(m, s)?;
        let mut k = [[0.; 24]; 24];
        for q in GAUSS {
            let (b, d) = face.strains(q);
            for (row, x) in k.iter_mut().zip(b) {
                let v = face.stress(x);
                for (entry, y) in row.iter_mut().zip(b) {
                    *entry += d * product(v, y);
                }
            }
        }
        for (i, row) in k.into_iter().enumerate() {
            for (j, x) in row.into_iter().enumerate() {
                if x != 0. {
                    f.add(face.dof(i), face.dof(j), x);
                }
            }
        }
    }
    Ok(())
}
pub(crate) fn recover(
    m: &Model,
    u: &[Six],
    out: &mut [Six],
    scale: f64,
) -> Result<Vec<[[f64; 8]; 5]>, Error> {
    let mut results = Vec::new();
    for s in &m.shells {
        let face = Face::new(m, s)?;
        let response = |b: [Strain; 24]| {
            face.stress(from_fn(|k| {
                b.iter()
                    .enumerate()
                    .map(|(i, row)| row[k] * u[s.nodes[i / 6]][i % 6])
                    .sum()
            }))
        };
        for q in GAUSS {
            let (b, d) = face.strains(q);
            let stress = response(b);
            for (i, row) in b.into_iter().enumerate() {
                out[s.nodes[i / 6]][i % 6] += scale * d * product(row, stress);
            }
        }
        results.push(from_fn(|i| {
            let q = if i == 0 { [0., 0.] } else { CORNERS[i - 1] };
            let stress = response(face.strains(q).0);
            from_fn(|j| stress[j])
        }));
    }
    Ok(results)
}
pub(crate) fn loads(m: &Model, terms: &[(usize, f64)], rhs: &mut [Six]) -> Result<(), Error> {
    let mut p = vec![[0.; 4]; m.shells.len()];
    let mut g = [0.; 3];
    for &(i, k) in terms {
        let case = &m.cases[i];
        for (a, b) in g.iter_mut().zip(case.gravity) {
            *a += k * b;
        }
        for &(j, v) in &case.pressures {
            require(
                j < p.len() && v.iter().all(|x| x.is_finite()),
                "invalid pressure",
            )?;
            for (a, b) in p[j].iter_mut().zip(v) {
                *a += k * b;
            }
        }
    }
    for (s, values) in m.shells.iter().zip(p) {
        let face = Face::new(m, s)?;
        for q in GAUSS {
            let n = shape(q).map(|x| x[0]);
            let pressure = n.into_iter().zip(values).map(|(a, b)| a * b).sum::<f64>();
            let d = face.jac(q).2;
            for (i, h) in s.nodes.into_iter().zip(n) {
                for (j, a) in g.into_iter().enumerate() {
                    rhs[i][j] +=
                        d * h * (pressure * face.axes[2][j] + a * s.thickness * face.mat.density);
                }
            }
        }
    }
    Ok(())
}
pub(crate) fn mass(m: &Model, u: &[Six], y: &mut [Six]) {
    for s in &m.shells {
        let face = Face::new(m, s).expect("validated shell");
        for q in GAUSS {
            let n = shape(q).map(|x| x[0]);
            let d = face.jac(q).2 * s.thickness * face.mat.density;
            let v: Six = from_fn(|j| s.nodes.into_iter().zip(n).map(|(i, h)| h * u[i][j]).sum());
            let z = face.axes[2];
            let spin = dot(z, from_fn(|j| v[j + 3]));
            for (i, h) in s.nodes.into_iter().zip(n) {
                for j in 0..3 {
                    y[i][j] += d * h * v[j];
                    y[i][j + 3] += d * h * s.thickness.powi(2) / 12. * (v[j + 3] - spin * z[j]);
                }
            }
        }
    }
}

// Lower edge nodal actions including the consistent body load.
pub(crate) fn edge(m: &Model, s: &Shell, u: &[Six], gravity: Three) -> Result<[Six; 2], Error> {
    let face = Face::new(m, s)?;
    let mut out = [[0.; 6]; 2];
    for q in GAUSS {
        let (b, d) = face.strains(q);
        let stress = face.stress(from_fn(|k| {
            b.iter()
                .enumerate()
                .map(|(i, row)| row[k] * u[s.nodes[i / 6]][i % 6])
                .sum()
        }));
        for (i, row) in b.into_iter().take(12).enumerate() {
            out[i / 6][i % 6] += d * product(row, stress);
        }
        for (row, n) in out.iter_mut().zip(shape(q)) {
            for (a, g) in row.iter_mut().zip(gravity) {
                *a -= d * n[0] * s.thickness * face.mat.density * g;
            }
        }
    }
    Ok(out)
}
