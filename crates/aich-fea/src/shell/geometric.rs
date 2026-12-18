// Initial stress energy of the transverse displacement gradient.
// Integrate membrane resultants in the undeformed local plane.
use super::*;

pub(crate) struct Tangent {
    nodes: [usize; 4],
    normal: Three,
    k: [[f64; 4]; 4],
}

pub(crate) fn tangent(m: &Model, u: &[Six]) -> Result<Vec<Tangent>, Error> {
    m.shells
        .iter()
        .map(|s| {
            let face = Face::new(m, s)?;
            let mut k = [[0.; 4]; 4];
            for q in GAUSS {
                let (b, d) = face.strains(q);
                let stress = face.stress(from_fn(|j| {
                    b.iter()
                        .enumerate()
                        .map(|(i, v)| v[j] * u[s.nodes[i / 6]][i % 6])
                        .sum()
                }));
                let (a, c, _) = face.jac(q);
                let grad = shape(q)
                    .map(|[_, x, y]| [(c[1] * x - a[1] * y) / d, (a[0] * y - c[0] * x) / d]);
                for (row, [x, y]) in k.iter_mut().zip(grad) {
                    for (v, [r, t]) in row.iter_mut().zip(grad) {
                        *v += d
                            * (stress[0] * x * r + stress[1] * y * t + stress[2] * (x * t + y * r));
                    }
                }
            }
            Ok(Tangent {
                nodes: s.nodes,
                normal: face.axes[2],
                k,
            })
        })
        .collect()
}

impl Tangent {
    pub(crate) fn assemble(&self, f: &mut Factor) {
        for (row, i) in self.k.iter().zip(self.nodes) {
            for (&v, j) in row.iter().zip(self.nodes) {
                for (r, a) in self.normal.iter().enumerate() {
                    for (c, b) in self.normal.iter().enumerate() {
                        if v * a * b != 0. {
                            f.add(6 * i + r, 6 * j + c, v * a * b);
                        }
                    }
                }
            }
        }
    }

    pub(crate) fn apply(&self, u: &[Six], p: &mut [Six], scale: f64) {
        let w = self
            .nodes
            .map(|i| dot(self.normal, [u[i][0], u[i][1], u[i][2]]));
        for (row, i) in self.k.iter().zip(self.nodes) {
            let v = scale * row.iter().zip(w).map(|(a, b)| a * b).sum::<f64>();
            for (x, n) in p[i].iter_mut().zip(self.normal) {
                *x += v * n;
            }
        }
    }
}
