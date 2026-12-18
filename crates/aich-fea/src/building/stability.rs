// Symmetric Rayleigh-Ritz projection in the elastic energy metric.
// Retain signed initial stresses from all segments.
use super::*;
use crate::modal::{add, diagonalize, inner, scale};
type Field = Vec<Six>;
#[derive(serde::Serialize, Debug)]
pub struct BucklingMode {
    pub factor: f64,
    pub shape: Field,
}
fn basis(f: &Factor, block: Vec<Field>) -> Vec<(Field, Field)> {
    let mut result: Vec<(Field, Field)> = Vec::new();
    for mut p in block {
        let mut u = f.solve(&p);
        let first = inner(&p, &u);
        for _ in 0..2 {
            for (v, r) in &result {
                let a = inner(&p, v);
                add(&mut p, -a, r);
                add(&mut u, -a, v);
            }
        }
        let norm = inner(&p, &u);
        if norm > 1e-22 * first && norm > 0. {
            let s = 1. / libm::sqrt(norm);
            scale(&mut u, s);
            scale(&mut p, s);
            result.push((u, p));
        }
    }
    result
}
fn extract(q: &[(Field, Field)], g: &[Field], n: usize) -> Option<Vec<BucklingMode>> {
    let a = q
        .iter()
        .map(|(u, _)| g.iter().map(|p| inner(u, p)).collect())
        .collect();
    let mut modes = Vec::new();
    for (mu, c) in diagonalize(a).into_iter().take(n) {
        if mu <= 0. || !mu.is_finite() {
            return None;
        }
        let mut shape = vec![[0.; 6]; g[0].len()];
        let mut r = shape.clone();
        let mut force = r.clone();
        for (((u, p), h), v) in q.iter().zip(g).zip(c) {
            add(&mut shape, v, u);
            add(&mut force, v * mu, p);
            add(&mut r, v, h);
        }
        add(&mut r, -1., &force);
        if inner(&r, &r) > 1e-16 * inner(&force, &force) {
            return None;
        }
        let peak = *shape
            .iter()
            .flatten()
            .max_by(|a, b| a.abs().total_cmp(&b.abs()))?;
        scale(&mut shape, 1. / peak);
        modes.push(BucklingMode {
            factor: 1. / mu,
            shape,
        });
    }
    Some(modes)
}
pub fn buckling(m: &Model, n: usize) -> Result<Vec<BucklingMode>, Error> {
    let mesh = Mesh::new(m)?;
    let m = &mesh.model;
    let (es, f) = assemble(m, &vec![0.; m.members.len()])?;
    let (name, terms) = combination(m)?;
    let (_, axial) = analyze(m, &es, &f, name, &terms)?;
    if !axial.iter().any(|&x| x < 0.) {
        return Err(Error::NoCompression { name: name.clone() });
    }
    require(n > 0 && n <= 6 * m.nodes.len(), "invalid mode count")?;
    let mut block = seeds(m, n);
    for _ in 0..200 {
        let q = basis(&f, block);
        require(q.len() >= n, "insufficient buckling modes")?;
        block = q
            .iter()
            .map(|(u, _)| {
                let mut p = vec![[0.; 6]; u.len()];
                for (e, &a) in es.iter().zip(&axial) {
                    scatter(&mut p, e, e.initial(u, -a));
                }
                building::reduce(&f.map, &mut p);
                for (row, node) in p.iter_mut().zip(&m.nodes) {
                    for (v, fixed) in row.iter_mut().zip(node.fixed) {
                        if fixed {
                            *v = 0.;
                        }
                    }
                }
                p
            })
            .collect();
        if let Some(modes) = extract(&q, &block, n) {
            return Ok(modes);
        }
    }
    Err(Error::NonConvergence {
        name: name.clone(),
        iterations: 200,
    })
}

fn seeds(m: &Model, n: usize) -> Vec<Field> {
    let mut seed = 12345_u64;
    (0..2 * n + 6)
        .map(|_| {
            m.nodes
                .iter()
                .map(|node| {
                    node.fixed.map(|fixed| {
                        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                        if fixed {
                            0.
                        } else {
                            seed as i64 as f64 / i64::MAX as f64
                        }
                    })
                })
                .collect()
        })
        .collect()
}

type Reference<'a> = (&'a String, Vec<(usize, f64)>);
fn combination(m: &Model) -> Result<Reference<'_>, Error> {
    let (name, terms) = if m.combinations.is_empty() {
        let c = m
            .cases
            .get(m.combination)
            .ok_or(Error::Invalid("missing case".into()))?;
        (&c.name, vec![(m.combination, 1.)])
    } else {
        let c = m
            .combinations
            .get(m.combination)
            .ok_or(Error::Invalid("missing combination".into()))?;
        (&c.name, c.factors.clone())
    };
    Ok((name, terms))
}
