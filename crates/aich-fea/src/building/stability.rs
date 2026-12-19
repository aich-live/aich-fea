// Symmetric Rayleigh-Ritz projection in the elastic energy metric.
// Retain signed initial stresses from all segments.
use super::*;
use crate::modal::{add, diagonalize, inner, scale, Projection};
type Field = Vec<Six>;
#[derive(serde::Serialize, Debug)]
pub struct BucklingMode {
    pub factor: f64,
    pub shape: Field,
}
type Pair = (Field, Field);
fn extend(f: &Factor, block: Vec<Field>, result: &mut Vec<Pair>) {
    let expanding = !result.is_empty();
    for mut p in block {
        // Remove the large components before solving to avoid cancellation in u.
        if expanding {
            for (v, r) in result.iter() {
                let a = inner(&p, v);
                add(&mut p, -a, r);
            }
        }
        let mut u = f.solve(&p);
        let first = inner(&p, &u);
        for _ in usize::from(expanding)..2 {
            for (v, r) in result.iter() {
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
}
fn extract(q: &[Pair], g: &[Field], n: usize, a: Vec<Vec<f64>>) -> Option<Vec<BucklingMode>> {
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
    let (state, axial) = analyze(m, &es, &f, name, &terms, &[], None)?;
    let tangent = shell::tangent(m, &state.displacements)?;
    if tangent.is_empty() && !axial.iter().any(|&x| x < 0.) {
        return Err(Error::NoCompression { name: name.clone() });
    }
    require(n > 0 && n <= 6 * m.nodes.len(), "invalid mode count")?;
    let apply = |u: &Field| {
        let mut p = vec![[0.; 6]; u.len()];
        for (e, &a) in es.iter().zip(&axial) {
            scatter(&mut p, e, e.initial(u, -a));
        }
        for t in &tangent {
            t.apply(u, &mut p, -1.);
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
    };
    let free = m.nodes.iter().flat_map(|v| v.fixed).filter(|v| !v).count();
    if free >= 96 && n <= 8 {
        if let Some(modes) = krylov(&f, seeds(m, n), n, apply) {
            return Ok(modes);
        }
    }
    let mut block = seeds(m, 2 * n + 6);
    for _ in 0..200 {
        let mut q = Vec::new();
        extend(&f, block, &mut q);
        require(q.len() >= n, "insufficient buckling modes")?;
        block = q.iter().map(|(u, _)| apply(u)).collect();
        let a = Projection::default().update(q.len(), |i, j| inner(&q[i].0, &block[j]));
        if let Some(modes) = extract(&q, &block, n, a) {
            return Ok(modes);
        }
    }
    Err(Error::NonConvergence {
        name: name.clone(),
        iterations: 200,
    })
}

fn krylov(
    f: &Factor,
    starts: Vec<Field>,
    n: usize,
    apply: impl Fn(&Field) -> Field,
) -> Option<Vec<BucklingMode>> {
    let mut q = Vec::new();
    let mut g = Vec::new();
    let mut projection: Vec<Vec<f64>> = Vec::new();
    // A fresh chain for each requested mode can reveal repeated eigenvalues.
    // Retain earlier chains and recheck all leading pairs at every extraction.
    for (index, mut p) in starts.into_iter().enumerate() {
        let first = q.len();
        loop {
            let old = q.len();
            if old >= 128 {
                return None;
            }
            extend(f, vec![p], &mut q);
            if q.len() == old {
                return None;
            }
            p = apply(&q[old].0);
            let mut row = Vec::with_capacity(old + 1);
            for ((v, _), prev) in q.iter().zip(&mut projection) {
                let entry = inner(v, &p);
                prev.push(entry);
                row.push(entry);
            }
            row.push(inner(&q[old].0, &p));
            projection.push(row);
            g.push(p.clone());
            if !(q.len() - first).is_multiple_of(8) {
                continue;
            }
            if let Some(modes) = extract(&q, &g, n, projection.clone()) {
                if index + 1 == n {
                    return Some(modes);
                }
                break;
            }
        }
    }
    None
}

fn seeds(m: &Model, n: usize) -> Vec<Field> {
    let mut seed = 12345_u64;
    (0..n)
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
