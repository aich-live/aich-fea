// Block Krylov projection with two sweeps of modified Gram-Schmidt.
// Diagonalize only the projected inverse by symmetric plane rotations.
use crate::*;
type Field = Vec<Six>;

pub(crate) fn inner(x: &[Six], y: &[Six]) -> f64 {
    x.as_flattened()
        .iter()
        .zip(y.as_flattened())
        .map(|(a, b)| a * b)
        .sum()
}
pub(crate) fn add(x: &mut [Six], a: f64, y: &[Six]) {
    for (v, w) in x.as_flattened_mut().iter_mut().zip(y.as_flattened()) {
        *v += a * w;
    }
}
pub(crate) fn scale(x: &mut [Six], a: f64) {
    for v in x.as_flattened_mut() {
        *v *= a;
    }
}
struct Pair {
    q: Field,
    mq: Field,
}

fn extend(m: &Model, es: &[Element], block: Vec<Field>, basis: &mut Vec<Pair>) {
    for mut q in block {
        let initial = inner(&q, &mass::apply(m, es, &q));
        for _ in 0..2 {
            for v in basis.iter() {
                let a = inner(&q, &v.mq);
                add(&mut q, -a, &v.q);
            }
        }
        let mut mq = mass::apply(m, es, &q);
        let norm = inner(&q, &mq);
        if norm > initial * 1e-26 && norm.is_finite() {
            let a = 1. / libm::sqrt(norm);
            scale(&mut q, a);
            scale(&mut mq, a);
            basis.push(Pair { q, mq });
        }
    }
}
fn rotate(x: &mut f64, y: &mut f64, c: f64, s: f64) {
    (*x, *y) = (c * *x - s * *y, s * *x + c * *y);
}
pub(crate) fn diagonalize(mut a: Vec<Vec<f64>>) -> Vec<(f64, Vec<f64>)> {
    let n = a.len();
    let mut v = vec![vec![0.; n]; n];
    for (i, row) in v.iter_mut().enumerate() {
        row[i] = 1.;
    }
    for _ in 0..64 {
        let mut done = true;
        for i in 0..n {
            for j in i + 1..n {
                let b = a[i][j];
                if b.abs() <= 1e-15 * libm::sqrt((a[i][i] * a[j][j]).abs()) {
                    continue;
                }
                done = false;
                let tau = (a[j][j] - a[i][i]) / (2. * b);
                let t = tau.signum() / (tau.abs() + libm::hypot(1., tau));
                let c = 1. / libm::hypot(1., t);
                let s = t * c;
                for row in a.iter_mut().chain(&mut v) {
                    let (x, y) = row.split_at_mut(j);
                    rotate(&mut x[i], &mut y[0], c, s);
                }
                let (x, y) = a.split_at_mut(j);
                for (p, q) in x[i].iter_mut().zip(&mut y[0]) {
                    rotate(p, q, c, s);
                }
                a[i][j] = 0.;
                a[j][i] = 0.;
            }
        }
        if done {
            break;
        }
    }
    let mut eig: Vec<_> = (0..n)
        .map(|i| (a[i][i], v.iter().map(|r| r[i]).collect()))
        .collect();
    eig.sort_by(|a, b| b.0.total_cmp(&a.0));
    eig
}
// Reuse the projected leading block. Preserve both triangles for plane rotations.
#[derive(Default)]
pub(crate) struct Projection(Vec<Vec<f64>>);

impl Projection {
    pub(crate) fn update(
        &mut self,
        size: usize,
        entry: impl Fn(usize, usize) -> f64,
    ) -> Vec<Vec<f64>> {
        let old = self.0.len();
        self.0.resize_with(size, Vec::new);
        for (i, row) in self.0.iter_mut().enumerate() {
            let start = if i < old { old } else { 0 };
            row.extend((start..size).map(|j| entry(i, j)));
        }
        self.0.clone()
    }
}

fn extract(basis: &[Pair], z: &[Field], n: usize, a: Vec<Vec<f64>>) -> Option<Vec<Mode>> {
    let mut modes = Vec::new();
    for (mu, coeff) in diagonalize(a).into_iter().take(n) {
        let mut shape = vec![[0.; 6]; z[0].len()];
        let mut residual = shape.clone();
        let mut mq = shape.clone();
        for ((v, w), c) in basis.iter().zip(z).zip(coeff) {
            add(&mut shape, c, &v.q);
            add(&mut mq, c, &v.mq);
            add(&mut residual, c, w);
        }
        add(&mut residual, -mu, &shape);
        if mu <= 0.
            || !mu.is_finite()
            || inner(&residual, &residual) > 1e-18 * mu * mu * inner(&shape, &shape)
        {
            return None;
        }
        let sign = shape
            .iter()
            .flatten()
            .max_by(|a, b| a.abs().total_cmp(&b.abs()))?
            .signum();
        scale(&mut shape, sign);
        let participation: Three = from_fn(|i| sign * mq.iter().map(|r| r[i]).sum::<f64>());
        let period = std::f64::consts::TAU * libm::sqrt(mu);
        modes.push(Mode {
            frequency: 1. / period,
            period,
            shape,
            participation,
            effective_mass: participation.map(|x| x * x),
        });
    }
    Some(modes)
}

pub fn modal(m: &Model, n: usize) -> Result<Vec<Mode>, Error> {
    let mesh = Mesh::new(m)?;
    let m = &mesh.model;
    let (es, factor) = assemble(m, &vec![0.; m.members.len()])?;
    modes(m, n, &es, &factor)
}
pub(crate) fn modes(
    m: &Model,
    n: usize,
    es: &[Element],
    factor: &Factor,
) -> Result<Vec<Mode>, Error> {
    let free = m.nodes.iter().flat_map(|v| v.fixed).filter(|f| !*f).count();
    require(n > 0 && n <= free, "invalid mode count")?;
    if free >= 96 && n <= 8 {
        if let Some(result) = krylov(m, es, factor, n) {
            return Ok(result);
        }
    }
    let mut block = seeds(m, factor, free.min(2 * n + 6));
    for _ in 0..150 {
        let mut basis = Vec::new();
        extend(m, es, block, &mut basis);
        require(basis.len() >= n, "insufficient independent mass")?;
        block = basis.iter().map(|v| factor.solve(&v.mq)).collect();
        let a = Projection::default().update(basis.len(), |i, j| inner(&basis[i].mq, &block[j]));
        if let Some(modes) = extract(&basis, &block, n, a) {
            return Ok(modes);
        }
    }
    Err(Error::NonConvergence {
        name: "modal".into(),
        iterations: 150,
    })
}

fn krylov(m: &Model, es: &[Element], factor: &Factor, n: usize) -> Option<Vec<Mode>> {
    let mut basis = Vec::new();
    let mut z = Vec::new();
    let mut projection = Projection::default();
    let mut block = seeds(m, factor, n);
    while basis.len() + block.len() <= 48 {
        let old = basis.len();
        extend(m, es, block, &mut basis);
        if basis.len() == old || basis.len() < n {
            return None;
        }
        z.extend(basis[old..].iter().map(|v| factor.solve(&v.mq)));
        let a = projection.update(basis.len(), |i, j| inner(&basis[i].mq, &z[j]));
        block = z[old..].to_vec();
        if basis.len() < 4 * n || (basis.len() / n) % 2 == 1 {
            continue;
        }
        if let Some(modes) = extract(&basis, &z, n, a) {
            return Some(modes);
        }
    }
    None
}

fn seeds(m: &Model, factor: &Factor, count: usize) -> Vec<Field> {
    let mut seed = 17429_u64;
    let mut block: Vec<Field> = (0..count)
        .map(|_| {
            m.nodes
                .iter()
                .map(|node| {
                    node.fixed.map(|fixed| {
                        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                        if fixed {
                            0.
                        } else {
                            (seed as i64) as f64 / i64::MAX as f64
                        }
                    })
                })
                .collect()
        })
        .collect();
    for q in &mut block {
        building::expand(&factor.map, q);
    }
    block
}
