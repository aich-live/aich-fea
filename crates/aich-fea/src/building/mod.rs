// Floor kinematics and building analyses.
// Each dependent coordinate has at most two master coefficients.
use super::*;
pub mod physical;
mod spectrum;
mod stability;
pub use spectrum::*;
pub use stability::*;

pub type Map = Vec<Vec<(usize, f64)>>;
pub fn links(m: &Model) -> Result<Map, Error> {
    let mut map: Map = (0..6 * m.nodes.len()).map(|i| vec![(i, 1.)]).collect();
    for floor in &m.diaphragms {
        let (a, k) = (floor.master, floor.normal);
        require(k < 3 && a < m.nodes.len(), "invalid diaphragm")?;
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        for &b in &floor.slaves {
            require(
                b < m.nodes.len() && !m.diaphragms.iter().any(|f| f.master == b),
                "invalid slave",
            )?;
            let x = m.nodes[a].xyz;
            let y = m.nodes[b].xyz;
            require((x[k] - y[k]).abs() < 1e-9, "nonplanar floor")?;
            for (d, r) in [(i, x[j] - y[j]), (j, y[i] - x[i]), (k + 3, 0.)] {
                let row = &mut map[6 * b + d];
                require(
                    !m.nodes[b].fixed[d] && row[0].0 == 6 * b + d,
                    "conflicting slave",
                )?;
                row[0].0 = 6 * a + d;
                if r != 0. {
                    row.push((6 * a + k + 3, r));
                }
            }
        }
    }
    Ok(map)
}
pub fn expand(map: &Map, u: &mut [Six]) {
    for (i, row) in map.iter().enumerate() {
        if row[0].0 != i {
            u[i / 6][i % 6] = row.iter().map(|&(j, c)| c * u[j / 6][j % 6]).sum();
        }
    }
}
pub fn reduce(map: &Map, u: &mut [Six]) {
    for (i, row) in map.iter().enumerate() {
        if row[0].0 != i {
            let v = std::mem::take(&mut u[i / 6][i % 6]);
            for &(j, c) in row {
                u[j / 6][j % 6] += c * v;
            }
        }
    }
}
pub fn prescribed(
    m: &Model,
    terms: &[(usize, f64)],
    es: &[Element],
    rhs: &mut [Six],
) -> Result<Vec<Six>, Error> {
    let mut u = vec![[0.; 6]; rhs.len()];
    for &(i, k) in terms {
        for &(node, d, v) in &m.cases[i].enforced {
            require(
                node < u.len() && d < 6 && m.nodes[node].fixed[d] && v.is_finite(),
                "invalid settlement",
            )?;
            u[node][d] += k * v;
        }
    }
    if u.iter().flatten().any(|&v| v != 0.) {
        expand(&links(m)?, &mut u);
        crate::shell::recover(m, &u, rhs, -1.)?;
        for e in es {
            let (_, f) = e.recover(&u, [0.; 12], [0.; 12]);
            scatter(rhs, e, f.map(|v| -v));
        }
        for ((row, n), x) in rhs.iter_mut().zip(&m.nodes).zip(&u) {
            for i in 0..6 {
                row[i] -= n.springs[i] * x[i];
            }
        }
    }
    Ok(u)
}
