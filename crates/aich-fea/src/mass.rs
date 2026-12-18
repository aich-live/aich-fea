// Consistent translational and torsional inertia.
// Apply element blocks without assembling a second sparse pattern.
use crate::*;

fn local(l: f64, m: f64, r: f64, d: Vector) -> Vector {
    let mut v = [0.; 12];
    for (i, a) in [(0, 1.), (3, r)] {
        v[i] = a * m * (2. * d[i] + d[i + 6]) / 6.;
        v[i + 6] = a * m * (d[i] + 2. * d[i + 6]) / 6.;
    }
    for (ids, h) in [([1, 5, 7, 11], l), ([2, 4, 8, 10], -l)] {
        let c = l * l;
        let block = [
            [156., 22. * h, 54., -13. * h],
            [22. * h, 4. * c, 13. * h, -3. * c],
            [54., 13. * h, 156., -22. * h],
            [-13. * h, -3. * c, -22. * h, 4. * c],
        ];
        for (i, row) in ids.into_iter().zip(block) {
            v[i] = m / 420. * ids.into_iter().zip(row).map(|(j, x)| d[j] * x).sum::<f64>();
        }
    }
    v
}

pub fn apply(m: &Model, es: &[Element], u: &[Six]) -> Vec<Six> {
    let mut y: Vec<_> = m
        .nodes
        .iter()
        .zip(u)
        .map(|(n, x)| from_fn(|i| n.mass[i] * x[i]))
        .collect();
    for (e, a) in es.iter().zip(&m.members) {
        let section = &m.sections[a.section];
        let mass = m.materials[a.material].density * section.a * e.l;
        let mut d = e.coordinates(u);
        e.restore(&mut d, [0.; 12]);
        let mut forces = local(e.l, mass, section.j / section.a, d);
        e.condense(&mut forces);
        scatter(&mut y, e, forces);
    }
    shell::mass(m, u, &mut y);
    for floor in m.diaphragms.iter().filter(|f| f.lump) {
        let k = floor.normal;
        let a = floor.master;
        for &b in &floor.slaves {
            let r = from_fn(|i| m.nodes[b].xyz[i] - m.nodes[a].xyz[i]);
            let moment = cross(r, from_fn(|i| y[b][i]));
            y[a][k + 3] += moment[k];
            for i in [(k + 1) % 3, (k + 2) % 3, k + 3] {
                let v = std::mem::take(&mut y[b][i]);
                y[a][i] += v;
            }
        }
    }
    for (n, row) in m.nodes.iter().zip(&mut y) {
        for (x, fixed) in row.iter_mut().zip(n.fixed) {
            if fixed {
                *x = 0.;
            }
        }
    }
    y
}
