// Symmetric sparse LDL transpose with node minimum-degree ordering.
// Each symbolic column stores only its lower triangle, diagonal first.
use crate::{model::singular, Error, Model, Six};
use std::collections::BTreeSet;

fn order(m: &Model) -> Vec<(usize, BTreeSet<usize>)> {
    let mut graph = vec![BTreeSet::new(); m.nodes.len()];
    for e in &m.members {
        let [a, b] = e.nodes;
        if [a, b].iter().all(|&i| m.nodes[i].fixed.contains(&false)) {
            graph[a].insert(b);
            graph[b].insert(a);
        }
    }
    let mut queue: BTreeSet<_> = graph
        .iter()
        .enumerate()
        .map(|(i, g)| (g.len(), i))
        .collect();
    let mut pattern = Vec::new();
    while let Some((_, i)) = queue.pop_first() {
        let neighbors = std::mem::take(&mut graph[i]);
        for &j in &neighbors {
            let row = &mut graph[j];
            queue.remove(&(row.len(), j));
            row.remove(&i);
            row.extend(neighbors.iter().copied().filter(|&k| k != j));
            queue.insert((row.len(), j));
        }
        pattern.push((i, neighbors));
    }
    pattern
}

#[derive(Default)]
struct Column {
    rows: Vec<usize>,
    values: Vec<f64>,
}
pub(crate) struct Factor {
    index: Vec<usize>,
    dofs: Vec<usize>,
    cols: Vec<Column>,
}
impl Factor {
    pub fn new(m: &Model) -> Self {
        let pattern = order(m);
        let free = |i: usize| (6 * i..6 * i + 6).filter(move |d| !m.nodes[i].fixed[d % 6]);
        let dofs: Vec<_> = pattern.iter().flat_map(|&(i, _)| free(i)).collect();
        let mut index = vec![usize::MAX; 6 * m.nodes.len()];
        for (k, &d) in dofs.iter().enumerate() {
            index[d] = k;
        }
        let mut cols = Vec::with_capacity(dofs.len());
        for (i, neighbors) in pattern {
            let mut tail: Vec<_> = neighbors
                .into_iter()
                .flat_map(free)
                .map(|d| index[d])
                .collect();
            tail.sort_unstable();
            for d in free(i) {
                let mut rows: Vec<_> = free(i).filter(|&j| j >= d).map(|j| index[j]).collect();
                rows.extend_from_slice(&tail);
                let mut values = vec![0.; rows.len()];
                values[0] = m.nodes[i].springs[d % 6];
                cols.push(Column { rows, values });
            }
        }
        Self { index, dofs, cols }
    }
    pub fn add(&mut self, a: usize, b: usize, v: f64) {
        let (i, j) = (self.index[a], self.index[b]);
        if i <= j && j != usize::MAX {
            let col = &mut self.cols[i];
            let slot = col.rows.binary_search(&j).unwrap();
            col.values[slot] += v;
        }
    }
    pub fn factor(&mut self) -> Result<(), Error> {
        let n = self.cols.len();
        let mut work = vec![[0.; 6]; n];
        let mut incoming = vec![Vec::<(usize, usize)>::new(); n];
        let mut k = 0;
        for node in self.dofs.chunk_by(|a, b| a / 6 == b / 6) {
            let width = node.len();
            let (done, todo) = self.cols.split_at_mut(k);
            for (j, c) in todo[..width].iter().enumerate() {
                for (&i, &v) in c.rows.iter().zip(&c.values) {
                    work[i][j] = v;
                }
            }
            for &(j, p) in &incoming[k] {
                update(&mut work, &done[j], p, 0, width);
            }
            for (j, c) in todo[..width].iter_mut().enumerate() {
                let pivot = work[k + j][j];
                if !pivot.is_finite() || pivot <= 1e-12 * c.values[0].abs() {
                    return Err(singular(node[j]));
                }
                c.values[0] = pivot;
                for (p, &i) in c.rows.iter().enumerate().skip(1) {
                    c.values[p] = work[i][j] / pivot;
                    if i >= k + width && self.dofs[i - 1] / 6 != self.dofs[i] / 6 {
                        incoming[i].push((k + j, p));
                    }
                }
                update(&mut work, c, 1, j + 1, width - j - 1);
            }
            k += width;
        }
        Ok(())
    }
    pub fn solve(&self, rhs: &[Six]) -> Vec<Six> {
        let mut x: Vec<_> = self.dofs.iter().map(|&d| rhs[d / 6][d % 6]).collect();
        for (k, c) in self.cols.iter().enumerate() {
            let y = x[k];
            for (&i, &v) in c.rows[1..].iter().zip(&c.values[1..]) {
                x[i] -= v * y;
            }
            x[k] /= c.values[0];
        }
        let mut u = vec![[0.; 6]; rhs.len()];
        for (k, c) in self.cols.iter().enumerate().rev() {
            for (&i, &v) in c.rows[1..].iter().zip(&c.values[1..]) {
                x[k] -= v * x[i];
            }
            let d = self.dofs[k];
            u[d / 6][d % 6] = x[k];
        }
        u
    }
}

// A filled node clique gives each prior column a contiguous panel of multipliers.
// Advance all active columns together in the same order as scalar elimination.
fn update(work: &mut [Six], c: &Column, p: usize, offset: usize, width: usize) {
    let mut scales = [0.; 6];

    for (x, &v) in scales[offset..].iter_mut().zip(&c.values[p..p + width]) {
        *x = v * c.values[0];
    }
    if scales == [0.; 6] {
        return;
    }
    for (&i, &v) in c.rows[p..].iter().zip(&c.values[p..]) {
        let row = &mut work[i];
        for j in 0..6 {
            row[j] -= scales[j] * v;
        }
    }
}
