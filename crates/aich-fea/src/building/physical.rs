// Split loads at interior joints and restore physical result order.
// Coordinates and station fractions refer to the clear span.
use super::*;

type Range = (usize, Vec<(f64, usize)>);
type Stations = Vec<(usize, usize, f64)>;
pub struct Mesh {
    pub model: Model,
    groups: Vec<(usize, usize, Stations)>,
}
fn cuts(m: &Model, e: &Member, sorted: &[Vec<usize>; 3]) -> Result<Vec<(f64, usize)>, Error> {
    let el = Element::new(m, e, 0.)?;
    let [i, j] = e.nodes;
    let [a, b] = e.nodes.map(|n| m.nodes[n].xyz);
    let d: Three = from_fn(|k| b[k] - a[k]);
    let k = (0..3)
        .max_by(|&x, &y| d[x].abs().total_cmp(&d[y].abs()))
        .unwrap();
    let list = &sorted[k];
    let start = list.partition_point(|&n| m.nodes[n].xyz[k] <= a[k].min(b[k]));
    let end = list.partition_point(|&n| m.nodes[n].xyz[k] < a[k].max(b[k]));
    let mut result = vec![(0., i), (el.l, j)];
    if e.axial_spring.is_some() {
        return Ok(result);
    }
    for &n in &list[start..end] {
        let p = m.nodes[n].xyz;
        let t = (p[k] - a[k]) / d[k];
        if (0..3).all(|r| (p[r] - a[r] - t * d[r]).abs() < 1e-10 * el.l) {
            let x = t * (el.l + e.offsets.iter().sum::<f64>()) - e.offsets[0];
            require(x > 0. && x < el.l, "joint inside rigid zone")?;
            result.push((x, n));
        }
    }
    result.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(result)
}
fn clip(q: &Load, a: f64, b: f64, last: bool, index: usize) -> Option<Load> {
    let mut v = q.clone();
    v.member = index;
    if let (Some(end), Some(f)) = (q.end, q.end_force) {
        let (x, y) = (a.max(q.start), b.min(end));
        if x >= y {
            return None;
        }
        let at =
            |z| from_fn(|i| q.force[i] + (f[i] - q.force[i]) * ((z - q.start) / (end - q.start)));
        v.start = x - a;
        v.end = Some(y - a);
        v.force = at(x);
        v.end_force = Some(at(y));
    } else if q.start >= a && (q.start < b || last) {
        v.start -= a;
    } else {
        return None;
    }
    Some(v)
}
impl Mesh {
    pub fn new(m: &Model) -> Result<Self, Error> {
        if !m.meshes.is_empty() {
            return Self::new(&surface::expand(m.clone())?);
        }
        validate(m)?;
        let sorted = from_fn(|i| {
            let mut ids: Vec<_> = (0..m.nodes.len()).collect();
            ids.sort_by(|&a, &b| m.nodes[a].xyz[i].total_cmp(&m.nodes[b].xyz[i]));
            ids
        });
        let mut model = m.clone();
        model.members.clear();
        if model.stations.is_empty() {
            model.stations = vec![0., 0.5, 1.];
        }
        let count = model.stations.len();
        let mut groups = Vec::new();
        let mut ranges = Vec::new();
        for e in &m.members {
            let points = cuts(m, e, &sorted)?;
            let start = model.members.len();
            let length = points.last().unwrap().0;
            for pair in points.windows(2) {
                let mut part = e.clone();
                part.nodes = [pair[0].1, pair[1].1];
                for i in 0..2 {
                    if part.nodes[i] != e.nodes[i] {
                        part.offsets[i] = 0.;
                        part.releases[6 * i..6 * i + 6].fill(false);
                    }
                }
                model.members.push(part);
            }
            let stations = locate(&mut model, count, start, length, &points);
            groups.push((start, model.members.len() - 1, stations));
            ranges.push((start, points));
        }
        split_loads(m, &mut model, &ranges)?;
        Ok(Self { model, groups })
    }
    pub fn join(&self, s: &mut Solution) {
        let parts = std::mem::take(&mut s.members);
        for (a, b, points) in &self.groups {
            let stations = points
                .iter()
                .map(|&(i, j, x)| Station {
                    x,
                    ..parts[i].stations[j].clone()
                })
                .collect();
            s.members.push(Response {
                ends: [parts[*a].ends[0], parts[*b].ends[1]],
                stations,
            });
        }
    }
}
fn locate(
    m: &mut Model,
    count: usize,
    start: usize,
    l: f64,
    p: &[(f64, usize)],
) -> Vec<(usize, usize, f64)> {
    let original = m.stations[..count].to_vec();
    original
        .into_iter()
        .map(|t| {
            let x = l * t;
            let i = p
                .partition_point(|&(a, _)| a <= x)
                .saturating_sub(1)
                .min(p.len() - 2);
            let f = if p.len() == 2 {
                t
            } else {
                (x - p[i].0) / (p[i + 1].0 - p[i].0)
            };
            let j = m.stations.iter().position(|&v| v == f).unwrap_or_else(|| {
                m.stations.push(f);
                m.stations.len() - 1
            });
            (start + i, j, x)
        })
        .collect()
}

fn split_loads(m: &Model, model: &mut Model, ranges: &[Range]) -> Result<(), Error> {
    for c in &mut model.cases {
        for q in std::mem::take(&mut c.loads) {
            require(q.member < ranges.len(), "invalid load member")?;
            let (start, p) = &ranges[q.member];
            if p.len() == 2 {
                c.loads.push(Load {
                    member: *start,
                    ..q
                });
                continue;
            }
            Span::new(&Element::new(m, &m.members[q.member], 0.)?, &q, 1.)?;
            for (i, w) in p.windows(2).enumerate() {
                c.loads
                    .extend(clip(&q, w[0].0, w[1].0, i + 2 == p.len(), start + i));
            }
        }
    }
    Ok(())
}
