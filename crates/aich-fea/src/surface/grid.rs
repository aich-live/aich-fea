// Align rectangular cells with load points, joints and opening edges.
// Lump the foundation area equally to each cell corner.
use super::*;
use std::collections::{BTreeMap, BTreeSet};

pub(super) fn lines(mut v: Vec<f64>, size: f64) -> Result<Vec<f64>, Error> {
    v.sort_by(f64::total_cmp);
    v.dedup_by(|x, y| (*x - *y).abs() < size * 1e-10);
    let mut out = vec![v[0]];
    for pair in v.windows(2) {
        let d = pair[1] - pair[0];
        let n = (d / size).ceil() as usize;
        require(
            n <= 100_000 && out.len() + n <= 100_001,
            "too many divisions",
        )?;
        for i in 1..n {
            out.push(pair[0] + d * i as f64 / n as f64);
        }
        out.push(pair[1]);
    }
    Ok(out)
}
pub(super) fn holes(xs: &mut Vec<f64>, ys: &mut Vec<f64>, openings: &[Hole]) -> Result<(), Error> {
    for &[a, b, w, h] in openings {
        require(w > 0. && h > 0., "invalid opening")?;
        xs.extend([a, a + w]);
        ys.extend([b, b + h]);
    }
    Ok(())
}
pub(super) fn void(x: f64, y: f64, openings: &[Hole]) -> bool {
    openings
        .iter()
        .any(|&[a, b, w, h]| x >= a && x < a + w && y >= b && y < b + h)
}
impl Builder<'_> {
    fn axes(&self) -> [usize; 2] {
        match self.g.shape {
            ShapeSpec::Mat { .. } => [0, 2],
            _ if self.g.axis == 0 => [2, 1],
            _ => [0, 1],
        }
    }
    fn point(&self, p: Three) -> Point {
        self.axes().map(|i| p[i] - self.g.origin[i])
    }
    pub(super) fn grid(&mut self) -> Result<(), Error> {
        let (w, h, openings, mut xs, mut ys) = match &self.g.shape {
            ShapeSpec::Wall {
                width,
                height,
                levels,
                openings,
                floors,
                ..
            } => {
                let mut ys = levels.clone();
                ys.extend(floors.iter().map(|p| p.0));
                (*width, *height, openings, vec![], ys)
            }
            ShapeSpec::Mat {
                width,
                depth,
                openings,
                controls,
                columns,
                ..
            } => {
                let [mut xs, mut ys] = controls.clone();
                for &([x, y], _, _) in columns {
                    let d = self.g.size / 3.;
                    xs.extend([x, (x - d).max(0.), (x + d).min(*width)]);
                    ys.extend([y, (y - d).max(0.), (y + d).min(*depth)]);
                }
                (*width, *depth, openings, xs, ys)
            }
            _ => unreachable!(),
        };
        self.joints(w, h, &mut xs, &mut ys);
        holes(&mut xs, &mut ys, openings)?;
        xs.extend([0., w]);
        ys.extend([0., h]);
        require(
            xs.iter().all(|&x| x >= 0. && x <= w) && ys.iter().all(|&y| y >= 0. && y <= h),
            "control outside panel",
        )?;
        self.cells(lines(xs, self.g.size)?, lines(ys, self.g.size)?, openings)
    }
    fn joints(&self, w: f64, h: f64, xs: &mut Vec<f64>, ys: &mut Vec<f64>) {
        let [i, j] = self.axes();
        let k = 3 - i - j;
        for n in &self.m.nodes {
            let [x, y] = self.point(n.xyz);
            if (n.xyz[k] - self.g.origin[k]).abs() < self.g.size * 1e-10
                && (0. ..=w).contains(&x)
                && (0. ..=h).contains(&y)
            {
                xs.push(x);
                ys.push(y);
            }
        }
    }
    fn cells(&mut self, xs: Vec<f64>, ys: Vec<f64>, holes: &[Hole]) -> Result<(), Error> {
        require(xs.len() * ys.len() <= 1_000_000, "too many cells")?;
        let [i, j] = self.axes();
        let mut areas = BTreeMap::new();
        for y in ys.windows(2) {
            let start = self.m.shells.len();
            for x in xs.windows(2) {
                if void((x[0] + x[1]) / 2., (y[0] + y[1]) / 2., holes) {
                    continue;
                }
                let mut ids = [0; 4];
                for (n, (a, b)) in ids.iter_mut().zip([(0, 0), (1, 0), (1, 1), (0, 1)]) {
                    let mut p = [0.; 3];
                    p[i] = x[a];
                    p[j] = y[b];
                    *n = self.node(p)?;
                    *areas.entry(*n).or_insert(0.) += (x[1] - x[0]) * (y[1] - y[0]) / 4.;
                }
                self.quad(ids);
            }
            self.wall_row(y[0], start, &areas)?;
        }
        self.connect(areas)
    }
    fn wall_row(
        &mut self,
        y: f64,
        start: usize,
        areas: &BTreeMap<usize, f64>,
    ) -> Result<(), Error> {
        if let ShapeSpec::Wall {
            levels,
            openings: holes,
            fixed_base,
            floors,
            ..
        } = &self.g.shape
        {
            let end = self.m.shells.len();
            if y == 0.
                || levels.contains(&y)
                || holes.iter().any(|p| p[1] == y)
                || floors.iter().any(|p| p.0 == y)
            {
                require(end > start, "empty wall cut")?;
                self.m.queries.push(Query::Cut {
                    start,
                    end,
                    axis: self.axes()[0],
                    level: y,
                });
            }
            if *fixed_base && y == 0. {
                for &n in areas.keys() {
                    if self.point(self.m.nodes[n].xyz)[1].abs() < self.g.size * 1e-10 {
                        self.m.nodes[n].fixed = [true; 6];
                    }
                }
            }
        }
        Ok(())
    }
    fn connect(&mut self, areas: BTreeMap<usize, f64>) -> Result<(), Error> {
        if let ShapeSpec::Wall { floors, .. } = &self.g.shape {
            for &(level, floor) in floors {
                let nodes: BTreeSet<_> = areas
                    .keys()
                    .copied()
                    .filter(|&n| {
                        (self.point(self.m.nodes[n].xyz)[1] - level).abs() < self.g.size * 1e-10
                    })
                    .collect();
                let d = self
                    .m
                    .diaphragms
                    .get_mut(floor)
                    .ok_or(Error::Invalid("missing floor".into()))?;
                require(d.normal == 1 && !nodes.is_empty(), "invalid wall floor")?;
                for n in nodes {
                    if n != d.master && !d.slaves.contains(&n) {
                        d.slaves.push(n);
                    }
                }
            }
        }
        self.foundation(areas)
    }
    fn foundation(&mut self, areas: BTreeMap<usize, f64>) -> Result<(), Error> {
        if let ShapeSpec::Mat {
            stabilize,
            ks,
            columns,
            compression_only,
            ..
        } = &self.g.shape
        {
            require(*ks > 0. && ks.is_finite(), "invalid subgrade modulus")?;
            for &([x, z], case, load) in columns {
                let n = self.node([x, 0., z])?;
                require(
                    areas.contains_key(&n) && case < self.m.cases.len(),
                    "invalid column",
                )?;
                self.m.cases[case].nodal.push((n, load));
            }
            if stabilize.unwrap_or(true) && !areas.is_empty() {
                let cmp = |a: &&usize, b: &&usize| {
                    self.m.nodes[**a].xyz[0].total_cmp(&self.m.nodes[**b].xyz[0])
                };
                let left = *areas.keys().min_by(cmp).unwrap();
                let right = *areas.keys().max_by(cmp).unwrap();
                self.m.nodes[left].fixed[0] = true;
                self.m.nodes[left].fixed[2] = true;
                self.m.nodes[right].fixed[2] = true;
            }
            for (&i, &a) in &areas {
                let n = &mut self.m.nodes[i];
                require(
                    n.springs[1] == 0. && !n.fixed[1],
                    "conflicting soil support",
                )?;
                n.springs[1] = ks * a;
                n.support_sign[1] = if *compression_only { -1 } else { 0 };
            }
            self.m.queries.push(Query::Soil {
                areas: areas.into_iter().collect(),
            });
        }
        Ok(())
    }
}
