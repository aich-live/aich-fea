// Clip grid cells to the convex boundary. Split every retained cell at
// edge midpoints so adjacent cells share identical subdivisions.
use super::*;
fn side(a: Point, b: Point, p: Point) -> f64 {
    (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
}
fn clip(input: Vec<Point>, a: Point, b: Point, tol: f64) -> Vec<Point> {
    let mut out = vec![];
    for (&p, &q) in input.iter().zip(input.iter().cycle().skip(1)) {
        let d = side(a, b, p);
        let e = side(a, b, q);
        if d >= -tol {
            out.push(p);
        }
        if (d > tol && e < -tol) || (d < -tol && e > tol) {
            out.push(from_fn(|i| p[i] + (q[i] - p[i]) * d / (d - e)));
        }
    }
    out
}
impl Builder<'_> {
    pub(super) fn polygon(&mut self, v: &[Point], holes: &[Hole]) -> Result<(), Error> {
        let size = self.g.size;
        let tol = size * size * 1e-11;
        require(v.len() >= 3, "missing vertices")?;
        let edges = || v.iter().copied().zip(v.iter().copied().cycle().skip(1));
        for (a, b) in edges() {
            require(
                a != b && v.iter().all(|&p| side(a, b, p) >= -tol),
                "expected convex CCW outline",
            )?;
        }
        let bounds = |i: usize| {
            let mut vals: Vec<_> = v.iter().map(|p| p[i]).collect();
            vals.sort_by(f64::total_cmp);
            vec![vals[0], vals[vals.len() - 1]]
        };
        let mut xs = bounds(0);
        let mut ys = bounds(1);
        grid::holes(&mut xs, &mut ys, holes)?;
        let xs = grid::lines(xs, size)?;
        let ys = grid::lines(ys, size)?;
        require(xs.len() * ys.len() <= 250_000, "too many cells")?;
        for x in xs.windows(2) {
            for y in ys.windows(2) {
                if grid::void((x[0] + x[1]) / 2., (y[0] + y[1]) / 2., holes) {
                    continue;
                }
                let mut p = vec![[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]];
                for (a, b) in edges() {
                    p = clip(p, a, b, tol);
                }
                if p.len() >= 3 {
                    self.divide(&p)?;
                }
            }
        }
        Ok(())
    }
    fn divide(&mut self, p: &[Point]) -> Result<(), Error> {
        let k = self.g.axis;
        let xyz = |[x, y]: Point| {
            let mut v = [0.; 3];
            v[(k + 1) % 3] = x;
            v[(k + 2) % 3] = y;
            v
        };
        let n = p.len();
        let centre = self.node(xyz(from_fn(|i| {
            p.iter().map(|a| a[i]).sum::<f64>() / n as f64
        })))?;
        for (i, &a) in p.iter().enumerate() {
            let mid = |b: Point| xyz(from_fn(|j| (a[j] + b[j]) / 2.));
            let corner = self.node(xyz(a))?;
            let next = self.node(mid(p[(i + 1) % n]))?;
            let prev = self.node(mid(p[(i + n - 1) % n]))?;
            self.quad([corner, next, centre, prev]);
        }
        Ok(())
    }
}
