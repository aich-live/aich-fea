// Exact force moments for point and trapezoidal loads.
// The same integrals drive consistent nodal loads and section recovery.
use crate::{element::*, model::*};
use std::array::from_fn;

pub struct Span {
    a: f64,
    b: f64,
    start: Three,
    slope: Three,
}
impl Span {
    pub fn new(e: &Element, q: &Load, factor: f64) -> Result<Self, Error> {
        let transform = |v: Three| {
            let f = if q.global { e.local(v) } else { v };
            f.map(|v| v * factor)
        };
        let start = transform(q.force);
        let mut slope = [0.; 3];
        let a = q.start;
        let b = q.end.unwrap_or(a);
        require((0.0..=e.l).contains(&a) && b <= e.l, "load outside member")?;
        match (q.end, q.end_force) {
            (Some(_), Some(v)) if b > a => {
                let end = transform(v);
                slope = from_fn(|i| (end[i] - start[i]) / (b - a));
            }
            (None, None) => {}
            _ => return Err(Error::Invalid("invalid load interval".into())),
        }
        Ok(Self { a, b, start, slope })
    }
    fn add(&self, x: f64, total: &mut [Three; 4]) {
        if x < self.a {
            return;
        }
        let h = x - self.a;
        let w = h.min(self.b - self.a);
        for (j, out) in total.iter_mut().enumerate() {
            let mut power = 1.;
            let mut integral = [0.; 3];
            // Expand (x-t)^j around the right end of the loaded interval.
            for k in 0..=j {
                let choose = [
                    [1., 0., 0., 0.],
                    [1., 1., 0., 0.],
                    [1., 2., 1., 0.],
                    [1., 3., 3., 1.],
                ][j][k];
                let mut term = power * choose * w;
                for _ in k..j {
                    term *= h - w;
                }
                for (i, v) in integral.iter_mut().enumerate() {
                    *v += term * (self.start[i] + self.slope[i] * w / (k + 2) as f64)
                        / (k + 1) as f64;
                }
                power *= w;
            }
            for (i, v) in out.iter_mut().enumerate() {
                if self.a == self.b {
                    let mut point = self.start[i];
                    for _ in 0..j {
                        point *= h;
                    }
                    *v += point;
                } else {
                    *v += integral[i];
                }
            }
        }
    }
}
fn moments(x: f64, loads: &[Span]) -> [Three; 4] {
    let mut sum = [[0.; 3]; 4];
    for q in loads {
        q.add(x, &mut sum);
    }
    sum
}
pub fn equivalent(e: &Element, loads: &[Span]) -> Vector {
    let l = e.l;
    let [a, b, c, d] = moments(l, loads);
    let mut p = [0.; 12];
    p[0] = b[0] / l;
    p[6] = a[0] - p[0];
    for (i, j, s) in [(1, 5, 1.), (2, 4, -1.)] {
        let second = c[i] / l;
        let third = d[i] / l / l;
        p[i] = (3. * second - 2. * third) / l;
        p[6 + i] = a[i] - p[i];
        p[j] = s * (second - third);
        p[6 + j] = s * (-b[i] + 2. * second - third);
        let t = e.phi[i - 1];
        if t > 0. {
            let delta = (b[i] / l - p[i]) * t / (1. + t);
            p[i] += delta;
            p[i + 6] -= delta;
            p[j] += s * delta * l / 2.;
            p[j + 6] += s * delta * l / 2.;
        }
    }
    p
}
pub fn station(
    e: &Element,
    x: f64,
    d: Vector,
    f: Vector,
    elastic: Vector,
    loads: &[Span],
) -> Station {
    let [a, b, _, h] = moments(x, loads);
    let [ea, _, ey, ez] = e.rigidity;
    // Chord shears act at the ends only. Interpolate moments from elastic forces.
    let bending = if e.chord_only { elastic } else { f };
    let mut forces = [
        -f[0] - a[0],
        -f[1] - a[1],
        -f[2] - a[2],
        -f[3],
        -f[4] - bending[2] * x - b[2],
        -f[5] + bending[1] * x + b[1],
    ];
    let f = elastic;
    let bend = |i: usize, j: usize, s: f64, ei: f64| {
        if ei == 0. {
            return d[i] + (d[i + 6] - d[i]) * x / e.l;
        }
        let v = d[i] + s * x * d[j] + ((x * f[i] - 3. * s * f[j]) * x * x + h[i]) / (6. * ei);
        if e.shear[i - 1] == 0. {
            v
        } else {
            v - (x * f[i] + b[i]) * e.shear[i - 1]
        }
    };
    let deflection = [
        d[0] - (x * f[0] + b[0]) / ea,
        bend(1, 5, 1., ez),
        bend(2, 4, -1., ey),
    ];
    if e.axial != 0. && !e.chord_only {
        forces[4] -= e.axial * (deflection[2] - d[2]);
        forces[5] += e.axial * (deflection[1] - d[1]);
    }
    Station {
        x,
        forces,
        deflection,
    }
}
