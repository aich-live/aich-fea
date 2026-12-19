// Modal equivalent static loads and equal-damping correlation.
// Combine the signed base resultant before taking its magnitude.
use super::*;

#[derive(serde::Serialize, Debug)]
pub struct Directional {
    pub direction: usize,
    pub effective_mass: Vec<f64>,
    pub participation: Vec<f64>,
    pub srss: Peak,
    pub cqc: Peak,
}
#[derive(serde::Serialize, Debug)]
pub struct Peak {
    pub base_shear: f64,
    pub displacements: Vec<Six>,
    pub reactions: Vec<Six>,
    pub ends: Vec<[Six; 2]>,
}
impl Spectrum {
    fn acceleration(&self, t: f64) -> f64 {
        let mut prev = self.table[0];
        if t <= prev.0 {
            return prev.1;
        }
        for &(x, y) in &self.table[1..] {
            if t <= x {
                return prev.1 + (y - prev.1) * (t - prev.0) / (x - prev.0);
            }
            prev = (x, y);
        }
        prev.1
    }
    fn correlation(&self, modes: &[Mode]) -> Vec<Vec<f64>> {
        modes
            .iter()
            .map(|a| {
                modes
                    .iter()
                    .map(|b| {
                        let r = a.period.min(b.period) / a.period.max(b.period);
                        let h = 4. * self.damping * self.damping * r * (1. + r);
                        2. * h * libm::sqrt(r) / ((1. - r * r) * (1. - r * r) + h * (1. + r))
                    })
                    .collect()
            })
            .collect()
    }
}
fn combine(s: &[Solution], d: usize, rho: &[Vec<f64>]) -> Peak {
    let peak = |value: &dyn Fn(&Solution) -> f64| {
        let mut sum = 0.;
        for (i, a) in s.iter().enumerate() {
            let x = value(a);
            sum += x * x;
            if !rho.is_empty() {
                for (j, b) in s[..i].iter().enumerate() {
                    sum += 2. * rho[i][j] * x * value(b);
                }
            }
        }
        libm::sqrt(sum.max(0.))
    };
    let nodes = 0..s[0].displacements.len();
    Peak {
        base_shear: peak(&|r| r.reactions.iter().map(|v| v[d]).sum()),
        displacements: nodes
            .clone()
            .map(|i| from_fn(|j| peak(&|r| r.displacements[i][j])))
            .collect(),
        reactions: nodes
            .map(|i| from_fn(|j| peak(&|r| r.reactions[i][j])))
            .collect(),
        ends: (0..s[0].members.len())
            .map(|i| from_fn(|j| from_fn(|k| peak(&|r| r.members[i].ends[j][k]))))
            .collect(),
    }
}
pub fn spectrum(m: &Model, n: usize) -> Result<Vec<Directional>, Error> {
    let spec = parameters(m)?;
    let mesh = Mesh::new(m)?;
    let mut model = mesh.model.clone();
    let (es, f) = assemble(&model, &vec![0.; model.members.len()])?;
    let modes = modal::modes(&model, n, &es, &f)?;
    let rho = spec.correlation(&modes);
    let mut result = Vec::new();
    for &d in &spec.directions {
        require(d < 3, "invalid direction")?;
        let mut responses = Vec::new();
        for mode in &modes {
            let a = spec.acceleration(mode.period) * mode.participation[d];
            let p = mass::apply(&model, &es, &mode.shape);
            let nodal = p
                .into_iter()
                .enumerate()
                .map(|(i, v)| (i, v.map(|x| a * x)))
                .collect();
            model.cases = vec![Case {
                nodal,
                ..Case::default()
            }];
            let (mut s, _) = analyze(&model, &es, &f, "", &[(0, 1.)], &[], None)?;
            mesh.join(&mut s);
            responses.push(s);
        }
        result.push(Directional {
            direction: d,
            effective_mass: modes.iter().map(|v| v.effective_mass[d]).collect(),
            participation: modes.iter().map(|v| v.participation[d]).collect(),
            srss: combine(&responses, d, &[]),
            cqc: combine(&responses, d, &rho),
        });
    }
    Ok(result)
}

fn parameters(m: &Model) -> Result<&Spectrum, Error> {
    let spec = m
        .spectrum
        .as_ref()
        .ok_or(Error::Invalid("missing spectrum".into()))?;
    require(
        spec.damping > 0.
            && spec.damping < 1.
            && !spec.table.is_empty()
            && !spec.directions.is_empty()
            && spec
                .table
                .iter()
                .all(|&(t, a)| t >= 0. && a >= 0. && t.is_finite() && a.is_finite())
            && spec.table.windows(2).all(|p| p[1].0 > p[0].0),
        "invalid spectrum",
    )?;
    Ok(spec)
}
