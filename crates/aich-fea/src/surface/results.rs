// Sum work-conjugate nodal actions along horizontal cuts.
// Refer each moment to the midpoint of its own interval.
use super::*;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Query {
    Cut {
        start: usize,
        end: usize,
        axis: usize,
        level: f64,
    },
    Soil {
        areas: Vec<(usize, f64)>,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Report {
    Cut {
        level: f64,
        storey: Resultant,
        piers: Vec<Resultant>,
    },
    Soil {
        pressures: Vec<(usize, f64)>,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Resultant {
    pub span: Point,
    pub axial: f64,
    pub shear: f64,
    pub moment: f64,
}
impl Resultant {
    fn new(span: Point) -> Self {
        Self {
            span,
            axial: 0.,
            shear: 0.,
            moment: 0.,
        }
    }
    fn add(&mut self, x: f64, v: Six, i: usize) {
        self.axial += v[1];
        self.shear -= v[i];
        self.moment +=
            (x - (self.span[0] + self.span[1]) / 2.) * v[1] + if i == 0 { v[5] } else { -v[3] };
    }
}
pub(crate) fn report(
    m: &Model,
    u: &[Six],
    r: &[Six],
    terms: &[(usize, f64)],
) -> Result<Vec<Report>, Error> {
    let g = from_fn(|j| terms.iter().map(|&(i, f)| m.cases[i].gravity[j] * f).sum());
    m.queries
        .iter()
        .map(|q| match q {
            Query::Soil { areas } => {
                require(
                    areas.iter().all(|&(n, a)| n < r.len() && a > 0.),
                    "invalid soil area",
                )?;
                Ok(Report::Soil {
                    pressures: areas.iter().map(|&(n, a)| (n, r[n][1] / a)).collect(),
                })
            }
            &Query::Cut {
                start,
                end,
                axis,
                level,
            } => {
                require(
                    start < end && end <= m.shells.len() && matches!(axis, 0 | 2),
                    "invalid cut",
                )?;
                let row = &m.shells[start..end];
                cut(m, u, g, row, axis, level)
            }
        })
        .collect()
}
fn cut(
    m: &Model,
    u: &[Six],
    g: Three,
    row: &[Shell],
    axis: usize,
    level: f64,
) -> Result<Report, Error> {
    let x = |n: usize| m.nodes[n].xyz[axis];
    let mut storey = Resultant::new([x(row[0].nodes[0]), x(row[row.len() - 1].nodes[1])]);
    let mut piers = vec![];
    let mut a = 0;
    while a < row.len() {
        let mut b = a + 1;
        while b < row.len() && row[b - 1].nodes[1] == row[b].nodes[0] {
            b += 1;
        }
        let mut pier = Resultant::new([x(row[a].nodes[0]), x(row[b - 1].nodes[1])]);
        for s in &row[a..b] {
            for (n, v) in s.nodes.into_iter().zip(shell::edge(m, s, u, g)?) {
                pier.add(x(n), v, axis);
                storey.add(x(n), v, axis);
            }
        }
        piers.push(pier);
        a = b;
    }
    Ok(Report::Cut {
        level,
        storey,
        piers,
    })
}
