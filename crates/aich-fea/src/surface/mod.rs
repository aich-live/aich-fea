// Expand surface specifications before frame segmentation.
// Keep explicit node and element indices stable across serialization.
use crate::*;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
mod grid;
mod polygon;
mod results;
pub use results::*;
type Point = [f64; 2];
type Hole = [f64; 4];
type Column = (Point, usize, Six);

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Generator {
    pub size: f64,
    pub thickness: f64,
    pub material: usize,
    #[serde(default)]
    pub origin: Three,
    #[serde(default = "axis")]
    pub axis: usize,
    #[serde(default = "unit")]
    pub kx_mod: f64,
    #[serde(default = "unit")]
    pub ky_mod: f64,
    #[serde(default)]
    pub plate: bool,
    pub shape: ShapeSpec,
}
fn axis() -> usize {
    1
}
fn unit() -> f64 {
    1.
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "kind", deny_unknown_fields)]
pub enum ShapeSpec {
    Cylinder {
        radius: f64,
        height: f64,
        segments: Option<usize>,
    },
    Annulus {
        inner: f64,
        outer: f64,
        segments: Option<usize>,
    },
    Polygon {
        vertices: Vec<Point>,
        #[serde(default)]
        openings: Vec<Hole>,
    },
    Wall {
        width: f64,
        height: f64,
        #[serde(default)]
        levels: Vec<f64>,
        #[serde(default)]
        openings: Vec<Hole>,
        #[serde(default)]
        fixed_base: bool,
        #[serde(default)]
        floors: Vec<(f64, usize)>,
    },
    Mat {
        width: f64,
        depth: f64,
        ks: f64,
        stabilize: Option<bool>,
        #[serde(default)]
        compression_only: bool,
        #[serde(default)]
        columns: Vec<Column>,
        #[serde(default)]
        openings: Vec<Hole>,
        #[serde(default)]
        controls: [Vec<f64>; 2],
    },
}

type Key = [i64; 3];
struct Builder<'a> {
    m: &'a mut Model,
    g: &'a Generator,
    ids: HashMap<Key, usize>,
}
pub fn expand(mut m: Model) -> Result<Model, Error> {
    for g in std::mem::take(&mut m.meshes) {
        require(
            g.axis < 3 && g.size.is_finite() && g.size > 0. && g.material < m.materials.len(),
            "invalid mesh parameters",
        )?;
        let mut b = Builder {
            m: &mut m,
            g: &g,
            ids: HashMap::new(),
        };
        for (i, n) in b.m.nodes.iter().enumerate() {
            b.ids.insert(b.key(n.xyz)?, i);
        }
        let start = b.m.shells.len();
        match &g.shape {
            ShapeSpec::Cylinder {
                radius,
                height,
                segments,
            } => b.round(*radius, *height, *segments, true)?,
            ShapeSpec::Annulus {
                inner,
                outer,
                segments,
            } => b.round(*inner, *outer - *inner, *segments, false)?,
            ShapeSpec::Polygon { vertices, openings } => b.polygon(vertices, openings)?,
            _ => b.grid()?,
        }
        require(b.m.shells.len() > start, "empty mesh")?;
    }
    shell::validate_geometry(&m)?;
    Ok(m)
}
impl Builder<'_> {
    fn key(&self, p: Three) -> Result<Key, Error> {
        let q: Three = from_fn(|i| (p[i] - self.g.origin[i]) / self.g.size * 1e10);
        require(q.iter().all(|x| x.abs() < 9e18), "invalid mesh coordinates")?;
        Ok(q.map(|x| x.round() as i64))
    }
    fn node(&mut self, offset: Three) -> Result<usize, Error> {
        let xyz = from_fn(|i| self.g.origin[i] + offset[i]);
        let k = self.key(xyz)?;
        Ok(*self.ids.entry(k).or_insert_with(|| {
            self.m.nodes.push(Node {
                xyz,
                ..Default::default()
            });
            self.m.nodes.len() - 1
        }))
    }
    fn quad(&mut self, nodes: [usize; 4]) {
        let g = self.g;
        self.m.shells.push(Shell {
            nodes,
            material: g.material,
            thickness: g.thickness,
            kx_mod: g.kx_mod,
            ky_mod: g.ky_mod,
            plate: g.plate,
        });
    }
    fn round(&mut self, r: f64, h: f64, count: Option<usize>, tube: bool) -> Result<(), Error> {
        let tau = std::f64::consts::TAU;
        let n = count.unwrap_or_else(|| {
            ((tau * if tube { r } else { r + h } / self.g.size).ceil() as usize).max(4)
        });
        let rows = (h / self.g.size).ceil() as usize;
        require(
            r > 0. && h > 0. && n >= 3 && rows > 0 && n <= 1_000_000 / rows,
            "invalid circular mesh",
        )?;
        let k = self.g.axis;
        let mut prev = Vec::new();
        for j in 0..=rows {
            let t = h * j as f64 / rows as f64;
            let radius = if tube { r } else { r + t };
            let mut row = Vec::new();
            for i in 0..n {
                let angle = tau * i as f64 / n as f64;
                let mut p = [0.; 3];
                p[(k + 1) % 3] = radius * angle.cos();
                p[(k + 2) % 3] = radius * angle.sin();
                if tube {
                    p[k] = t;
                }
                row.push(self.node(p)?);
            }
            if j > 0 {
                for i in 0..n {
                    let a = (i + 1) % n;
                    self.quad(if tube {
                        [prev[i], prev[a], row[a], row[i]]
                    } else {
                        [prev[i], row[i], row[a], prev[a]]
                    });
                }
            }
            prev = row;
        }
        Ok(())
    }
}
