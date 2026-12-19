// Owned input records and ordered results.
// Global and local vectors both put translations first.
use serde::{Deserialize, Serialize};
pub type Six = [f64; 6];
pub type Three = [f64; 3];

#[derive(Clone, Debug, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub struct Model {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub queries: Vec<crate::surface::Query>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub meshes: Vec<crate::surface::Generator>,
    pub nodes: Vec<Node>,
    pub materials: Vec<Material>,
    #[serde(deserialize_with = "crate::steel::sections")]
    pub sections: Vec<Section>,
    pub members: Vec<Member>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub shells: Vec<Shell>,
    #[serde(default)]
    pub pdelta: PDelta,
    #[serde(default)]
    pub activation: Iteration,
    #[serde(default)]
    pub modes: Option<usize>,
    #[serde(default)]
    pub cases: Vec<Case>,
    #[serde(default)]
    pub combinations: Vec<Combination>,
    #[serde(default)]
    pub stations: Vec<f64>,
    #[serde(default)]
    pub diaphragms: Vec<Diaphragm>,
    #[serde(default)]
    pub spectrum: Option<Spectrum>,
    #[serde(default)]
    pub combination: usize,
}

#[derive(Clone, Debug, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub struct Node {
    pub xyz: Three,
    #[serde(default)]
    pub fixed: [bool; 6],
    #[serde(default)]
    pub mass: Six,
    #[serde(default)]
    pub springs: Six,
    #[serde(default)]
    pub support_sign: [i8; 6],
}

#[derive(Clone, Debug, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub struct Material {
    pub e: f64,
    pub g: f64,
    pub nu: f64,
    pub density: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub struct Section {
    pub a: f64,
    pub iy: f64,
    pub iz: f64,
    pub j: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Member {
    pub nodes: [usize; 2],
    pub material: usize,
    pub section: usize,
    pub reference: Option<Three>,
    #[serde(default)]
    pub roll: f64,
    #[serde(default)]
    pub offsets: [f64; 2],
    #[serde(default)]
    pub releases: [bool; 12],
    pub axial_spring: Option<f64>,
    pub shear_areas: Option<[f64; 2]>,
    #[serde(default)]
    pub tension_only: bool,
    #[serde(default)]
    pub compression_only: bool,
    /// Include this member's geometric stiffness in either P-Δ formulation.
    #[serde(default = "enabled")]
    pub geometric: bool,
    #[serde(skip)]
    pub inactive: bool,
}

fn enabled() -> bool {
    true
}

impl Default for Member {
    fn default() -> Self {
        Self {
            nodes: [0; 2],
            material: 0,
            section: 0,
            reference: None,
            roll: 0.,
            offsets: [0.; 2],
            releases: [false; 12],
            axial_spring: None,
            shear_areas: None,
            tension_only: false,
            compression_only: false,
            geometric: true,
            inactive: false,
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub struct Case {
    pub name: String,
    #[serde(default)]
    pub nodal: Vec<(usize, Six)>,
    #[serde(default)]
    pub loads: Vec<Load>,
    #[serde(default)]
    pub gravity: Three,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub pressures: Vec<(usize, [f64; 4])>,
    #[serde(default)]
    pub enforced: Vec<(usize, usize, f64)>,
}

#[derive(Clone, Debug, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub struct Combination {
    pub name: String,
    pub factors: Vec<(usize, f64)>,
}

#[derive(Clone, Debug, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub struct Load {
    pub member: usize,
    #[serde(default)]
    pub global: bool,
    pub start: f64,
    pub force: Three,
    pub end: Option<f64>,
    pub end_force: Option<Three>,
}

#[derive(Clone, Debug, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub struct Solution {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub surfaces: Vec<crate::surface::Report>,
    pub name: String,
    pub displacements: Vec<Six>,
    pub reactions: Vec<Six>,
    pub members: Vec<Response>,
    pub residual: Six,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub shells: Vec<[[f64; 8]; 5]>,
}

#[derive(Clone, Debug, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub struct Response {
    pub ends: [Six; 2],
    pub stations: Vec<Station>,
}

#[derive(Clone, Debug, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub struct Station {
    pub x: f64,
    pub forces: Six,
    pub deflection: Three,
}

#[derive(Debug, Serialize, PartialEq)]
pub enum Error {
    Invalid(String),
    ActivationLimit { name: String, iterations: usize },
    NoCompression { name: String },
    Buckling { name: String, iteration: usize },
    NonConvergence { name: String, iterations: usize },
    Instability { node: usize, dof: String },
}
pub(crate) fn singular(i: usize) -> Error {
    Error::Instability {
        node: i / 6,
        dof: ["ux", "uy", "uz", "rx", "ry", "rz"][i % 6].into(),
    }
}
pub(crate) fn require(ok: bool, msg: &str) -> Result<(), Error> {
    ok.then_some(()).ok_or_else(|| Error::Invalid(msg.into()))
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PDelta {
    pub tolerance: f64,
    pub max_iterations: usize,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub chord_only: bool,
}
impl Default for PDelta {
    fn default() -> Self {
        let iteration = Iteration::default();
        Self {
            tolerance: iteration.tolerance,
            max_iterations: iteration.max_iterations,
            chord_only: false,
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Iteration {
    pub tolerance: f64,
    pub max_iterations: usize,
}
impl Default for Iteration {
    fn default() -> Self {
        Self {
            tolerance: 1e-10,
            max_iterations: 30,
        }
    }
}

#[derive(Debug, Serialize)]
pub struct Mode {
    pub frequency: f64,
    pub period: f64,
    pub shape: Vec<Six>,
    pub participation: Three,
    pub effective_mass: Three,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Diaphragm {
    pub master: usize,
    pub slaves: Vec<usize>,
    pub normal: usize,
    #[serde(default)]
    pub lump: bool,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Spectrum {
    pub table: Vec<(f64, f64)>,
    pub directions: Vec<usize>,
    pub damping: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Shell {
    pub nodes: [usize; 4],
    pub material: usize,
    pub thickness: f64,
    #[serde(default = "one")]
    pub kx_mod: f64,
    #[serde(default = "one")]
    pub ky_mod: f64,
    #[serde(default)]
    pub plate: bool,
}
fn one() -> f64 {
    1.
}
