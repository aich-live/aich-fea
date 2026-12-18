// Elastic properties in millimetres. Local y runs along the depth.
// Source units and approximations are listed in PROVENANCE.md.
use crate::{Error, Section};
use serde::{Deserialize, Serialize};

#[derive(Serialize, Debug)]
pub struct Shape {
    pub depth: f64,
    pub width: f64,
    pub section: Section,
}

pub fn steel(name: &str) -> Result<Shape, Error> {
    let key = name.to_ascii_uppercase().replace(' ', "").replace('×', "X");
    let (scale, [depth, width, a, iy, iz, j]) = match key.as_str() {
        "W8X10" => (25.4, [7.89, 3.94, 2.96, 2.09, 30.8, 0.0426]),
        "W10X12" => (25.4, [9.87, 3.96, 3.54, 2.18, 53.8, 0.0547]),
        "W12X26" => (25.4, [12.22, 6.49, 7.65, 17.3, 204., 0.3]),
        "W14X90" => (25.4, [14.02, 14.52, 26.5, 362., 999., 4.06]),
        "HSS4X4X1/4" => (25.4, [4., 4., 3.37, 7.8, 7.8, 12.8]),
        "HSS6X6X1/4" => (25.4, [6., 6., 5.24, 28.6, 28.6, 45.6]),
        "PIPE2STD" => round(25.4, 2.375, 0.154),
        "PIPE4STD" => round(25.4, 4.5, 0.237),
        "PIPE6STD" => round(25.4, 6.625, 0.28),
        "IPE100" => metric(100., 55., 10.32, 15.92, 171., 1.2),
        "IPE200" => metric(200., 100., 28.48, 142.4, 1943., 6.98),
        "IPE300" => metric(300., 150., 53.81, 603.8, 8356., 20.1),
        "HEA200" => metric(190., 200., 53.83, 1336., 3692., 20.98),
        "HEA300" => metric(290., 300., 112.5, 6310., 18260., 85.17),
        "HEB200" => metric(200., 200., 78.08, 2003., 5696., 59.6),
        "HEB300" => metric(300., 300., 149.1, 8563., 25170., 185.),
        "UPN100" => metric(100., 50., 13.5, 29.1, 205., 2.91),
        "UPN200" => metric(200., 75., 32.2, 148., 1910., 11.9),
        "CHS60.3X4" => round(1., 60.3, 4.),
        "CHS114.3X5" => round(1., 114.3, 5.),
        "CHS168.3X6.3" => round(1., 168.3, 6.3),
        "RHS100X50X5" => metric(100., 50., 13.7, 54.3, 167., 135.),
        "RHS150X100X5" => metric(150., 100., 23.7, 392., 739., 807.),
        "SHS80X80X5" => metric(80., 80., 14.7, 137., 137., 217.),
        "SHS100X100X5" => metric(100., 100., 18.7, 279., 279., 439.),
        "H200X100X5.5X8" => metric(200., 100., 27.16, 134., 1840., plate(200., 100., 5.5, 8.)),
        "H300X150X6.5X9" => metric(300., 150., 46.78, 508., 7210., plate(300., 150., 6.5, 9.)),
        _ => return Err(Error::Invalid("unknown steel section".into())),
    };
    let square = scale * scale;
    let fourth = square * square;
    let section = Section {
        a: a * square,
        iy: iy * fourth,
        iz: iz * fourth,
        j: j * fourth,
    };
    Ok(Shape {
        depth: depth * scale,
        width: width * scale,
        section,
    })
}

fn plate(d: f64, b: f64, w: f64, t: f64) -> f64 {
    (2. * b * t * t * t + (d - 2. * t) * w * w * w) / 30000.
}
fn metric(d: f64, b: f64, a: f64, y: f64, z: f64, j: f64) -> (f64, [f64; 6]) {
    (1., [d, b, a * 100., y * 1e4, z * 1e4, j * 1e4])
}
fn round(scale: f64, d: f64, t: f64) -> (f64, [f64; 6]) {
    let u = d * d;
    let v = (d - 2. * t) * (d - 2. * t);
    let a = std::f64::consts::PI * (u - v) / 4.;
    let i = a * (u + v) / 16.;
    (scale, [d, d, a, i, i, 2. * i])
}

pub(crate) fn sections<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Vec<Section>, D::Error> {
    #[derive(Deserialize)]
    #[serde(untagged)]
    enum Input {
        Name(String),
        Values(Section),
    }
    Vec::<Input>::deserialize(d)?
        .into_iter()
        .map(|v| match v {
            Input::Name(name) => steel(&name)
                .map(|s| s.section)
                .map_err(|_| serde::de::Error::custom("unknown steel section")),
            Input::Values(s) => Ok(s),
        })
        .collect()
}
