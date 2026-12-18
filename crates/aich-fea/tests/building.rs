// Closed forms for constrained building frames.
// Unit spans and explicit mass or stiffness simplify the reference values.
use aich_fea::*;
use std::f64::consts::PI;

fn near(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-5 * y.abs().max(1.), "{x} != {y}");
}
fn column(n: usize) -> Model {
    let mut m = Model {
        materials: vec![Material {
            e: 10000.,
            g: 4000.,
            density: 0.,
            nu: 0.25,
        }],
        sections: vec![Section {
            a: 1.,
            iy: 0.0001,
            iz: 0.0001,
            j: 0.0002,
        }],
        members: vec![Member {
            nodes: [0, n],
            ..Member::default()
        }],
        cases: vec![Case {
            nodal: vec![(n, [-1., 0., 0., 0., 0., 0.])],
            ..Case::default()
        }],
        ..Model::default()
    };
    for i in 0..=n {
        m.nodes.push(Node {
            xyz: [i as f64 / n as f64, 0., 0.],
            fixed: [i == 0, i == 0 || i == n, true, true, true, false],
            ..Node::default()
        });
    }
    m
}
#[test]
fn euler() {
    let mut m = column(40);
    for fixed in [false, true] {
        m.nodes[0].fixed[5] = fixed;
        m.nodes[40].fixed[5] = fixed;
        let r = buckling(&m, 2).unwrap();
        near(r[0].factor, PI * PI * if fixed { 4. } else { 1. });
        if !fixed {
            near(r[1].factor, 4. * PI * PI);
        }
    }
    m.cases[0].nodal.clear();
    assert!(matches!(buckling(&m, 1), Err(Error::NoCompression { .. })));
}
#[test]
fn portal_sway() {
    let mut m = column(32);
    m.nodes[0].fixed = [true; 6];
    m.nodes[32].fixed = [false, false, true, true, true, true];
    for i in 0..=32 {
        let mut v = m.nodes[i].clone();
        v.xyz[2] = 2.;
        m.nodes.push(v);
    }
    m.members.push(Member {
        nodes: [33, 65],
        ..Member::default()
    });
    m.cases[0].nodal.push((65, [-1., 0., 0., 0., 0., 0.]));
    m.nodes[65].fixed[3] = false;
    m.nodes[65].fixed[2] = false;
    m.diaphragms.push(Diaphragm {
        master: 32,
        slaves: vec![65],
        normal: 0,
        lump: false,
    });
    near(buckling(&m, 1).unwrap()[0].factor, PI * PI);
}
#[test]
fn clear_span() {
    let mut m = column(2);
    m.nodes[0].fixed = [true; 6];
    m.nodes[2].fixed = [false; 6];
    m.cases[0].nodal.clear();
    m.cases[0].gravity = [0., -2., 0.];
    m.materials[0].density = 5.;
    m.members[0].offsets = [0.1, 0.2];
    m.cases[0].enforced.push((0, 1, 1.));
    let s = solve(&m).unwrap().remove(0);
    assert_eq!(s.members.len(), 1);
    near(s.reactions[0][1], 7.);
    near(s.reactions[0][5], 3.15);
    near(s.members[0].ends[0][5], 2.45);
    near(s.members[0].stations[1].x, 0.35);
    near(
        s.displacements[1][1],
        1. - 10. * 0.4f64.powi(2) * (6. * 0.49 - 4. * 0.7 * 0.4 + 0.16) / 24.,
    );
    for v in s.residual {
        near(v, 0.);
    }
}
#[test]
fn floor_torsion() {
    for k in [1., 3.] {
        let mut m = Model::default();
        for (y, s) in [(0., 0.), (-1., 1.), (1., k)] {
            m.nodes.push(Node {
                xyz: [0., y, 0.],
                fixed: [false, false, true, true, true, false],
                support_sign: [0; 6],
                springs: [s, s, 0., 0., 0., 0.],
                mass: [s, s, 0., 0., 0., 0.],
            });
        }
        m.diaphragms.push(Diaphragm {
            master: 0,
            slaves: vec![1, 2],
            normal: 2,
            lump: true,
        });
        m.cases.push(Case {
            nodal: vec![(0, [2., 0., 0., 0., 0., 0.])],
            ..Case::default()
        });
        for s in [solve(&m).unwrap(), pdelta(&m).unwrap()] {
            near(s[0].displacements[0][5], (1. - 1. / k) / 2.);
            near(s[0].displacements[2][0], 1. / k);
            for v in s[0].residual {
                near(v, 0.);
            }
        }
        for mode in modal(&m, 3).unwrap() {
            near(mode.period, 2. * PI);
        }
    }
}
#[test]
fn shear_building() {
    let mut m = column(1);
    m.nodes[0].fixed = [true; 6];
    m.nodes[1].fixed = [true, false, true, true, true, true];
    m.nodes[1].mass[1] = 12.;
    m.spectrum = Some(Spectrum {
        table: vec![(0., 1.), (4. * PI, 3.)],
        directions: vec![1],
        damping: 0.05,
    });
    let s = spectrum(&m, 1).unwrap().remove(0);
    near(s.srss.base_shear, 24.);
    near(s.cqc.ends[0][0][1], 24.);
    near(s.cqc.displacements[1][1], 2.);
    let mut node = m.nodes[1].clone();
    node.xyz[0] = 2.;
    m.nodes.push(node);
    m.members[0].nodes[1] = 2;
    m.spectrum.as_mut().unwrap().table = vec![(0., 1.)];
    let s = spectrum(&m, 2).unwrap().remove(0);
    near(s.effective_mass.iter().sum(), 24.);
    near(s.srss.base_shear, 12. * 1.8_f64.sqrt() * 2_f64.sqrt());
    let r = (3. - 5_f64.sqrt()) / 2.;
    let rho = 0.02 * (1. + r) * r.powf(1.5) / ((1. - r * r).powi(2) + 0.01 * r * (1. + r).powi(2));
    near(s.cqc.base_shear, 12. * (3.6 + 0.4 * rho).sqrt());
}

#[test]
fn building_digest() {
    let mut m = column(4);
    m.nodes[2].mass[1] = 1.;
    m.spectrum = Some(Spectrum {
        table: vec![(0., 2.)],
        directions: vec![1],
        damping: 0.05,
    });
    let digest = |bytes: Vec<u8>| {
        bytes.into_iter().fold(0xcbf29ce484222325u64, |h, b| {
            (h ^ u64::from(b)).wrapping_mul(1099511628211)
        })
    };
    let b = digest(serde_json::to_vec(&buckling(&m, 1).unwrap()).unwrap());
    let s = digest(serde_json::to_vec(&spectrum(&m, 1).unwrap()).unwrap());
    assert_eq!((b, s), (1234740291904690723, 7702115936767240564));
}

#[test]
fn segmented_loads_and_settlement() {
    let mut m = column(4);
    m.nodes[0].fixed = [true; 6];
    m.nodes[4].fixed = [true; 6];
    m.cases[0].nodal.clear();
    m.cases[0].loads = vec![
        Load {
            force: [0., -2., 0.],
            end: Some(1.),
            end_force: Some([0., -8., 0.]),
            ..Load::default()
        },
        Load {
            start: 0.5,
            force: [0., -3., 0.],
            ..Load::default()
        },
    ];
    m.cases.push(Case {
        enforced: vec![(4, 1, -0.1)],
        ..Case::default()
    });
    m.combinations.push(Combination {
        factors: vec![(0, 2.), (1, 0.5)],
        ..Combination::default()
    });
    let results = solve(&m).unwrap();
    let r = &results[2];
    near(r.displacements[4][1], -0.05);
    near(r.reactions[0][1] + r.reactions[4][1], 16.);
    near(
        r.reactions[0][5] + r.reactions[4][5] + r.reactions[4][1],
        9.,
    );
    near(
        r.members[0].stations[1].deflection[1],
        r.displacements[2][1],
    );
    near(r.members[0].stations[1].forces[1], -r.reactions[0][1] + 9.5);
    for v in r.residual {
        near(v, 0.);
    }
}
