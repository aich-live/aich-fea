// Closed-form checks in consistent units, length two unless specified.
// The reaction sums are checked independently of the reported residual.
use aich_fea::*;

fn node(xyz: Three, fixed: bool) -> Node {
    Node {
        xyz,
        fixed: [fixed; 6],
        ..Node::default()
    }
}
fn member(a: usize, b: usize) -> Member {
    Member {
        nodes: [a, b],
        ..Member::default()
    }
}
fn beam(force: Six) -> Model {
    Model {
        nodes: vec![node([0.; 3], true), node([2., 0., 0.], false)],
        members: vec![member(0, 1)],
        materials: vec![Material {
            e: 12.,
            g: 6.,
            nu: 0.,
            density: 1.,
        }],
        sections: vec![Section {
            a: 2.,
            iy: 2.,
            iz: 1.,
            j: 2.,
        }],
        cases: vec![Case {
            name: "load".into(),
            nodal: vec![(1, force)],
            loads: vec![],
            ..Case::default()
        }],
        ..Model::default()
    }
}
fn near(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-10, "{a} != {b}");
}
fn check(m: &Model, applied: &[Six]) -> Vec<Solution> {
    let results = solve(m).unwrap();
    assert_eq!(results.len(), applied.len());
    for (r, f) in results.iter().zip(applied) {
        let mut sum = *f;
        for (n, v) in m.nodes.iter().zip(&r.reactions) {
            for i in 0..6 {
                sum[i] += v[i];
            }
            for [i, j, k] in [[0, 1, 2], [1, 2, 0], [2, 0, 1]] {
                sum[i + 3] += n.xyz[j] * v[k] - n.xyz[k] * v[j];
            }
        }
        for a in sum.into_iter().chain(r.residual) {
            near(a, 0.);
        }
    }
    results
}
fn run(m: &Model, applied: Six) -> Solution {
    check(m, &[applied]).pop().unwrap()
}

#[test]
fn cantilever_force_moment_torsion() {
    let m = beam([0., 3., 0., 6., 0., 2.]);
    let r = run(&m, [0., 3., 0., 6., 0., 8.]);
    let u = r.displacements[1];
    near(u[1], 1.);
    near(u[5], 10. / 12.);
    near(u[3], 1.);
    let mid = &r.members[0].stations[1];
    near(mid.forces[3], 6.);
    near(mid.forces[5], 5.);
    near(mid.deflection[1], 3.5 / 12.);
}
fn udl() -> Model {
    let mut m = beam([0.; 6]);
    m.nodes[1].fixed = [true; 6];
    m.cases[0].loads.push(Load {
        force: [0., -6., 0.],
        end: Some(2.),
        end_force: Some([0., -6., 0.]),
        ..Load::default()
    });
    m
}
const UNIFORM: Six = [0., -12., 0., 0., 0., -12.];
#[test]
fn fixed_fixed() {
    let r = run(&udl(), UNIFORM);
    near(r.reactions[0][5], 2.);
    near(r.reactions[1][5], -2.);
    near(r.members[0].stations[1].deflection[1], -1. / 48.);
}
#[test]
fn propped() {
    let mut m = udl();
    m.nodes[1].fixed[5] = false;
    let r = run(&m, UNIFORM);
    near(r.reactions[1][1], 4.5);
    near(r.reactions[0][5], 3.);
}
#[test]
fn released_both_ends() {
    let mut m = udl();
    m.members[0].releases[5] = true;
    m.members[0].releases[11] = true;
    let r = run(&m, UNIFORM);
    for v in r.reactions {
        near(v[1], 6.);
        near(v[5], 0.);
    }
    near(r.members[0].stations[1].deflection[1], -5. / 48.);
}
#[test]
fn ramp_and_point() {
    let mut m = beam([0.; 6]);
    let q = &mut m.cases[0].loads;
    q.push(Load {
        force: [0., 0., 6.],
        start: 1.,
        ..Load::default()
    });
    q.push(Load {
        end: Some(2.),
        end_force: Some([0., 0., 3.]),
        ..Load::default()
    });
    let r = run(&m, [0., 0., 9., 0., -10., 0.]);
    let stations = &r.members[0].stations;
    near(stations[1].forces[2], 2.25);
    near(
        stations[2].deflection[2],
        (5. + 3. * 16. * 11. / 120.) / 24.,
    );
    near(stations[2].deflection[2], r.displacements[1][2]);
}
#[test]
fn spring_and_factors() {
    let mut m = beam([12., 0., 0., 0., 0., 0.]);
    m.nodes[1].springs[0] = 12.;
    m.cases.push(Case {
        nodal: vec![(1, [6., 0., 0., 0., 0., 0.])],
        ..Case::default()
    });
    m.combinations.push(Combination {
        name: "total".into(),
        factors: vec![(0, 2.), (1, -1.)],
    });
    let results = check(&m, &[12., 6., 18.].map(|x| [x, 0., 0., 0., 0., 0.]));
    near(results[2].displacements[1][0], 0.75);
    near(results[2].reactions[1][0], -9.);
}
#[test]
fn inclined_and_skew() {
    for [x, y, z] in [[3., 4., 0.], [1., 2., 2.]] {
        let mut m = beam([x, y, z, 0., 0., 0.]);
        m.nodes[1].xyz = [x, y, z];
        m.members[0].roll = 0.3;
        let r = run(&m, [x, y, z, 0., 0., 0.]);
        let l = libm::sqrt(x * x + y * y + z * z);
        near(r.displacements[1][1], y * l / 24.);
        near(r.members[0].stations[1].forces[0], l);
    }
}
fn portal(count: usize) {
    let mut m = beam([0.; 6]);
    m.nodes.clear();
    m.members.clear();
    m.cases[0].nodal.clear();
    for k in 0..count {
        let z = 2. * k as f64;
        for x in [0., 2.] {
            let i = m.nodes.len();
            m.nodes.push(node([x, 0., z], true));
            let mut top = node([x, 2., z], false);
            top.fixed[1] = true;
            m.nodes.push(top);
            m.members.push(Member {
                reference: Some([-1., 0., 0.]),
                ..member(i, i + 1)
            });
            m.cases[0].nodal.push((i + 1, [12.6, 0., 0., 0., 0., 0.]));
            if k > 0 {
                m.members.push(member(i - 3, i + 1));
            }
        }
        m.members.push(member(k * 4 + 1, k * 4 + 3));
    }
    let p = 25.2 * count as f64;
    let r = run(&m, [p, 0., 0., 0., p * (count - 1) as f64, -2. * p]);
    for u in r.displacements.iter().skip(1).step_by(2) {
        near(u[0], 1.);
        near(u[5], -0.3);
    }
}
#[test]
fn plane_portal() {
    portal(1);
}
#[test]
fn spatial_portal() {
    portal(2);
}
#[test]
fn mechanism() {
    let mut m = beam([0.; 6]);
    m.members[0].releases[11] = true;
    assert_eq!(
        solve(&m).unwrap_err(),
        Error::Instability {
            node: 1,
            dof: "rz".into()
        }
    );
}
#[test]
fn digest() {
    let mut m = beam([1., 2., 3., 4., 5., 6.]);
    m.nodes[1].xyz = [1., 2., 2.];
    m.members[0].roll = 0.37;
    let r = run(&m, [1., 2., 3., 6., 4., 6.]);
    let bytes = serde_json::to_vec(&r).unwrap();
    let hash = bytes.iter().fold(0xcbf29ce484222325u64, |h, &b| {
        (h ^ u64::from(b)).wrapping_mul(1099511628211)
    });
    assert_eq!(hash, 8_933_975_379_453_706_526);
}

#[test]
fn rolled_global_point() {
    let mut m = beam([0.; 6]);
    m.members[0].roll = std::f64::consts::FRAC_PI_2;
    m.cases[0].loads.push(Load {
        global: true,
        start: 1.,
        force: [0., 6., 0.],
        ..Load::default()
    });
    let r = run(&m, [0., 6., 0., 0., 0., 6.]);
    near(r.displacements[1][1], 5. / 24.);
    near(r.members[0].stations[1].deflection[2], -1. / 12.);
    near(r.members[0].stations[0].forces[2], -6.);
}

#[test]
fn partial_axial_ramp() {
    let mut m = beam([0.; 6]);
    m.cases[0].loads.push(Load {
        start: 0.5,
        end: Some(1.5),
        force: [2., 0., 0.],
        end_force: Some([8., 0., 0.]),
        ..Load::default()
    });
    let r = run(&m, [5., 0., 0., 0., 0., 0.]);
    near(r.displacements[1][0], 5.5 / 24.);
    near(r.members[0].stations[1].forces[0], 3.25);
    near(r.members[0].stations[2].deflection[0], 5.5 / 24.);
}

#[test]
fn unrestrained_frame() {
    let mut m = beam([0.; 6]);
    m.nodes[0].fixed = [false; 6];
    assert!(matches!(solve(&m), Err(Error::Instability { .. })));
}
