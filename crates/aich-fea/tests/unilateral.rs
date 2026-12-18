// Closed forms use unit length, unit flexural rigidity and unit shear modulus.
// Positive local extensions activate tension links.
use aich_fea::*;

fn beam() -> Model {
    let mut m = Model::default();
    m.nodes.push(Node {
        fixed: [true; 6],
        ..Default::default()
    });
    m.nodes.push(Node {
        xyz: [1., 0., 0.],
        ..Default::default()
    });
    m.materials.push(Material {
        e: 1.,
        g: 1.,
        ..Default::default()
    });
    m.sections.push(Section {
        a: 1.,
        iy: 1.,
        iz: 1.,
        j: 1.,
    });
    m.members.push(Member {
        nodes: [0, 1],
        shear_areas: Some([2., 4.]),
        ..Default::default()
    });
    m.cases.push(Case {
        name: "forward".into(),
        ..Default::default()
    });
    m
}
fn near(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-11, "{a} vs {b}");
}
#[test]
fn deep_cantilever() {
    let mut m = beam();
    m.cases[0].nodal.push((1, [0., 1., 1., 0., 0., 0.]));
    let r = &solve(&m).unwrap()[0];
    for (i, area) in [(1, 2.), (2, 4.)] {
        near(r.displacements[1][i], 1. / 3. + 1. / area);
        near(
            r.members[0].stations[1].deflection[i],
            5. / 48. + 0.5 / area,
        );
    }
}
#[test]
fn fixed_point_load() {
    let mut m = beam();
    m.nodes[1].fixed = [true; 6];
    m.cases[0].loads.push(Load {
        force: [0., 1., 0.],
        start: 0.5,
        ..Default::default()
    });
    let r = &solve(&m).unwrap()[0];
    near(r.members[0].stations[1].deflection[1], 1. / 192. + 1. / 8.);
    m.cases[0].loads[0].start = 0.25;
    let r = &solve(&m).unwrap()[0];
    near(-r.reactions[0][1], (0.84375 + 6. * 0.75) / 7.);
    near(r.members[0].stations[2].deflection[1], 0.);
}
#[test]
fn reversing_combinations() {
    let mut m = beam();
    m.cases[0].nodal.push((1, [0.01, 0., 0., 0., 0., 0.]));
    m.combinations.push(Combination {
        name: "reverse".into(),
        factors: vec![(0, -1.)],
    });
    m.members.push(Member {
        nodes: [0, 1],
        axial_spring: Some(1.),
        tension_only: true,
        ..Default::default()
    });
    m.nodes[1].springs[0] = 3.;
    m.nodes[1].support_sign[0] = -1;
    let r = solve(&m).unwrap();
    near(r[0].displacements[1][0], 0.005);
    near(r[1].displacements[1][0], -0.0025);
    for result in [r, pdelta(&m).unwrap()] {
        near(result[1].members[1].ends[0][0], 0.);
        near(result[0].reactions[1][0], 0.);
        assert!(result[1].reactions[1][0] > 0.);
    }
    m.activation.max_iterations = 1;
    assert!(matches!(
        solve(&m),
        Err(Error::ActivationLimit { iterations: 1, .. })
    ));
}
#[test]
fn contact_and_catalog() {
    let mut m = beam();
    m.nodes[1].fixed[1] = true;
    m.nodes[1].support_sign[1] = -1;
    m.cases[0].nodal.push((1, [0., 1., 0., 0., 0., 0.]));
    near(solve(&m).unwrap()[0].displacements[1][1], 5. / 6.);
    near(steel("W8x10").unwrap().section.a, 2.96 * 25.4 * 25.4);
    assert!(steel("unknown").is_err());
}
