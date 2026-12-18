// Verify cut equilibrium, generated support connectivity and periodicity.
// Exercise direct input and the expanded model round trip.
use aich_fea::{solve, surface::expand, surface::Report, Model};
use serde_json::{json, Value};

fn model(shape: Value) -> Model {
    serde_json::from_value(json!({
        "nodes":[], "members":[], "sections":[],
        "materials":[{"e":3e7,"g":1.5e7,"nu":0,"density":0}],
        "cases":[{"name":"L"}],
        "meshes":[{"shape":shape,"material":0,"size":0.5,"thickness":0.2}]
    }))
    .unwrap()
}

#[test]
fn coupled_piers() {
    let mut m = model(json!({"kind":"wall","width":4,"height":6,"fixed_base":true,
        "levels":[3,6],"openings":[[1,0,2,2]],"floors":[[6,0]]}));
    m.nodes.push(aich_fea::Node {
        xyz: [2., 6., 0.],
        ..Default::default()
    });
    m.diaphragms.push(aich_fea::Diaphragm {
        master: 0,
        normal: 1,
        slaves: vec![],
        lump: false,
    });
    m.cases[0].nodal.push((0, [2., -5., 0., 0., 0., 0.]));
    let result = solve(&m).unwrap().remove(0);
    let expanded = expand(m).unwrap();
    assert_eq!(expanded.diaphragms[0].slaves.len(), 8);
    let copy = serde_json::from_str(&serde_json::to_string(&expanded).unwrap()).unwrap();
    assert_eq!(solve(&copy).unwrap()[0].displacements, result.displacements);
    assert_eq!(result.surfaces.len(), 2);
    for cut in result.surfaces {
        let Report::Cut {
            level,
            storey,
            piers,
        } = cut
        else {
            panic!("missing cut")
        };
        assert_eq!(piers.len(), if level == 0. { 2 } else { 1 });
        assert!((storey.axial - 5.).abs() < 1e-8);
        assert!((storey.shear - 2.).abs() < 1e-8);
        assert!((storey.moment - 2. * (6. - level)).abs() < 1e-8);
        let sum: f64 = piers
            .iter()
            .map(|p| p.moment + p.axial * ((p.span[0] + p.span[1]) / 2. - 2.))
            .sum();
        assert!((sum - storey.moment).abs() < 1e-8);
    }
}

#[test]
fn annulus_seam() {
    let m = expand(model(
        json!({"kind":"annulus","inner":1,"outer":2,"segments":16}),
    ))
    .unwrap();
    assert_eq!(m.shells.len(), 32);
    assert_eq!(m.nodes.len(), 48);
    assert_eq!(m.shells[15].nodes[3], m.shells[0].nodes[0]);
}

#[test]
fn reject_invalid_domains() {
    for shape in [
        json!({"kind":"annulus","inner":2,"outer":1}),
        json!({"kind":"cylinder","radius":1,"height":1,"segments":2}),
        json!({"kind":"polygon","vertices":[[0,0],[2,0],[1,1],[2,2],[0,2]]}),
        json!({"kind":"mat","width":1,"depth":1,"ks":0}),
        json!({"kind":"wall","width":1,"height":1,"openings":[[0,0,2,1]]}),
    ] {
        assert!(expand(model(shape)).is_err());
    }
}

#[test]
fn hard_simple_support() {
    let mut m = expand(model(json!({"kind":"mat","width":8,"depth":8,"ks":1}))).unwrap();
    m.queries.clear();
    for n in &mut m.nodes {
        let [x, _, z] = n.xyz;
        let on_x = x == 0. || x == 8.;
        let on_z = z == 0. || z == 8.;
        n.springs = [0.; 6];
        n.fixed = [true, on_x || on_z, true, on_x, true, on_z];
    }
    m.cases[0].pressures = (0..m.shells.len()).map(|i| (i, [1.; 4])).collect();
    let mid = m.nodes.iter().position(|n| n.xyz == [4., 0., 4.]).unwrap();
    let w = -solve(&m).unwrap()[0].displacements[mid][1];
    let d = 3e7 * 0.2_f64.powi(3) / 12.;
    let err = (w * d / 8_f64.powi(4) / 0.004062 - 1.).abs();
    println!("hard support relative {err}");
    assert!(err < 0.01);
}
