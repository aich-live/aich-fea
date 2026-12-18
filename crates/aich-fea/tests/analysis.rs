// Mesh convergence, inertial participation and compression limits.
// The planar beam has unit length, flexural rigidity and line mass.
use aich_fea::*;
use std::f64::consts::{PI, TAU};

fn beam(n: usize, pinned: bool) -> Model {
    let mut m = Model::default();
    m.materials.push(Material {
        e: 1.,
        g: 1.,
        density: 1.,
        nu: 0.,
    });
    m.sections.push(Section {
        a: 1.,
        iy: 1.,
        iz: 1.,
        j: 1.,
    });
    for i in 0..=n {
        m.nodes.push(Node {
            xyz: [i as f64 / n as f64, 0., 0.],
            fixed: [
                true,
                i == 0 || (pinned && i == n),
                true,
                true,
                true,
                i == 0 && !pinned,
            ],
            ..Node::default()
        });
        if i > 0 {
            m.members.push(Member {
                nodes: [i - 1, i],
                ..Member::default()
            });
        }
    }
    m
}
#[test]
fn mesh_convergence() {
    for (pinned, beta) in [(false, 1.875104068711961), (true, PI)] {
        let mut previous = 1.;
        for n in [1, 2, 4, 8, 16] {
            let modes = modal(&beam(n, pinned), 2).unwrap();
            assert!(modes[1].frequency > modes[0].frequency);
            let error = (modes[0].frequency * TAU / (beta * beta) - 1.).abs();
            assert!(error < previous, "{n} {error}");
            previous = error;
        }
        assert!(previous < 2e-6);
    }
}
#[test]
fn nodal_mass_and_massless_rotation() {
    let mut m = beam(1, false);
    m.materials[0].density = 0.;
    assert!(modal(&m, 1).is_err());
    m.nodes[1].mass[1] = 3.;
    let mode = &modal(&m, 1).unwrap()[0];
    assert!((mode.period - TAU).abs() < 1e-10);
    assert!((mode.effective_mass[1] - 3.).abs() < 1e-10);
    assert!((mode.participation[1] * mode.shape[1][1] - 1.).abs() < 1e-10);
    assert!(modal(&m, 2).is_err());
}
fn column() -> Model {
    let mut m = beam(1, false);
    m.nodes[1].fixed[0] = false;
    m.materials[0].e = 1e6;
    m.sections[0].iz = 1e-6;
    m.cases.push(Case {
        name: "P".into(),
        nodal: vec![(1, [-1., 1., 0., 0., 0., 0.])],
        loads: vec![],
        ..Case::default()
    });
    m.combinations.push(Combination {
        name: "double".into(),
        factors: vec![(0, 2.)],
    });
    m
}
#[test]
fn compression_and_limits() {
    let mut m = column();
    let r = pdelta(&m).unwrap();
    assert!(r[0].displacements[1][1] > 1. / 3.);
    assert!(r[1].displacements[1][1] > 2. * r[0].displacements[1][1]);
    m.pdelta.max_iterations = 1;
    assert!(matches!(pdelta(&m), Err(Error::NonConvergence { .. })));
    m.pdelta.max_iterations = 30;
    m.combinations[0].factors[0].1 = 3.;
    assert!(matches!(pdelta(&m), Err(Error::Buckling { .. })));
}

#[cfg(feature = "parallel")]
#[test]
fn thread_hashes() {
    let mut m = column();
    m.members.resize(96, m.members[0].clone());
    let digest = |threads| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| {
                let bytes = serde_json::to_vec(&(
                    solve(&m).unwrap(),
                    pdelta(&m).unwrap(),
                    modal(&m, 2).unwrap(),
                ))
                .unwrap();
                bytes.into_iter().fold(0xcbf29ce484222325u64, |h, b| {
                    (h ^ u64::from(b)).wrapping_mul(1099511628211)
                })
            })
    };
    let h = digest(1);
    assert_eq!(h, digest(2));
    assert_eq!(h, digest(8));
}

#[test]
fn loaded_station_matches_end() {
    let mut m = column();
    m.cases[0].loads.push(Load {
        start: 0.3,
        force: [0., -0.1, 0.],
        ..Load::default()
    });
    for solution in pdelta(&m).unwrap() {
        let response = &solution.members[0];
        let tip = response.stations.last().unwrap();
        for (x, y) in tip.deflection.iter().zip(solution.displacements[1]) {
            assert!((x - y).abs() < 1e-9);
        }
        for (x, y) in tip.forces.iter().zip(response.ends[1]) {
            assert!((x - y).abs() < 1e-9);
        }
    }
}
