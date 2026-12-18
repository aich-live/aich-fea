// Connected five-by-five grids with fixed bases.
// Reference frequencies and load factors from block inverse iteration.
use aich_fea::*;

fn grid(levels: usize) -> Model {
    let mut m = Model {
        materials: vec![Material {
            e: 210e6,
            g: 81e6,
            nu: 0.2962962962962963,
            density: 78.,
        }],
        sections: vec![Section {
            a: 0.01,
            iy: 7e-5,
            iz: 9e-5,
            j: 5e-5,
        }],
        cases: vec![Case::default()],
        spectrum: Some(Spectrum {
            table: vec![(0., 1.)],
            directions: vec![2],
            damping: 0.05,
        }),
        ..Model::default()
    };
    for level in 0..=levels {
        for z in 0..5 {
            for x in 0..5 {
                let i = m.nodes.len();
                m.nodes.push(Node {
                    xyz: [4. * x as f64, 3. * level as f64, 5. * z as f64],
                    fixed: [level == 0; 6],
                    ..Node::default()
                });
                if level > 0 {
                    connect(&mut m, i, x, z);
                }
            }
        }
    }
    m
}

fn connect(m: &mut Model, i: usize, x: usize, z: usize) {
    m.cases[0].nodal.push((i, [1., -10., 2., 0., 0., 0.]));
    for (step, active) in [(25, true), (1, x > 0), (5, z > 0)] {
        if active {
            m.members.push(Member {
                nodes: [i - step, i],
                reference: Some(if step == 25 {
                    [-1., 0., 0.]
                } else {
                    [0., 1., 0.]
                }),
                ..Member::default()
            });
        }
    }
}

fn check(m: &Model, frequencies: [f64; 3], factors: [f64; 2]) {
    for count in [2, 3] {
        let modes = modal(m, count).unwrap();
        assert_eq!(modes.len(), count);
        for (mode, expected) in modes.iter().zip(frequencies) {
            assert!(((mode.frequency / expected).powi(2) - 1.).abs() <= 1e-9);
        }
    }
    let modes = buckling(m, 2).unwrap();
    assert_eq!(modes.len(), 2);
    for (mode, expected) in modes.iter().zip(factors) {
        assert!((mode.factor / expected - 1.).abs() <= 1e-9);
    }
}

#[test]
fn connected_modes() {
    check(
        &grid(1),
        [4.264499354548594, 4.693293995654595, 4.750330465613444],
        [1237.2759350789681, 1342.7849881633433],
    );
}

#[cfg(feature = "parallel")]
#[test]
fn connected_bytes() {
    let m = grid(1);
    let run = |threads| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| {
                serde_json::to_vec(&(
                    modal(&m, 3).unwrap(),
                    buckling(&m, 2).unwrap(),
                    spectrum(&m, 2).unwrap(),
                ))
                .unwrap()
            })
    };
    assert!(run(1) == run(4));
}

#[test]
fn repeated_first_pair() {
    let mut m = grid(1);
    let offset = m.nodes.len();
    for mut node in m.nodes.clone() {
        node.xyz[0] += 30.;
        m.nodes.push(node);
    }
    for mut member in m.members.clone() {
        member.nodes = member.nodes.map(|i| i + offset);
        m.members.push(member);
    }
    for (i, load) in m.cases[0].nodal.clone() {
        m.cases[0].nodal.push((i + offset, load));
    }
    check(
        &m,
        [4.264499354548594, 4.264499354548594, 4.693293995654595],
        [1237.2759350789681; 2],
    );
}
