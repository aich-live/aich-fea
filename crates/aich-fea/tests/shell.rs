// Square plates with unit side, unit pressure and unit flexural rigidity.
// Restrict in-plane motion for pure bending tests.
use aich_fea::*;
fn square(n: usize, clamped: bool) -> Model {
    let t: f64 = 0.01;
    let e = 12. * 0.91 / t.powi(3);
    let mut m = Model {
        materials: vec![Material {
            e,
            g: e / 2.6,
            nu: 0.3,
            density: 100.,
        }],
        ..Default::default()
    };
    let mut c = Case {
        name: "p".into(),
        ..Default::default()
    };
    for j in 0..=n {
        for i in 0..=n {
            let edge = i == 0 || j == 0 || i == n || j == n;
            let lock = edge && clamped;
            m.nodes.push(Node {
                xyz: [i as f64 / n as f64, j as f64 / n as f64, 0.],
                fixed: [true, true, edge, lock, lock, true],
                ..Default::default()
            });
            if i < n && j < n {
                let a = j * (n + 1) + i;
                c.pressures.push((m.shells.len(), [1.; 4]));
                m.shells.push(Shell {
                    nodes: [a, a + 1, a + n + 2, a + n + 1],
                    thickness: t,
                    material: 0,
                    kx_mod: 1.,
                    ky_mod: 1.,
                    plate: clamped,
                });
            }
        }
    }
    m.cases.push(c);
    m
}
#[test]
fn plate_convergence() {
    for (fixed, exact) in [(false, 0.004062), (true, 0.00126)] {
        let mut last = 1.;
        let mut prev = 0.;
        for n in [4, 8, 16, 32] {
            let mut m = square(n, fixed);
            for s in &mut m.shells {
                s.thickness /= 5.;
            }
            m.materials[0].e *= 125.;
            m.materials[0].g *= 125.;
            let s = solve(&m).unwrap().remove(0);
            let w = s.displacements[m.nodes.len() / 2][2];
            let err = (w / exact - 1.).abs();
            println!("clamped={fixed} n={n} w={w} relative={err}");
            let delta = (w - prev).abs();
            assert!(delta < last);
            last = delta;
            prev = w;
            assert!((s.reactions.iter().map(|v| v[2]).sum::<f64>() + 1.).abs() < 1e-7);
        }
        assert!((prev / exact - 1.).abs() < 0.005);
    }
}
#[test]
fn membrane_cantilever() {
    let mut m = square(1, false);
    m.materials[0] = Material {
        e: 1000.,
        g: 500.,
        nu: 0.,
        density: 1.,
    };
    for n in &mut m.nodes {
        n.fixed = [n.xyz[0] == 0., n.xyz[0] == 0., true, true, true, false];
    }
    m.cases[0].pressures.clear();
    m.cases[0].nodal = vec![
        (1, [0.5, 0., 0., 0., 0., 0.]),
        (3, [0.5, 0., 0., 0., 0., 0.]),
    ];
    let s = pdelta(&m).unwrap().remove(0);
    assert!((s.displacements[1][0] - 0.1).abs() < 1e-10);
    for row in s.shells[0] {
        assert!((row[0] - 1.).abs() < 1e-10);
    }
}
#[test]
fn pressure_and_weight() {
    let mut m = square(1, true);
    m.cases[0].pressures[0].1 = [0., 2., 2., 0.];
    m.cases[0].gravity = [0., 0., -1.];
    let s = solve(&m).unwrap().remove(0);
    for (i, r) in s.reactions.iter().enumerate() {
        assert!((r[2] - (if i % 2 == 0 { 1. } else { -1. }) / 12.).abs() < 1e-12);
    }
}
#[test]
fn plate_frequency() {
    let m = square(8, false);
    let f = modal(&m, 1).unwrap()[0].frequency;
    assert!((f / std::f64::consts::PI - 1.).abs() < 0.05, "{f}");
}

#[test]
fn skew_membrane_and_constant_curvature_patch() {
    let mut m = square(1, true);
    m.nodes[3].xyz[0] = 1.25;
    assert!(solve(&m).is_err());
    m.shells[0].plate = false;
    m.materials[0] = Material {
        e: 1200.,
        g: 600.,
        nu: 0.,
        density: 0.,
    };
    m.cases[0].pressures.clear();
    for (i, n) in m.nodes.iter().enumerate() {
        let [x, y, _] = n.xyz;
        for (j, v) in [x + 2. * y, 2. * x, -x * x / 2., 0., x, 0.]
            .into_iter()
            .enumerate()
        {
            m.cases[0].enforced.push((i, j, v));
        }
    }
    for sample in solve(&m).unwrap()[0].shells[0] {
        for (x, y) in sample
            .into_iter()
            .zip([12., 0., 24., 0.0001, 0., 0., 0., 0.])
        {
            assert!((x - y).abs() < 1e-10, "{sample:?}");
        }
    }
}

#[test]
fn compressed_square() {
    let n = 12;
    let mut m = square(n, false);
    m.materials[0].nu = 0.;
    m.materials[0].e = 12e6;
    m.materials[0].g = 6e6;
    for (i, node) in m.nodes.iter_mut().enumerate() {
        node.fixed[0] = i % (n + 1) == 0;
    }
    for j in 0..=n {
        let mut p = [0.; 6];
        p[0] = if j == 0 || j == n { -5. } else { -10. } / n as f64;
        m.cases[0].nodal.push((j * (n + 1) + n, p));
    }
    let center = m.nodes.len() / 2;
    let linear = solve(&m).unwrap()[0].displacements[center][2];
    let amplified = pdelta(&m).unwrap()[0].displacements[center][2];
    assert!(amplified > 1.25 * linear && amplified < 1.45 * linear);
    let critical = 10. * buckling(&m, 1).unwrap()[0].factor;
    assert!((critical / (4. * std::f64::consts::PI.powi(2)) - 1.).abs() < 0.05);
}
