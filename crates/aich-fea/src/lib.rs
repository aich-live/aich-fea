// Static and modal analysis of spatial frames.
// Linear cases share one factorization. Geometric updates refactor per combination.
#![forbid(unsafe_code)]
mod building;
use building::physical::Mesh;
pub use building::{buckling, spectrum, BucklingMode, Directional, Peak};
mod activation;
mod element;
mod loads;
mod mass;
mod modal;
mod model;
mod shell;
mod sparse;
mod steel;
pub mod surface;
use element::*;
use loads::*;
pub use modal::modal;
pub use model::*;
use sparse::Factor;
use std::array::from_fn;
pub use steel::{steel, Shape};

fn validate(m: &Model) -> Result<(), Error> {
    require(!m.nodes.is_empty(), "missing nodes")?;
    for node in &m.nodes {
        require(
            node.xyz.iter().all(|x| x.is_finite())
                && node.mass.iter().all(|&v| v >= 0. && v.is_finite())
                && node.springs.iter().all(|&k| k >= 0. && k.is_finite()),
            "invalid node",
        )?;
    }
    let positive = |x: f64| x.is_finite() && x > 0.;
    for v in &m.materials {
        require(
            positive(v.e)
                && positive(v.g)
                && v.nu > -1.
                && v.nu < 0.5
                && v.density >= 0.
                && v.density.is_finite(),
            "invalid material",
        )?;
    }
    for s in &m.sections {
        require(
            [s.a, s.iy, s.iz, s.j].into_iter().all(positive),
            "invalid section",
        )?;
    }
    require(
        m.stations.iter().all(|&x| (0.0..=1.).contains(&x)),
        "invalid station",
    )
}

fn ordered<T: Send>(count: usize, f: impl Fn(usize) -> T + Sync + Send) -> Vec<T> {
    #[cfg(feature = "parallel")]
    if count >= 64 {
        use rayon::prelude::*;
        return (0..count).into_par_iter().map(f).collect();
    }
    (0..count).map(f).collect()
}

fn assemble(m: &Model, axial: &[f64]) -> Result<(Vec<Element>, Factor), Error> {
    let elements = ordered(m.members.len(), |i| {
        Element::new(m, &m.members[i], axial[i])
    })
    .into_iter()
    .collect::<Result<Vec<_>, _>>()?;
    shell::validate_geometry(m)?;
    let mut factor = Factor::new(m, building::links(m)?);
    for e in &elements {
        e.assemble(&mut factor);
    }
    shell::assemble(m, &mut factor)?;
    factor.factor()?;
    Ok((elements, factor))
}

pub fn solve(m: &Model) -> Result<Vec<Solution>, Error> {
    statics(m, false)
}
pub fn pdelta(m: &Model) -> Result<Vec<Solution>, Error> {
    let opts = &m.pdelta;
    require(
        opts.tolerance.is_finite() && opts.tolerance > 0. && opts.max_iterations > 0,
        "invalid iteration settings",
    )?;
    statics(m, true)
}
fn statics(m: &Model, second: bool) -> Result<Vec<Solution>, Error> {
    let mesh = Mesh::new(m)?;
    let m = &mesh.model;
    require(!m.cases.is_empty(), "missing cases")?;
    let initial = assemble(m, &vec![0.; m.members.len()])?;
    let run =
        |name: &str, terms: &[(usize, f64)]| activation::run(m, &initial, name, terms, second);

    let mut results = Vec::new();
    for (i, c) in m.cases.iter().enumerate() {
        results.push(run(&c.name, &[(i, 1.)])?);
    }
    for c in &m.combinations {
        results.push(run(&c.name, &c.factors)?);
    }
    for s in &mut results {
        mesh.join(s);
    }
    Ok(results)
}
fn scatter(rhs: &mut [Six], e: &Element, v: Vector) {
    for (i, value) in e.global(v).into_iter().enumerate() {
        rhs[e.nodes[i / 6]][i % 6] += value;
    }
}
fn collect_loads(
    m: &Model,
    elements: &[Element],
    terms: &[(usize, f64)],
    rhs: &mut [Six],
    loads: &mut [Vec<Span>],
) -> Result<(), Error> {
    for &(i, k) in terms {
        require(i < m.cases.len() && k.is_finite(), "invalid factor")?;
        for &(n, v) in &m.cases[i].nodal {
            require(n < rhs.len(), "invalid node index")?;
            for (a, b) in rhs[n].iter_mut().zip(v) {
                *a += k * b;
            }
        }
        let g = m.cases[i].gravity;
        if g != [0.; 3] {
            for (j, e) in elements.iter().enumerate() {
                let v = &m.members[j];
                if v.inactive || v.axial_spring.is_some() {
                    continue;
                }
                let force =
                    g.map(|a| a * m.materials[v.material].density * m.sections[v.section].a);
                let q = Load {
                    member: j,
                    global: true,
                    force,
                    end: Some(e.l),
                    end_force: Some(force),
                    ..Load::default()
                };
                loads[j].push(Span::new(e, &q, k)?);
            }
        }
        for q in &m.cases[i].loads {
            require(q.member < elements.len(), "invalid load member")?;
            let v = &m.members[q.member];
            require(v.axial_spring.is_none(), "loads on axial spring")?;
            if !v.inactive {
                loads[q.member].push(Span::new(&elements[q.member], q, k)?);
            }
        }
    }
    Ok(())
}

fn analyze(
    m: &Model,
    elements: &[Element],
    factor: &Factor,
    name: &str,
    terms: &[(usize, f64)],
) -> Result<(Solution, Vec<f64>), Error> {
    let mut rhs = vec![[0.; 6]; m.nodes.len()];
    let mut loads: Vec<Vec<Span>> = (0..elements.len()).map(|_| Vec::new()).collect();
    collect_loads(m, elements, terms, &mut rhs, &mut loads)?;
    shell::loads(m, terms, &mut rhs)?;
    let mut balance: Vec<_> = rhs.iter().map(|v| v.map(|x| -x)).collect();
    let mut data = Vec::new();
    for (e, q) in elements.iter().zip(&loads) {
        let mut p = equivalent(e, q);
        let offsets = e.condense(&mut p);
        scatter(&mut rhs, e, p);
        data.push((p, offsets));
    }
    let imposed = building::prescribed(m, terms, elements, &mut rhs)?;
    let mut displacements = factor.solve(&rhs);
    for (x, v) in displacements
        .iter_mut()
        .flatten()
        .zip(imposed.iter().flatten())
    {
        if *v != 0. {
            *x += v;
        }
    }

    let (members, axial) = recover(m, elements, &loads, &data, &displacements, &mut balance);
    let shells = shell::recover(m, &displacements, &mut balance, 1.)?;
    let (reactions, residual) = equilibrium(m, &displacements, balance)?;
    Ok((
        Solution {
            name: name.into(),
            surfaces: surface::report(m, &displacements, &reactions, terms)?,
            displacements,
            reactions,
            members,
            residual,
            shells,
        },
        axial,
    ))
}
fn recover(
    m: &Model,
    elements: &[Element],
    loads: &[Vec<Span>],
    data: &[(Vector, Vector)],
    displacements: &[Six],
    balance: &mut [Six],
) -> (Vec<Response>, Vec<f64>) {
    let stations = if m.stations.is_empty() {
        &[0., 0.5, 1.][..]
    } else {
        &m.stations
    };
    let recovered = ordered(elements.len(), |i| {
        let (e, q, (p, r)) = (&elements[i], &loads[i], data[i]);
        let (d, f) = e.recover(displacements, p, r);
        let axial = if m.members[i].inactive || m.members[i].axial_spring.is_some() {
            0.
        } else {
            e.rigidity[0] * (d[6] - d[0]) / e.l
        };
        let elastic = e.elastic(d, f);
        let ends = from_fn(|i| from_fn(|j| f[i * 6 + j]));
        let stations = stations
            .iter()
            .map(|&t| station(e, t * e.l, d, f, elastic, q))
            .collect();
        (Response { ends, stations }, axial)
    });
    let (members, axial): (Vec<_>, Vec<_>) = recovered.into_iter().unzip();
    for (e, r) in elements.iter().zip(&members) {
        scatter(balance, e, from_fn(|i| r.ends[i / 6][i % 6]));
    }
    (members, axial)
}
fn equilibrium(m: &Model, u: &[Six], mut balance: Vec<Six>) -> Result<(Vec<Six>, Six), Error> {
    let mut residual = [0.; 6];
    if !m.diaphragms.is_empty() {
        let map = building::links(m)?;
        for (i, row) in map.iter().enumerate() {
            if row[0].0 != i {
                let v = balance[i / 6][i % 6] + u[i / 6][i % 6] * m.nodes[i / 6].springs[i % 6];
                for &(j, c) in row {
                    balance[j / 6][j % 6] += c * v;
                }
                balance[i / 6][i % 6] -= v;
            }
        }
    }
    for ((node, row), disp) in m.nodes.iter().zip(&mut balance).zip(u) {
        let mut error = [0.; 6];
        for i in 0..6 {
            require(
                row[i].is_finite() && disp[i].is_finite(),
                "nonfinite solution",
            )?;
            if !node.fixed[i] {
                let spring = -disp[i] * node.springs[i];
                error[i] = spring - row[i];
                row[i] = spring;
            }
        }
        let moment = cross(node.xyz, from_fn(|i| error[i]));
        for i in 0..3 {
            residual[i] += error[i];
            residual[i + 3] += error[i + 3] + moment[i];
        }
    }
    Ok((balance, residual))
}

fn converged(m: &Model, result: &Solution, next: &Solution) -> bool {
    let mut change = 0_f64;
    let mut scale = 0_f64;
    for (a, b) in result
        .displacements
        .iter()
        .flatten()
        .zip(next.displacements.iter().flatten())
    {
        change = change.max((a - b).abs());
        scale = scale.max(b.abs());
    }
    change <= scale * m.pdelta.tolerance
}
