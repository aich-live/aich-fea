// Linear static analysis of spatial Euler-Bernoulli frames.
// One stiffness factorization serves all requested right-hand sides.
#![forbid(unsafe_code)]
mod element;
mod loads;
mod model;
mod sparse;
use element::*;
use loads::*;
pub use model::*;
use sparse::Factor;
use std::array::from_fn;

fn validate(m: &Model) -> Result<(), Error> {
    require(
        !m.nodes.is_empty() && !m.cases.is_empty(),
        "missing nodes or cases",
    )?;
    for node in &m.nodes {
        require(
            node.xyz.iter().all(|x| x.is_finite())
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

pub fn solve(m: &Model) -> Result<Vec<Solution>, Error> {
    validate(m)?;
    let elements = m
        .members
        .iter()
        .map(|e| Element::new(m, e))
        .collect::<Result<Vec<_>, _>>()?;
    let mut factor = Factor::new(m);
    for e in &elements {
        e.assemble(&mut factor);
    }
    factor.factor()?;
    let mut results = Vec::new();
    for (i, c) in m.cases.iter().enumerate() {
        results.push(analyze(m, &elements, &factor, &c.name, &[(i, 1.)])?);
    }
    for c in &m.combinations {
        results.push(analyze(m, &elements, &factor, &c.name, &c.factors)?);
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
        for q in &m.cases[i].loads {
            require(q.member < elements.len(), "invalid load member")?;
            loads[q.member].push(Span::new(&elements[q.member], q, k)?);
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
) -> Result<Solution, Error> {
    let mut rhs = vec![[0.; 6]; m.nodes.len()];
    let mut loads: Vec<Vec<Span>> = (0..elements.len()).map(|_| Vec::new()).collect();
    collect_loads(m, elements, terms, &mut rhs, &mut loads)?;
    let mut balance: Vec<_> = rhs.iter().map(|v| v.map(|x| -x)).collect();
    let mut data = Vec::new();
    for (e, q) in elements.iter().zip(&loads) {
        let mut p = equivalent(e.l, q);
        let offsets = e.condense(&mut p);
        scatter(&mut rhs, e, p);
        data.push((p, offsets));
    }
    let displacements = factor.solve(&rhs);
    let mut members = Vec::new();
    let stations = if m.stations.is_empty() {
        &[0., 0.5, 1.][..]
    } else {
        &m.stations
    };
    for ((e, q), (p, r)) in elements.iter().zip(loads).zip(data) {
        let (d, f) = e.recover(&displacements, p, r);
        scatter(&mut balance, e, f);
        let ends = from_fn(|i| from_fn(|j| f[i * 6 + j]));
        let stations = stations
            .iter()
            .map(|&t| station(e, t * e.l, d, f, &q))
            .collect();
        members.push(Response { ends, stations });
    }
    let (reactions, residual) = equilibrium(m, &displacements, balance)?;
    Ok(Solution {
        name: name.into(),
        displacements,
        reactions,
        members,
        residual,
    })
}
fn equilibrium(m: &Model, u: &[Six], mut balance: Vec<Six>) -> Result<(Vec<Six>, Six), Error> {
    let mut residual = [0.; 6];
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
