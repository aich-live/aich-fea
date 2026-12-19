// Iterate the geometric stiffness inside each contact state.
// Keep the initial factor shared across combinations.
use super::*;
pub(super) fn assemble(m: &Model, axial: &[f64]) -> Result<(Vec<Element>, Factor), Error> {
    stressed(m, axial, &[])
}
fn stressed(m: &Model, axial: &[f64], tangent: &[shell::Tangent]) -> Result<System, Error> {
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
    for t in tangent {
        t.assemble(&mut factor);
    }
    factor.factor()?;
    Ok((elements, factor))
}

type System = (Vec<Element>, Factor);

fn state(
    m: &Model,
    system: &System,
    name: &str,
    terms: &[(usize, f64)],
    second: bool,
) -> Result<Solution, Error> {
    let (mut result, mut axial) = analyze(m, &system.0, &system.1, name, terms, &[], None)?;

    if !second {
        return Ok(result);
    }
    let incremental = m.pdelta.chord_only
        && !m
            .members
            .iter()
            .any(|e| [1, 2, 7, 8].into_iter().any(|i| e.releases[i]));
    let mut previous = vec![0.; if incremental { axial.len() } else { 0 }];
    for iteration in 1..=m.pdelta.max_iterations {
        // Keep both the tangent and the previous chord forces elastic on opted-out members.
        for (force, member) in axial.iter_mut().zip(&m.members) {
            if !member.geometric {
                *force = 0.;
            }
        }
        let tangent = if m.pdelta.chord_only {
            Vec::new()
        } else {
            shell::tangent(m, &result.displacements)?
        };
        let (es, f) = stressed(m, &axial, &tangent).map_err(|_| Error::Buckling {
            name: name.into(),
            iteration,
        })?;
        let update =
            incremental.then(|| chord_increment(&es, &f, &previous, &result.displacements));
        let (next, forces) = analyze(m, &es, &f, name, terms, &tangent, update)?;
        if converged(m, &result, &next) {
            return Ok(next);
        }
        result = next;
        previous = axial;
        axial = forces;
    }
    Err(Error::NonConvergence {
        name: name.into(),
        iterations: m.pdelta.max_iterations,
    })
}

pub(super) fn run(
    m: &Model,
    initial: &System,
    name: &str,
    terms: &[(usize, f64)],
    second: bool,
) -> Result<Solution, Error> {
    let mut result = state(m, initial, name, terms, second)?;
    if !m
        .members
        .iter()
        .any(|v| v.tension_only || v.compression_only)
        && !m.nodes.iter().any(|v| v.support_sign != [0; 6])
    {
        return Ok(result);
    }
    let opts = &m.activation;
    require(
        opts.tolerance.is_finite() && opts.tolerance >= 0. && opts.max_iterations > 0,
        "invalid activation",
    )?;
    let mut current = m.clone();
    for step in 1..=opts.max_iterations {
        if !update(m, &mut current, &initial.0, &result)? {
            return Ok(result);
        }
        if step == opts.max_iterations {
            break;
        }
        let system = assemble(&current, &vec![0.; m.members.len()])?;
        result = state(&current, &system, name, terms, second)?;
    }
    Err(Error::ActivationLimit {
        name: name.into(),
        iterations: opts.max_iterations,
    })
}

fn update(m: &Model, current: &mut Model, es: &[Element], r: &Solution) -> Result<bool, Error> {
    let tol = m.activation.tolerance;
    let mut changed = false;
    for (i, v) in current.members.iter_mut().enumerate() {
        if !v.tension_only && !v.compression_only {
            continue;
        }
        let e = &es[i];
        let d = e.coordinates(&r.displacements);
        let force = e.rigidity[0] * (d[6] - d[0]) / e.l;
        let signed = if v.tension_only { force } else { -force };
        if signed.abs() > tol && v.inactive != (signed < 0.) {
            v.inactive = !v.inactive;
            changed = true;
        }
    }
    for (i, n) in current.nodes.iter_mut().enumerate() {
        let original = &m.nodes[i];
        for (j, sign) in n.support_sign.into_iter().enumerate() {
            if sign == 0 {
                continue;
            }
            require(
                matches!(sign, -1 | 1) && (original.fixed[j] ^ (original.springs[j] > 0.)),
                "invalid support sign",
            )?;
            let active = n.fixed[j] || n.springs[j] > 0.;
            let trial = if active {
                -r.reactions[i][j]
            } else {
                r.displacements[i][j]
            };
            if trial.abs() > tol && active != (trial * f64::from(sign) > 0.) {
                n.fixed[j] = !active && original.fixed[j];
                n.springs[j] = if active { 0. } else { original.springs[j] };
                changed = true;
            }
        }
    }
    Ok(changed)
}

// Solve (K + G_new) du = (G_old - G_new) u. This avoids subtracting two
// full solutions on slender frames. Released transverse DOFs instead need
// the full solve because their load condensation changes with axial force.
fn chord_increment(es: &[Element], f: &Factor, previous: &[f64], u: &[Six]) -> Vec<Six> {
    let mut rhs = vec![[0.; 6]; u.len()];
    for (e, old) in es.iter().zip(previous) {
        let d = e.coordinates(u);
        let mut force = [0.; 12];
        for i in [1, 2] {
            force[i] = (old - e.axial) * (d[i] - d[i + 6]) / e.l;
            force[i + 6] = -force[i];
        }
        scatter(&mut rhs, e, force);
    }
    let mut next = f.solve(&rhs);
    for (v, x) in next.iter_mut().flatten().zip(u.iter().flatten()) {
        *v += x;
    }
    next
}
