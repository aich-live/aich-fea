// JSON stream adapter.
// Analysis errors preserve their structured fields.
#![forbid(unsafe_code)]
use aich_fea::{Error, Model};
use std::{io, process::ExitCode};

fn run() -> Result<(), Error> {
    let invalid = |e: serde_json::Error| Error::Invalid(e.to_string());
    let args: Vec<_> = std::env::args().skip(1).collect();
    let analysis = match args.as_slice() {
        [] => "linear",
        [flag, value] if flag == "--analysis" => value,
        _ => {
            return Err(Error::Invalid(
                "expected --analysis mesh|linear|pdelta|modal|buckling|spectrum|steel".into(),
            ))
        }
    };
    let out = io::stdout().lock();
    if analysis == "steel" {
        let name: String = serde_json::from_reader(io::stdin().lock()).map_err(invalid)?;
        return serde_json::to_writer(out, &aich_fea::steel(&name)?).map_err(invalid);
    }
    let m: Model = serde_json::from_reader(io::stdin().lock()).map_err(invalid)?;
    match analysis {
        "mesh" => serde_json::to_writer(out, &aich_fea::surface::expand(m)?),
        "linear" => serde_json::to_writer(out, &aich_fea::solve(&m)?),
        "pdelta" => serde_json::to_writer(out, &aich_fea::pdelta(&m)?),
        "buckling" => serde_json::to_writer(out, &aich_fea::buckling(&m, m.modes.unwrap_or(1))?),
        "spectrum" => serde_json::to_writer(out, &aich_fea::spectrum(&m, m.modes.unwrap_or(1))?),
        "modal" => serde_json::to_writer(out, &aich_fea::modal(&m, m.modes.unwrap_or(1))?),
        _ => return Err(Error::Invalid("unknown analysis".into())),
    }
    .map_err(invalid)
}
fn main() -> ExitCode {
    if let Err(e) = run() {
        eprintln!("{}", serde_json::to_string(&e).unwrap());
        return ExitCode::FAILURE;
    }
    ExitCode::SUCCESS
}
