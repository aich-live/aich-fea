// JSON stream adapter.
// Analysis errors preserve their structured fields.
use std::{io, process::ExitCode};
fn main() -> ExitCode {
    let model = serde_json::from_reader(io::stdin().lock());
    let result = model
        .map_err(|e| aich_fea::Error::Invalid(e.to_string()))
        .and_then(|m| aich_fea::solve(&m));
    match result {
        Ok(data) => match serde_json::to_writer(io::stdout().lock(), &data) {
            Ok(()) => ExitCode::SUCCESS,
            Err(e) => {
                eprintln!("{e}");
                ExitCode::FAILURE
            }
        },
        Err(e) => {
            eprintln!("{}", serde_json::to_string(&e).unwrap());
            ExitCode::FAILURE
        }
    }
}
