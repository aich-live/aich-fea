// Both adapters preserve the core's round-trip serialization.
// Keep analysis selection separate from the strict model schema.
use aich_fea::{Error, Model};

pub fn run(input: &str, analysis: &str) -> Result<String, String> {
    if analysis == "steel" {
        let shape = aich_fea::steel(input).map_err(|e| format!("{e:?}"))?;
        return serde_json::to_string(&shape).map_err(|e| e.to_string());
    }
    let model: Model = serde_json::from_str(input).map_err(|e| e.to_string())?;
    let error = |e: Error| serde_json::to_string(&e).unwrap();
    match analysis {
        "mesh" => serde_json::to_string(&aich_fea::surface::expand(model).map_err(error)?),
        "linear" => serde_json::to_string(&aich_fea::solve(&model).map_err(error)?),
        "pdelta" => serde_json::to_string(&aich_fea::pdelta(&model).map_err(error)?),
        "buckling" => serde_json::to_string(
            &aich_fea::buckling(&model, model.modes.unwrap_or(1)).map_err(error)?,
        ),
        "spectrum" => serde_json::to_string(
            &aich_fea::spectrum(&model, model.modes.unwrap_or(1)).map_err(error)?,
        ),
        "modal" => serde_json::to_string(
            &aich_fea::modal(&model, model.modes.unwrap_or(1)).map_err(error)?,
        ),
        _ => return Err("unknown analysis".into()),
    }
    .map_err(|e| e.to_string())
}
