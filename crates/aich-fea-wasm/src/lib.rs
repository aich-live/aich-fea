// Serial WebAssembly entry point.
// Return the original JSON bytes for reproducible digests.
#[path = "../../binding.rs"]
mod binding;
use wasm_bindgen::prelude::*;

#[wasm_bindgen]
pub fn run(input: &str, analysis: &str) -> Result<String, JsError> {
    binding::run(input, analysis).map_err(|message| JsError::new(&message))
}
