// Release the interpreter during assembly and solution.
// Convert structured failures into value errors.
#[path = "../../binding.rs"]
mod binding;
use pyo3::{exceptions::PyValueError, prelude::*};

#[pyfunction]
fn run(py: Python<'_>, input: &str, analysis: &str) -> PyResult<String> {
    py.detach(|| binding::run(input, analysis))
        .map_err(PyValueError::new_err)
}

#[pymodule]
fn _native(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(run, module)?)
}
