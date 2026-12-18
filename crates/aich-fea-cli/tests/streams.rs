// Exercise the public wire format through the installed binary interface.
// Keep the documented model executable as the input fixture.
use serde_json::Value;
use std::io::Write;
use std::process::{Command, Output, Stdio};

fn example() -> Value {
    let doc = include_str!("../../../docs/model-format.md");
    serde_json::from_str(
        doc.split("```json")
            .nth(1)
            .unwrap()
            .split("```")
            .next()
            .unwrap(),
    )
    .unwrap()
}
fn invoke(model: Value) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_aich-fea-cli"))
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(model.to_string().as_bytes())
        .unwrap();
    child.wait_with_output().unwrap()
}
#[test]
fn documented_model() {
    let out = invoke(example());
    assert!(out.status.success());
    let data: Vec<Value> = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(data.len(), 3);
    for (case, loads) in data
        .iter()
        .zip([[0., -10., 0.], [0., -6., 2.], [0., -21., 3.]])
    {
        let reactions = case["reactions"].as_array().unwrap();
        for (i, load) in loads.iter().enumerate() {
            let sum: f64 = reactions.iter().map(|v| v[i].as_f64().unwrap()).sum();
            assert!((sum + load).abs() < 1e-9);
        }
    }
}
#[test]
fn bad_index() {
    let mut model = example();
    model["members"][0]["nodes"][0] = Value::from(9);
    let output = invoke(model);
    assert!(!output.status.success());
    let error: Value = serde_json::from_slice(&output.stderr).unwrap();
    assert!(error["Invalid"].is_string());
}
