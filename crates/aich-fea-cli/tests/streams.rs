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
    invoke_args(model, &[])
}
fn invoke_args(model: Value, args: &[&str]) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_aich-fea-cli"))
        .args(args)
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

#[test]
fn analysis_selection() {
    let mut m = example();
    m["modes"] = Value::from(3);
    for (kind, field) in [
        ("linear", "members"),
        ("pdelta", "members"),
        ("modal", "shape"),
    ] {
        let out = invoke_args(m.clone(), &["--analysis", kind]);
        assert!(out.status.success());
        let data: Vec<Value> = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(data.len(), 3);
        assert!(data[0][field].is_array());
    }
    assert!(!invoke_args(m, &["--analysis", "invalid"]).status.success());
}

#[test]
fn catalog_round_trip() {
    let args = ["--analysis", "steel"];
    let out = invoke_args(Value::from("IPE 200"), &args);
    assert!(out.status.success());
    let shape: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(shape["depth"], 200.);
    let mut m = example();
    m["sections"][0] = Value::from("IPE200");
    let named = invoke(m.clone());
    assert!(named.status.success());
    m["sections"][0] = shape["section"].clone();
    assert_eq!(named.stdout, invoke(m).stdout);
    assert!(!invoke_args(Value::from("missing"), &args).status.success());
}

#[test]
fn documented_shell() {
    let doc = include_str!("../../../docs/model-format.md");
    let input = doc
        .split("## Flat shells")
        .nth(1)
        .unwrap()
        .split("```json")
        .nth(1)
        .unwrap()
        .split("```")
        .next()
        .unwrap();
    let out = invoke(serde_json::from_str(input).unwrap());
    assert!(out.status.success());
    let data: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(data[0]["shells"][0].as_array().unwrap().len(), 5);
    let rz: f64 = data[0]["reactions"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| r[2].as_f64().unwrap())
        .sum();
    assert!((rz - 2.).abs() < 1e-9);
}

#[test]
fn expand_wall_before_loading() {
    let m = serde_json::json!({
        "nodes":[{"xyz":[1,2,0]}], "members":[], "sections":[],
        "materials":[{"e":3000,"g":1500,"nu":0,"density":0}],
        "meshes":[{"material":0,"thickness":0.1,"size":1,
            "shape":{"kind":"wall","width":2,"height":2,"fixed_base":true}}]
    });
    let out = invoke_args(m, &["--analysis", "mesh"]);
    assert!(out.status.success());
    let mut panel: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(panel["nodes"].as_array().unwrap().len(), 9);
    panel["cases"] = serde_json::json!([{"name":"P","nodal":[[0,[1,0,0,0,0,0]]]}]);
    let result = invoke(panel);
    assert!(result.status.success());
    let data: Value = serde_json::from_slice(&result.stdout).unwrap();
    let moment = data[0]["surfaces"][0]["storey"]["moment"].as_f64().unwrap();
    assert!((moment - 2.).abs() < 1e-9);
}
