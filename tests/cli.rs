use std::fs;
use std::io::Write;
use std::process::{Command, Output, Stdio};

use serde_json::Value;
use tempfile::tempdir;

const GOOD: &str = r#"{"type":"tsv","diameter_um":16,"liner_thickness_um":1,"pitch_um":40}"#;

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_arrayeq"))
}

fn pipe(args: &[&str], input: &[u8]) -> Output {
    let mut child = cli()
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(input).unwrap();
    child.wait_with_output().unwrap()
}

fn success(out: &Output) {
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(
        out.stderr.is_empty(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}

fn failure(out: &Output, fragment: &str) {
    assert!(!out.status.success());
    assert!(out.stdout.is_empty());
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains(fragment), "expected '{fragment}' in '{err}'");
}

fn properties(bytes: &[u8]) -> Value {
    let v: Value = serde_json::from_slice(bytes).unwrap();
    assert_eq!(v.as_object().unwrap().len(), 5);
    for key in ["kx", "ky", "kz", "density", "specific_heat"] {
        let x = v[key].as_f64().unwrap();
        assert!(x.is_finite() && x > 0.);
    }
    v
}

#[test]
fn pipe_accepts_bom_and_emits_only_five_named_numbers() {
    let input = format!("\u{feff}{GOOD}\r\n");
    for args in [vec![], vec!["-"], vec!["-", "-o", "-"]] {
        let out = pipe(&args, input.as_bytes());
        success(&out);
        let v = properties(&out.stdout);
        assert!((v["kx"].as_f64().unwrap() - 114.366345).abs() < 1e-5);
    }
}

#[test]
fn full_square_solder_defaults_to_green_and_accepts_alternatives() {
    for kind in ["c4", "bump", "bga"] {
        let mut input = serde_json::json!({
            "type":kind, "pitch_um":200, "diameter_um":90, "height_um":70
        });
        let run = |config: &Value| pipe(&["-"], &serde_json::to_vec(config).unwrap());
        let default = run(&input);
        success(&default);
        let baseline = properties(&default.stdout);
        for method in ["auto", "green"] {
            input["method"] = serde_json::json!(method);
            let output = run(&input);
            success(&output);
            assert_eq!(properties(&output.stdout), baseline, "{kind} {method}");
        }
        for method in ["closed", "compact"] {
            input["method"] = serde_json::json!(method);
            let output = run(&input);
            success(&output);
            let alternate = properties(&output.stdout);
            assert_ne!(alternate["kx"], baseline["kx"], "{kind} {method}");
            assert_ne!(alternate["kz"], baseline["kz"], "{kind} {method}");
            assert_eq!(alternate["density"], baseline["density"]);
            assert_eq!(alternate["specific_heat"], baseline["specific_heat"]);
        }
        input["method"] = serde_json::json!("ritz");
        failure(&run(&input), "method");
    }
}

#[test]
fn green_solves_the_two_directions_in_one_call() {
    let out = pipe(
        &["-"],
        br#"{"type":"c4","diameter_um":90,"height_um":70,"pitch_um":200,
        "metal":"sn63","base":"li_uf","method":"green"}"#,
    );
    success(&out);
    let v = properties(&out.stdout);
    assert_eq!(v["kx"], v["ky"]);
    // 相同物理输入下，分别由独立的 X16 和 G4 程序求得。
    assert!((v["kx"].as_f64().unwrap() - 0.262363484813).abs() < 1e-10);
    assert!((v["kz"].as_f64().unwrap() - 5.607063712061).abs() < 1e-9);
}

#[test]
fn omitted_liner_warns_without_polluting_json() {
    let out = pipe(&["-"], br#"{"type":"tsv","diameter_um":16,"pitch_um":40}"#);
    assert!(out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("liner_thickness_um"));
    let v = properties(&out.stdout);
    assert!((v["kx"].as_f64().unwrap() - 167.7465844).abs() < 1e-6);
}

#[test]
fn cell_solution_is_plain_json_and_nonconvergence_keeps_the_old_file() {
    let mut input: Value = serde_json::from_str(GOOD).unwrap();
    input["method"] = serde_json::json!("fem");
    input["fem"] = serde_json::json!({"mesh":4,"relative_tolerance":0.01});
    let out = pipe(&["-"], &serde_json::to_vec(&input).unwrap());
    success(&out);
    let v = properties(&out.stdout);
    assert!((v["kz"].as_f64().unwrap() - 175.202445).abs() < 0.01);

    let dir = tempdir().unwrap();
    let dest = dir.path().join("layer.json");
    fs::write(&dest, &out.stdout).unwrap();
    input["fem"]["relative_tolerance"] = serde_json::json!(1e-10);
    let failed = pipe(
        &["-", "-o", dest.to_str().unwrap()],
        &serde_json::to_vec(&input).unwrap(),
    );
    failure(&failed, "relative_tolerance");
    failure(&failed, "kx=");
    failure(&failed, "kz=");
    assert_eq!(properties(&fs::read(&dest).unwrap()), v);
}

#[test]
fn file_mode_creates_parents_and_replaces_an_existing_result() {
    let temp = tempdir().unwrap();
    let run = || {
        cli()
            .current_dir(temp.path())
            .args(["输入.json", "--output", "子目录/层.json"])
            .output()
            .unwrap()
    };
    let input = temp.path().join("输入.json");
    let result = temp.path().join("子目录").join("层.json");
    fs::write(&input, GOOD).unwrap();
    let first = run();
    success(&first);
    assert!(first.stdout.is_empty());
    let a = properties(&fs::read(&result).unwrap());
    fs::write(
        &input,
        r#"{"type":"bga","diameter_um":500,"pitch_um":800,"height_um":400}"#,
    )
    .unwrap();
    let next = run();
    success(&next);
    let b = properties(&fs::read(&result).unwrap());
    assert_ne!(a["kz"], b["kz"]);
    fs::write(&input, "{}").unwrap();
    let bad = run();
    failure(&bad, "JSON");
    assert_eq!(properties(&fs::read(&result).unwrap()), b);
}

#[test]
fn direct_or_aliased_input_cannot_be_overwritten() {
    let dir = tempdir().unwrap();
    let input = dir.path().join("in.json");
    fs::write(&input, GOOD).unwrap();
    fs::hard_link(&input, dir.path().join("hard.json")).unwrap();
    for dest in ["in.json", "./in.json", "hard.json"] {
        let out = cli()
            .current_dir(dir.path())
            .args(["in.json", "-o", dest])
            .output()
            .unwrap();
        failure(&out, "覆盖输入");
    }
    let out = cli().arg(&input).output().unwrap();
    success(&out);
    properties(&out.stdout);
}

#[test]
fn invalid_input_does_not_create_files_and_directories_are_rejected() {
    let dir = tempdir().unwrap();
    let bad = dir.path().join("invalid.json");
    fs::write(
        &bad,
        r#"{"type":"c4","diameter_um":100,"pitch_um":200,"height_um":100}"#,
    )
    .unwrap();
    let result = dir.path().join("new").join("out.json");
    let out = cli().arg(&bad).arg("-o").arg(&result).output().unwrap();
    failure(&out, "height_um");
    assert!(!result.exists());
    let out = pipe(&["-", "-o", dir.path().to_str().unwrap()], GOOD.as_bytes());
    failure(&out, "output");
}

#[test]
fn malformed_json_is_a_failure_with_a_diagnostic() {
    let bad = pipe(&["-"], b"{");
    failure(&bad, "JSON");
    let unknown = pipe(&["-"], br#"{"type":"bga","size_um":120}"#);
    failure(&unknown, "size_um");
    let invalid=pipe(&["-"],br#"{"type":"tsv","diameter_um":1,"pitch_um":3,"materials":{"cu":{"k_w_mk":"bad","density_kg_m3":8930,"specific_heat_j_kgk":385}}}"#);
    failure(&invalid, "k_w_mk");
}
