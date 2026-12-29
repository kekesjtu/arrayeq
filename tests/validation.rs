use arrayeq::calculate;
use serde_json::{Value, json};

fn reject(input: Value, field: &str) {
    let err = calculate(&serde_json::to_vec(&input).unwrap()).unwrap_err();
    let msg = format!("{err:#}");
    assert!(msg.contains(field), "{input} expected '{field}' in '{msg}'");
}

#[test]
fn array_parameters_are_mutually_exclusive() {
    let base = json!({"type":"tsv","diameter_um":16,"liner_thickness_um":1});
    for (extra, field) in [
        (json!({}), "pitch_um"),
        (json!({"pitch_um":40,"count":10,"area_mm2":1}), "area_mm2"),
        (json!({"count":1}), "area_mm2"),
        (json!({"area_mm2":1}), "count"),
        (json!({"count":1,"area_mm2":0}), "area_mm2"),
        (json!({"count":1,"area_mm2":0.00001}), "等效节距"),
        (json!({"count":1.2,"area_mm2":1}), "count"),
        (json!({"count":-5,"area_mm2":1}), "count"),
        (
            json!({"count":100,"area_mm2":1,"occupancy":0.5}),
            "occupancy",
        ),
        (json!({"pitch_um":40,"occupancy":1.01}), "occupancy"),
        (json!({"pitch_um":18}), "pitch_um"),
        (
            json!({"pitch_um":40,"liner_thickness_um":-1}),
            "liner_thickness_um",
        ),
    ] {
        let mut cfg = base.clone();
        cfg.as_object_mut()
            .unwrap()
            .extend(extra.as_object().unwrap().clone());
        reject(cfg, field);
    }
}

#[test]
fn reject_unphysical_joints_and_incompatible_methods() {
    let base = json!({"type":"c4","diameter_um":50,"height_um":40,"pitch_um":80});
    for (attrs, field) in [
        (json!({"height_um":0}), "height_um"),
        (json!({"height_um":50}), "height_um"),
        (json!({"height_um":55}), "height_um"),
        (json!({"diameter_um":-1}), "diameter_um"),
        (json!({"pitch_um":50}), "pitch_um"),
        (json!({"pitch_um":49,"occupancy":0.25}), "pitch_um"),
        (json!({"liner_thickness_um":0}), "liner_thickness_um"),
        (json!({"method":"multipole"}), "multipole"),
        (json!({"method":"rayleigh","occupancy":0.85}), "rayleigh"),
        (json!({"method":"closed","fem":{"mesh":6}}), "method=fem"),
        (json!({"method":"green","fem":{"mesh":6}}), "method=fem"),
        (json!({"method":"green","occupancy":0.85}), "green"),
        (json!({"method":"green","occupancy":0.0}), "green"),
        (json!({"type":"tsv","method":"green"}), "green"),
        (json!({"base":"cu","method":"green"}), "metal"),
        (json!({"method":"compact","fem":{"mesh":6}}), "method=fem"),
        (json!({"method":"compact","occupancy":0.85}), "compact"),
        (json!({"type":"tsv","method":"compact"}), "compact"),
        (json!({"method":"closed","occupancy":0.85}), "closed"),
        (json!({"type":"tsv","method":"closed"}), "closed"),
        (json!({"type":"tsv","method":"li2022"}), "li2022"),
        (json!({"type":"tsv","method":"rayleigh"}), "rayleigh"),
        (json!({"base":"cu"}), "metal"),
        (json!({"metal":"not_available"}), "metal"),
    ] {
        let mut cfg = base.clone();
        cfg.as_object_mut()
            .unwrap()
            .extend(attrs.as_object().unwrap().clone());
        reject(cfg, field);
    }
    reject(
        json!({"type":"bga","diameter_um":20,"pitch_um":35}),
        "height_um",
    );
    reject(
        json!({"type":"tsv","diameter_um":4,"count":12,"area_mm2":1,"method":"multipole"}),
        "multipole",
    );
    for method in ["closed", "green", "compact"] {
        reject(
            json!({"type":"bga","diameter_um":500,"height_um":400,"count":100,"area_mm2":64,"method":method}),
            method,
        );
    }
}

#[test]
fn require_named_scalar_materials_with_positive_properties() {
    for (mat, field) in [
        (
            json!({"k_w_mk":0,"density_kg_m3":1,"specific_heat_j_kgk":1}),
            "k_w_mk",
        ),
        (
            json!({"k_w_mk":1,"density_kg_m3":-1,"specific_heat_j_kgk":1}),
            "density_kg_m3",
        ),
        (
            json!({"k_w_mk":1,"density_kg_m3":1,"specific_heat_j_kgk":0}),
            "specific_heat_j_kgk",
        ),
        (json!({"k_w_mk":1,"density_kg_m3":1}), "specific_heat_j_kgk"),
        (json!([1, 2, 3]), "JSON"),
    ] {
        reject(
            json!({"type":"tsv","diameter_um":16,"pitch_um":40,"materials":{"si":mat}}),
            field,
        );
    }
    reject(
        json!({"type":"tsv","diameter_um":16,"pitch_um":40,"liner":"oxide"}),
        "liner",
    );
}

#[test]
fn reject_mistyped_or_inconsistent_cell_options() {
    let mut input = json!({
        "type":"tsv","diameter_um":16,"pitch_um":40,
        "liner_thickness_um":1, "method":"fem"
    });
    for (opts, field) in [
        (json!(null), "fem"),
        (json!([]), "fem"),
        (json!({"unknown":2}), "unknown"),
        (json!({"mesh":1}), "fem.mesh"),
        (json!({"mesh":11}), "fem.mesh"),
        (json!({"mesh":4.2}), "mesh"),
        (json!({"mesh":3,"relative_tolerance":0.1}), "fem.mesh"),
        (json!({"relative_tolerance":0.0}), "relative_tolerance"),
        (json!({"relative_tolerance":1.0}), "relative_tolerance"),
    ] {
        input["fem"] = opts;
        reject(input.clone(), field);
    }
    input["method"] = json!("auto");
    input["fem"] = json!({"mesh": 4});
    reject(input, "method=fem");
}

#[test]
fn malformed_or_ambiguous_json_is_rejected() {
    for bad in [
        "",
        "[]",
        r#"{"type":{"tsv":null},"diameter_um":8,"pitch_um":30}"#,
        r#"{"type":"tsv","diameter_um":8,"pitch_um":30,"method":{"auto":null}}"#,
        r#"{"type":"tsv","type":"c4","diameter_um":8,"pitch_um":30}"#,
        r#"{"type":"tsv","diameter_um":8,"pitch_um":30,"unexpected":0}"#,
        r#"{"type":"tsv","diameter_um":8,"pitch_um":30} {}"#,
        r#"{"type":"tsv","diameter_um":1e400,"pitch_um":30}"#,
        r#"{"type":"tsv","diameter_um":8,"pitch_um":30,"materials":{"si":{"k_w_mk":1,"density_kg_m3":1,"specific_heat_j_kgk":1},"si":{"k_w_mk":2,"density_kg_m3":1,"specific_heat_j_kgk":1}}}"#,
    ] {
        assert!(calculate(bad.as_bytes()).is_err(), "{bad}");
    }
}
