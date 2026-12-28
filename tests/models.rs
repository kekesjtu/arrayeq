use arrayeq::{Method, Properties, calculate, equivalent, parse};
use serde_json::{Value, json};
use std::f64::consts::{FRAC_PI_4, PI};

fn near(actual: f64, expected: f64) {
    let diff = (actual - expected).abs();
    assert!(
        diff <= expected.abs() * 2e-10,
        "actual={actual}, expected={expected}"
    );
}

fn solve(input: Value) -> Properties {
    calculate(&serde_json::to_vec(&input).unwrap()).unwrap()
}

fn same(a: Properties, b: Properties) {
    for (x, y) in [
        (a.kx, b.kx),
        (a.ky, b.ky),
        (a.kz, b.kz),
        (a.density, b.density),
        (a.specific_heat, b.specific_heat),
    ] {
        near(x, y);
    }
}

fn tsv() -> Value {
    json!({"type":"tsv","diameter_um":16,"pitch_um":40,"liner_thickness_um":1})
}

fn li1() -> Value {
    json!({"type":"c4","diameter_um":90,"height_um":70,"pitch_um":200,"metal":"sn63","base":"li_uf"})
}

#[test]
fn tsv_rao_materials_and_heat_storage() {
    let out = solve(tsv());
    near(out.kx, 114.3663448070701);
    near(out.ky, out.kx);
    near(out.kz, 175.20244531572);
    let cu = PI * 64. / 1600.;
    let oxide = PI * (81. - 64.) / 1600.;
    let si = 1. - cu - oxide;
    near(out.density, cu * 8930. + oxide * 2200. + si * 2330.);
    near(
        out.density * out.specific_heat,
        cu * 8930. * 385. + oxide * 2200. * 745. + si * 2330. * 700.,
    );
}

#[test]
fn dense_tsv_uses_the_higher_harmonics_by_default() {
    let mut input = tsv();
    input["pitch_um"] = json!(20);
    let regular = solve(input.clone());
    near(regular.kx, 41.98143294898);
    input["method"] = json!("multipole");
    same(solve(input.clone()), regular);
    input["method"] = json!("mg");
    let baseline = solve(input);
    near(baseline.kx, 44.922735);
    near(baseline.kz, regular.kz);
    near(baseline.density, regular.density);
    near(baseline.specific_heat, regular.specific_heat);
}

#[test]
fn tsv_scale_and_height_are_irrelevant_for_intrinsic_k() {
    same(
        solve(tsv()),
        solve(json!({
            "type":"tsv","diameter_um":8,"liner_thickness_um":0.5,"pitch_um":20,"height_um":500
        })),
    );
    let bare = solve(json!({"type":"tsv","diameter_um":16,"pitch_um":40}));
    near(bare.kx, 167.7465844164);
    near(bare.kz, 180.159289474);
    same(
        bare,
        solve(json!({"type":"tsv","diameter_um":16,"pitch_um":40,"liner_thickness_um":0})),
    );
}

#[test]
fn li_microbump_uses_rayleigh_and_axial_bounds() {
    let mut input = li1();
    let out = solve(input.clone());
    near(out.kx, 0.25813892406327676);
    near(out.ky, out.kx);
    near(out.kz, 5.634340174706682);
    near(out.density, 2044.361278441237);
    near(out.specific_heat, 747.858230134498);
    input["method"] = json!("rayleigh");
    same(out, solve(input));
}

#[test]
fn fan_bga_and_user_defined_materials() {
    let mut input =
        json!({"type":"bga","diameter_um":800,"pitch_um":1500,"height_um":580,"metal":"sn63"});
    let fan = solve(input.clone());
    near(fan.kx, 0.03799810535053072);
    near(fan.kz, 8.313243831537298);
    input["metal"] = json!("焊料");
    input["materials"] =
        json!({"焊料":{"k_w_mk":50.9,"density_kg_m3":8400,"specific_heat_j_kgk":150}});
    same(fan, solve(input));
}

#[test]
fn different_diameter_definitions_give_the_same_joint() {
    let mut input = json!({"type":"bga","diameter_um":500,"height_um":400,"pitch_um":800});
    let out = solve(input.clone());
    input["diameter_kind"] = json!("contact");
    input["diameter_um"] = json!(300);
    same(out, solve(input.clone()));
    let ball: f64 = (1.5_f64 * 400.0 * (500.0 * 500.0 - 400.0 * 400.0 / 3.0)).cbrt();
    input["diameter_kind"] = json!("preform");
    input["diameter_um"] = json!(ball);
    same(out, solve(input));
    let fv = PI * ball.powi(3) / (6. * 800. * 800. * 400.);
    near(out.density, fv * 7490. + (1. - fv) * 1.1614);
    near(
        out.density * out.specific_heat,
        fv * 7490. * 232. + (1. - fv) * 1.1614 * 1007.,
    );
}

#[test]
fn unknown_layout_and_incomplete_population_switch_to_mg() {
    // 100 个 / 64 mm² 对应 800 µm 的有效节距。
    let count =
        solve(json!({"type":"bga","diameter_um":500,"count":100,"area_mm2":64,"height_um":400}));
    let pitch =
        solve(json!({"type":"bga","diameter_um":500,"pitch_um":800,"height_um":400,"method":"mg"}));
    same(count, pitch);
    let partial = solve(
        json!({"type":"bga","diameter_um":500,"pitch_um":600,"occupancy":0.5625,"height_um":400}),
    );
    same(count, partial);
    let mut m = tsv();
    m["method"] = json!("mg");
    same(
        solve(m),
        solve(
            json!({"type":"tsv","diameter_um":16,"liner_thickness_um":1,"count":625,"area_mm2":1}),
        ),
    );
}

#[test]
fn c4_default_materials_and_zero_population() {
    let mut input = json!({"type":"c4","diameter_um":90,"height_um":70,"pitch_um":200});
    let fv = FRAC_PI_4 * (90. * 90. - 70. * 70. / 3.) / (200. * 200.);
    let original = solve(input.clone());
    near(original.density, 7490. * fv + 1210. * (1. - fv));
    input["occupancy"] = json!(0);
    let empty = solve(input);
    same(
        empty,
        Properties {
            kx: 0.8,
            ky: 0.8,
            kz: 0.8,
            density: 1210.,
            specific_heat: 1172.,
        },
    );
    let silicon = solve(
        json!({"type":"tsv","diameter_um":5,"count":0,"area_mm2":2,"liner_thickness_um":0.1}),
    );
    same(
        silicon,
        Properties {
            kx: 150.,
            ky: 150.,
            kz: 150.,
            density: 2330.,
            specific_heat: 700.,
        },
    );
}

#[test]
fn uniform_material_limit_and_named_overrides() {
    let homogeneous = Properties {
        kx: 3.2,
        ky: 3.2,
        kz: 3.2,
        density: 2000.,
        specific_heat: 900.,
    };
    for mut input in [tsv(), li1()] {
        input["materials"] =
            json!({"cu":{"k_w_mk":3.2,"density_kg_m3":2000,"specific_heat_j_kgk":900}});
        input["metal"] = json!("cu");
        input["base"] = json!("cu");
        if input["type"] == "tsv" {
            input["liner"] = json!("cu");
        }
        for mode in ["auto", "mg", "volume", "series_parallel", "parallel_series"] {
            input["method"] = json!(mode);
            same(solve(input.clone()), homogeneous);
        }
    }
}

#[test]
fn comparison_methods_follow_their_distinct_heat_paths() {
    let mut config = parse(&serde_json::to_vec(&li1()).unwrap()).unwrap();
    for (method, x, z) in [
        (Method::Mg, 0.258131011148763, 5.63434017470668),
        (
            Method::SeriesParallel,
            0.23924081570955957,
            5.63434017470668,
        ),
        (
            Method::ParallelSeries,
            0.33156573086679414,
            5.63434017470668,
        ),
        (Method::Li2022, 0.3323139525873372, 6.247784591978085),
        (Method::Volume, 6.637516046287185, 6.637516046287185),
    ] {
        config.method = method;
        let out = equivalent(&config).unwrap();
        near(out.kx, x);
        near(out.kz, z);
        near(out.density, 2044.361278441237);
    }
    let mut config = parse(&serde_json::to_vec(&tsv()).unwrap()).unwrap();
    config.method = Method::SeriesParallel;
    near(equivalent(&config).unwrap().kx, 91.8318020559);
    config.method = Method::ParallelSeries;
    near(equivalent(&config).unwrap().kx, 168.3647425102);
}

#[test]
fn thin_and_small_contact_limits_stay_physical() {
    for h in [1e-7, 1., 99., 99.99999] {
        let input = json!({"type":"bga","diameter_um":100,"height_um":h,"pitch_um":200});
        let result = solve(input);
        let volume_bound = 0.0261 + (58.7 - 0.0261) * FRAC_PI_4 * 0.25 * (1. - h * h / 30000.);
        assert!((0.0261..=58.7).contains(&result.kx));
        assert!(result.kz >= 0.0261 && result.kz <= volume_bound * (1. + 1e-12));
    }
}
