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
fn li_microbump_defaults_to_green() {
    let mut input = li1();
    let out = solve(input.clone());
    near(out.kx, 0.26236348481326827);
    near(out.ky, out.kx);
    near(out.kz, 5.607063712060975);
    near(out.density, 2044.361278441237);
    near(out.specific_heat, 747.858230134498);
    input["method"] = json!("green");
    same(out, solve(input));
}

#[test]
fn joint_models_recover_uniform_material_and_first_order_volume_average() {
    let mut input = json!({
        "type":"c4","diameter_um":80,"pitch_um":100,"height_um":72,
        "metal":"solder","base":"matrix","materials":{
            "solder":{"k_w_mk":1.0,"density_kg_m3":7500,"specific_heat_j_kgk":230},
            "matrix":{"k_w_mk":1.0,"density_kg_m3":1200,"specific_heat_j_kgk":1100}
        }
    });
    let delta = 1e-5;
    let fraction = FRAC_PI_4 * 0.8_f64.powi(2) * (1.0 - 0.9_f64.powi(2) / 3.0);
    for method in ["auto", "closed", "green", "compact"] {
        input["method"] = json!(method);
        input["materials"]["solder"]["k_w_mk"] = json!(1.0);
        let uniform = solve(input.clone());
        assert_eq!((uniform.kx, uniform.ky, uniform.kz), (1.0, 1.0, 1.0));
        input["materials"]["solder"]["k_w_mk"] = json!(1.0 + delta);
        let weak = solve(input.clone());
        for k in [weak.kx, weak.kz] {
            let difference = 1.0 + delta * fraction - k;
            assert!(
                difference > 0.0 && difference < delta * delta,
                "{method} {k}"
            );
        }
        assert_eq!(weak.kx, weak.ky);
        assert_eq!(weak.density, uniform.density);
        assert_eq!(weak.specific_heat, uniform.specific_heat);
    }
}

#[test]
fn thin_joint_approaches_the_transverse_and_axial_limits_of_a_cylinder() {
    let mut input = json!({
        "type":"c4","method":"closed","diameter_um":60,"pitch_um":200,"height_um":0.00006,
        "metal":"solder","base":"matrix","materials":{
            "solder":{"k_w_mk":36,"density_kg_m3":10750,"specific_heat_j_kgk":142},
            "matrix":{"k_w_mk":0.8,"density_kg_m3":1210,"specific_heat_j_kgk":1172}
        }
    });
    let disk = solve(input.clone());
    input["method"] = json!("green");
    let green = solve(input.clone());
    // 用独立的四项圆柱多极展开核对薄层极限。此处选择稀疏阵列，使高阶余项很小。
    input["type"] = json!("tsv");
    input["method"] = json!("multipole");
    input["liner_thickness_um"] = json!(0);
    let cylinder = solve(input);
    near(disk.kx, cylinder.kx);
    near(disk.kz, cylinder.kz);
    // G4 保留并联极限，X16 的二维圆柱极限仍有有限参数投影误差。
    near(green.kz, cylinder.kz);
    assert!((green.kx / cylinder.kx - 1.0).abs() < 1e-6);
}

#[test]
fn reduced_models_preserve_scale_and_heat_storage() {
    let mut cfg = parse(&serde_json::to_vec(&li1()).unwrap()).unwrap();
    let original = equivalent(&cfg).unwrap();
    for method in [Method::Closed, Method::Green, Method::Compact] {
        cfg.method = method;
        let p = equivalent(&cfg).unwrap();
        assert_eq!(p.density, original.density);
        assert_eq!(p.specific_heat, original.specific_heat);
        let mut scaled = cfg.clone();
        scaled.diameter_um *= 8.0;
        scaled.height_um = scaled.height_um.map(|x| 8.0 * x);
        scaled.pitch_um = scaled.pitch_um.map(|x| 8.0 * x);
        same(p, equivalent(&scaled).unwrap());
    }
}

#[test]
fn fan_bga_defaults_to_green_with_named_or_custom_materials() {
    let mut input =
        json!({"type":"bga","diameter_um":800,"pitch_um":1500,"height_um":580,"metal":"sn63"});
    let fan = solve(input.clone());
    near(fan.kx, 0.038709510094708154);
    near(fan.kz, 8.291705453898599);
    input["method"] = json!("green");
    same(fan, solve(input.clone()));
    input["metal"] = json!("焊料");
    input["materials"] =
        json!({"焊料":{"k_w_mk":50.9,"density_kg_m3":8400,"specific_heat_j_kgk":150}});
    same(fan, solve(input));
}

#[test]
fn bga_heat_storage_uses_the_truncated_sphere_volume() {
    let out = solve(json!({"type":"bga","diameter_um":500,"height_um":400,"pitch_um":800}));
    // 从半径 250 µm 的球体中扣除两端各高 50 µm 的球冠。
    let sphere = 4. * PI * 250_f64.powi(3) / 3.;
    let cap = PI * 50_f64.powi(2) * (250. - 50. / 3.);
    let fv = (sphere - 2. * cap) / (800. * 800. * 400.);
    near(out.density, fv * 7490. + (1. - fv) * 1.1614);
    near(
        out.density * out.specific_heat,
        fv * 7490. * 232. + (1. - fv) * 1.1614 * 1007.,
    );
}

#[test]
fn unknown_layout_and_incomplete_population_switch_to_mg() {
    // 100 个 / 64 mm² 对应 800 µm 的有效节距。
    for kind in ["c4", "bga"] {
        let mut pitch = json!({"type":kind,"diameter_um":500,"pitch_um":800,"height_um":400});
        pitch["method"] = json!("green");
        let green = solve(pitch.clone());
        pitch["method"] = json!("auto");
        pitch["occupancy"] = json!(1.0);
        same(solve(pitch.clone()), green);

        pitch["method"] = json!("mg");
        let mg = solve(pitch);
        let count =
            json!({"type":kind,"diameter_um":500,"count":100,"area_mm2":64,"height_um":400});
        let partial = json!({"type":kind,"diameter_um":500,"pitch_um":600,"occupancy":0.5625,"height_um":400});
        for mut cfg in [count, partial] {
            same(solve(cfg.clone()), mg);
            cfg["method"] = json!("auto");
            same(solve(cfg), mg);
        }
    }
    let mut m = tsv();
    m["method"] = json!("mg");
    let mg = solve(m);
    same(
        mg,
        solve(
            json!({"type":"tsv","diameter_um":16,"liner_thickness_um":1,"count":625,"area_mm2":1}),
        ),
    );
    same(
        mg,
        solve(json!({"type":"tsv","diameter_um":16,"liner_thickness_um":1,
        "pitch_um":20,"occupancy":0.25,"method":"auto"})),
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
        (Method::Closed, 0.26246569943555154, 5.608757625229007),
        (Method::Compact, 0.26241476229551036, 5.608917825301581),
        (Method::Rayleigh, 0.25813892406327676, 5.634340174706682),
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
        let volume_bound = 0.0261 + (58.7 - 0.0261) * FRAC_PI_4 * 0.25 * (1. - h * h / 30000.);
        for method in ["auto", "compact", "closed", "green"] {
            let result = solve(json!({"type":"bga","diameter_um":100,"height_um":h,
                                      "pitch_um":200,"method":method}));
            for k in [result.kx, result.kz] {
                assert!(
                    k >= 0.0261 && k <= volume_bound * (1. + 1e-12),
                    "{method} {h} {k}"
                );
            }
        }
    }
}
