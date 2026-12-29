//! 内置单胞的物理约束。显式单胞与细网格对照见 fem.rs。

use arrayeq::{Config, FemOptions, Method, Properties, equivalent, parse};
use serde_json::{Value, json};

fn input(data: Value) -> Config {
    parse(&serde_json::to_vec(&data).unwrap()).unwrap()
}

fn close(actual: f64, expected: f64, tolerance: f64) {
    let diff = (actual / expected - 1.).abs();
    assert!(
        diff <= tolerance,
        "{actual} vs {expected}: {diff} > {tolerance}"
    );
}

fn cell(mut data: Config, mesh: usize) -> Properties {
    data.method = Method::Fem;
    data.fem = Some(FemOptions {
        mesh,
        ..Default::default()
    });
    let out = equivalent(&data).unwrap();
    assert_eq!(out.kx, out.ky);
    out
}

#[test]
fn uniform_material_recovers_its_conductivity() {
    for data in [
        json!({"type":"tsv","diameter_um":8,"pitch_um":31,"height_um":67,
               "liner_thickness_um":0.25,"liner":"si","metal":"si"}),
        json!({"type":"bga","diameter_um":150,"pitch_um":200,"height_um":125,
               "base":"si","metal":"si"}),
    ] {
        let p = cell(input(data), 2);
        close(p.kx, 150., 1e-10);
        close(p.kz, 150., 1e-10);
        close(p.density, 2330., 1e-13);
        close(p.specific_heat, 700., 1e-13);
    }
}

fn tsv() -> Config {
    input(json!({"type":"tsv","diameter_um":16,"pitch_um":40,"liner_thickness_um":1}))
}

#[test]
fn straight_tsv_is_independent_of_height() {
    let reference = cell(tsv(), 4);
    for height in [10.0, 40.0, 100.0] {
        let mut data = tsv();
        data.height_um = Some(height);
        let result = cell(data, 4);
        close(result.kx, reference.kx, 1e-10);
        close(result.kz, reference.kz, 1e-10);
    }
}

#[test]
#[ignore = "高径比截球三档网格收敛，建议使用 release 模式"]
fn nearly_spherical_joint_resolves_a_small_contact() {
    let data = input(json!({"type":"bga","diameter_um":500,"pitch_um":800,"height_um":495}));
    let green = equivalent(&data).unwrap();
    let coarse = cell(data.clone(), 6);
    let mid = cell(data.clone(), 8);
    let fine = cell(data, 10);
    println!(
        "H/D=0.99, mesh 6/8/10, green, kz = {:.8} / {:.8} / {:.8} / {:.8}",
        coarse.kz, mid.kz, fine.kz, green.kz
    );
    close(coarse.kz, mid.kz, 0.002);
    close(mid.kz, fine.kz, 0.001);
    close(mid.kx, fine.kx, 0.00001);
    close(green.kx, fine.kx, 0.0001);
    close(green.kz, fine.kz, 0.001);
}

#[test]
fn cell_uses_the_equivalent_pitch_and_handles_an_empty_layer() {
    let mut a = input(
        json!({"type":"bump","diameter_um":50,"height_um":40,"pitch_um":80,"occupancy":0.25}),
    );
    let b = input(json!({"type":"c4","diameter_um":50,"height_um":40,"count":100,"area_mm2":2.56}));
    let first = cell(a.clone(), 2);
    let second = cell(b, 2);
    close(first.kx, second.kx, 1e-10);
    close(first.kz, second.kz, 1e-10);
    a.occupancy = Some(0.);
    let empty = cell(a, 2);
    assert_eq!(empty.kx, 0.8);
    assert_eq!(empty.kz, 0.8);
    assert_eq!(empty.density, 1210.);
    assert_eq!(empty.specific_heat, 1172.);
}

#[test]
fn fem_accepts_a_lower_conductivity_inclusion() {
    let data = input(
        json!({"type":"c4","diameter_um":80,"pitch_um":100,"height_um":60,
                           "metal":"epoxy","base":"si"}),
    );
    let result = cell(data, 3);
    for k in [result.kx, result.kz] {
        assert!(0.8 < k && k < 150.);
    }
}
