//! 夹具之外的 Green 近似回归。参考值和极限的来源见 docs/reference/solder-green.md。

use arrayeq::{Material, Properties, equivalent, parse};
use std::f64::consts::{FRAC_PI_4, PI};

fn joint(t: f64, d: f64, ks: f64, kb: f64) -> Properties {
    let mut cfg = parse(
        br#"{"type":"bga","method":"green","pitch_um":1,"diameter_um":0.8,
        "height_um":0.4,"occupancy":1,"metal":"s","base":"b"}"#,
    )
    .unwrap();
    cfg.diameter_um = d;
    cfg.height_um = Some(t * d);
    cfg.materials
        .insert("s".into(), Material::new(ks, 7490.0, 232.0));
    cfg.materials
        .insert("b".into(), Material::new(kb, 1.2, 1000.0));
    let p = equivalent(&cfg).unwrap_or_else(|e| panic!("t={t} d={d} ks={ks} kb={kb} {e}"));
    assert_eq!(p.kx, p.ky);
    p
}

fn diameter(gap: f64) -> f64 {
    (1.0 + gap * gap).sqrt().recip()
}

fn close(value: f64, reference: f64, tol: f64) {
    assert!(
        (value / reference - 1.0).abs() < tol,
        "{value} vs {reference}, tolerance {tol}"
    );
}

#[test]
fn narrow_lateral_gap_matches_higher_order_green_series() {
    // (t, 横向间隙, kb/ks, kx/kb)。加密的晶格级数，涵盖有限反差、高反差、
    // 两支路重叠区，以及 a<0.02 时同时缩放高度和反差的外推区。
    for (t, gap, lambda, reference) in [
        (0.7, 0.076, 0.04, 6.297054364505376),
        (0.468, 0.032, 0.0001, 20.703951238696675),
        (0.88, 0.059, 0.012, 7.991069744970693),
        (0.997, 0.048, 0.5, 1.458377737763049),
        (0.013, 0.009, 0.001, 155.6933746721807),
        (0.036, 0.0075, 0.008, 40.466377193375706),
        (0.14, 0.011, 0.012, 24.299434900780263),
    ] {
        let p = joint(t, diameter(gap), 1.0 / lambda, 1.0);
        close(p.kx, reference, if gap >= 0.02 { 1e-5 } else { 2e-4 });
    }
}

#[test]
fn small_contacts_agree_with_independent_energy_enclosures() {
    // 试温、守恒试流给出的连续解区间。最后一例是对 FEM10 偏差最大的单胞。
    for (t, d, ks, kb, lo, hi) in [
        (0.999998, 0.99999, 20.0, 1.0, 4.81234064702, 4.81707982741),
        (0.999998, 0.88, 260.0, 1.0, 9.38842451557, 9.38945247147),
        (0.9996, 0.563, 52.0, 0.026, 0.54236944604, 0.54237284262),
        (0.9993, 0.76, 36.0, 0.03, 0.89839420672, 0.89840624744),
    ] {
        let p = joint(t, d, ks, kb);
        assert!((lo..=hi).contains(&p.kz), "t={t} d={d} kz={}", p.kz);
    }
}

#[test]
fn transitions_preserve_conductivity() {
    let check = |a: Properties, b: Properties| {
        close(a.kx, b.kx, 1e-8);
        close(a.kz, b.kz, 1e-8);
    };
    for d in [diameter(0.08), 0.997, diameter(0.02)] {
        check(
            joint(0.022, d - 1e-13, 800.0, 1.0),
            joint(0.022, d + 1e-13, 800.0, 1.0),
        );
    }
    for lambda in [0.01, 0.02] {
        check(
            joint(0.25, 0.999, 1.0, lambda - 1e-13),
            joint(0.25, 0.999, 1.0, lambda + 1e-13),
        );
    }
    for ks in [20.0, 400.0] {
        let ce = (0.0025_f64).min(1.0 / (PI * ks));
        let t = (1.0 - ce * ce).sqrt();
        check(
            joint(t - 1e-14, 0.88, ks, 1.0),
            joint(t + 1e-14, 0.88, ks, 1.0),
        );
    }
}

#[test]
fn high_contrast_thin_and_dilute_limits() {
    // 极薄极密区。与理想导体窄隙主项 π/a 比较，并检查反差趋于无穷时的数值稳定性。
    let d = 1.0 - f64::EPSILON / 2.0;
    let gap = ((1.0 - d) * (1.0 + d)).sqrt() / d;
    let mut last = 1.0;
    for ks in [1.0, 10.0, 1e3, 1e5, 1e8, 1e14, 1e20, 1e40, 1e100, 1e300] {
        let p = joint(1e-16, d, ks, 1.0);
        assert!(p.kx >= last * (1.0 - 1e-12), "{ks} {} {last}", p.kx);
        close(p.kz, 1.0 + (ks - 1.0) * FRAC_PI_4 * d * d, 1e-13);
        last = p.kx;
    }
    close(last, PI / gap, 1e-6);
    let sparse = joint(0.92, 1e-9, 58.7, 0.8);
    close(sparse.kx, 0.8, 1e-14);
    close(sparse.kz, 0.8, 1e-14);
}

#[test]
fn both_directions_obey_energy_bounds_and_material_scaling() {
    for t in [0.0001, 0.41, 0.94, 0.99999999] {
        for d in [0.12, 0.83, 0.9969, 0.99995] {
            let f = FRAC_PI_4 * d * d * (1.0 - t * t / 3.0);
            let mut prev = joint(t, d, 1.0, 1.0);
            for k in [1.00001, 1.8, 40.0, 110.0, 1200.0, 1e6] {
                let lo = (1.0 - f + f / k).recip();
                let hi = 1.0 + (k - 1.0) * f;
                let p = joint(t, d, k, 1.0);
                let scaled = joint(t, d, k * 8.0, 8.0);
                for (x, last, y) in [(p.kx, prev.kx, scaled.kx), (p.kz, prev.kz, scaled.kz)] {
                    assert!(x >= last && x >= lo * (1.0 - 1e-13) && x <= hi * (1.0 + 1e-13));
                    close(y, x * 8.0, 1e-13);
                }
                prev = p;
            }
        }
    }
}
