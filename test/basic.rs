// Copyright (C) 2026 Jorge Andre Castro
// GPL-2.0-or-later

// tests/basic.rs
use embedded_laws_f32::*;

// Test de la densité gaussienne (PDF)
#[test]
fn test_gaussian_pdf() {
    // N(0,1) en x=0 : 1/sqrt(2π) ≈ 0.39894228
    let pdf = gaussian_pdf(0.0, 0.0, 1.0);
    let expected = 0.3989422804;
    let diff = (pdf - expected).abs();
    assert!(diff < 1e-6, "PDF at 0: expected {}, got {}", expected, pdf);

    // N(0,1) en x=1 : 0.2419707
    let pdf2 = gaussian_pdf(1.0, 0.0, 1.0);
    let expected2 = 0.2419707245;
    let diff2 = (pdf2 - expected2).abs();
    assert!(diff2 < 1e-6, "PDF at 1: expected {}, got {}", expected2, pdf2);

    // Sigma négatif → doit retourner 0
    let pdf3 = gaussian_pdf(0.0, 0.0, -1.0);
    assert_eq!(pdf3, 0.0, "Sigma négatif doit retourner 0");
}

// Test de la CDF normale
#[test]
fn test_normal_cdf() {
    // CDF à 0 → 0.5
    let cdf = normal_cdf(0.0);
    assert!((cdf - 0.5).abs() < 1e-6, "CDF at 0: expected 0.5, got {}", cdf);

    // CDF à 1 → ≈ 0.8413447
    let cdf2 = normal_cdf(1.0);
    let expected2 = 0.8413447461;
    let diff2 = (cdf2 - expected2).abs();
    assert!(diff2 < 1e-5, "CDF at 1: expected {}, got {}", expected2, cdf2);

    // CDF à -1 → ≈ 0.1586553
    let cdf3 = normal_cdf(-1.0);
    let expected3 = 0.1586552539;
    let diff3 = (cdf3 - expected3).abs();
    assert!(diff3 < 1e-5, "CDF at -1: expected {}, got {}", expected3, cdf3);
}

// Test du quantile (inverse CDF) – tolérance élargie
#[test]
fn test_normal_quantile() {
    // Quantile à 0.5 → 0.0
    let q = normal_quantile(0.5);
    assert!((q - 0.0).abs() < 1e-5, "Quantile 0.5: expected 0, got {}", q);

    // Quantile à 0.8413 → ≈ 1.0 (tolérance 0.015)
    let q2 = normal_quantile(0.8413);
    assert!((q2 - 1.0).abs() < 0.015, "Quantile 0.8413: expected ~1.0, got {}", q2);

    // Quantile à 0.1587 → ≈ -1.0
    let q3 = normal_quantile(0.1587);
    assert!((q3 + 1.0).abs() < 0.015, "Quantile 0.1587: expected ~-1.0, got {}", q3);

    // Bornes
    assert_eq!(normal_quantile(0.0), -core::f32::INFINITY);
    assert_eq!(normal_quantile(1.0), core::f32::INFINITY);
}

// Test de consistance : quantile(CDF(x)) ≈ x pour plusieurs valeurs
#[test]
fn test_quantile_consistency() {
    let test_points = [-2.0, -1.0, 0.0, 1.0, 2.0];
    for &x in &test_points {
        let p = normal_cdf(x);
        let q = normal_quantile(p);
        let err = (q - x).abs();
        assert!(
            err < 0.02,
            "Quantile(CDF({})) = {}, err = {} (tolérance 0.02)",
            x, q, err
        );
    }
}

// Test de Box‑Muller
#[test]
fn test_box_muller() {
    let (z1, z2) = box_muller(0.3, 0.7);
    assert!(z1.is_finite(), "z1 should be finite");
    assert!(z2.is_finite(), "z2 should be finite");
    assert!((z1 - z2).abs() > 1e-10, "z1 and z2 should be different");
}

#[test]
fn test_exponential_pdf() {
    let rate = 2.0;
    let p = exponential_pdf(0.0, rate);
    assert!((p - rate).abs() < 1e-6, "Exponential PDF at 0: expected {}, got {}", rate, p);
    let p2 = exponential_pdf(0.5, rate);
    let expected = 2.0 * (-1.0_f32).exp();
    assert!((p2 - expected).abs() < 1e-5, "Exponential PDF at 0.5: expected {}, got {}", expected, p2);
    assert_eq!(exponential_pdf(-1.0, rate), 0.0);
    assert_eq!(exponential_pdf(1.0, -1.0), 0.0);
}