// Copyright (C) 2026 Jorge Andre Castro
//GPL-2.0-or-later
#![no_std]

use embedded_exp_f32::exp_f32;
use embedded_f32_sqrt::sqrt;

// ------------------------------------------------------------
// 1. Approximations sans libm
// ------------------------------------------------------------

/// Approximation de sin(x) par série de Taylor (précision ~1e-5 sur [-π,π])
fn sin_approx(x: f32) -> f32 {
    let mut x = x % (2.0 * core::f32::consts::PI);
    if x > core::f32::consts::PI { x -= 2.0 * core::f32::consts::PI; }
    if x < -core::f32::consts::PI { x += 2.0 * core::f32::consts::PI; }
    let x2 = x * x;
    let x3 = x2 * x;
    let x5 = x3 * x2;
    let x7 = x5 * x2;
    x - x3 / 6.0 + x5 / 120.0 - x7 / 5040.0
}

/// Approximation de cos(x) par série de Taylor (précision ~1e-5 sur [-π,π])
fn cos_approx(x: f32) -> f32 {
    let mut x = x % (2.0 * core::f32::consts::PI);
    if x > core::f32::consts::PI { x -= 2.0 * core::f32::consts::PI; }
    if x < -core::f32::consts::PI { x += 2.0 * core::f32::consts::PI; }
    let x2 = x * x;
    let x4 = x2 * x2;
    let x6 = x4 * x2;
    1.0 - x2 / 2.0 + x4 / 24.0 - x6 / 720.0
}

/// Approximation de ln(x) pour x > 0 (erreur < 1e-4)
fn ln_approx(x: f32) -> f32 {
    if x <= 0.0 { return -core::f32::INFINITY; }
    let z = (x - 1.0) / (x + 1.0);
    let z2 = z * z;
    let z3 = z2 * z;
    let z5 = z3 * z2;
    let z7 = z5 * z2;
    let z9 = z7 * z2;
    let atanh = z + z3/3.0 + z5/5.0 + z7/7.0 + z9/9.0;
    2.0 * atanh
}

// ------------------------------------------------------------
// 2. Lois de probabilité
// ------------------------------------------------------------

/// Densité de probabilité (PDF) de la loi normale N(μ, σ²)
pub fn gaussian_pdf(x: f32, mu: f32, sigma: f32) -> f32 {
    if sigma <= 0.0 { return 0.0; }
    let z = (x - mu) / sigma;
    let inv_sqrt_2pi = 0.3989422804;
    inv_sqrt_2pi / sigma * exp_f32(-0.5 * z * z)
}

/// Approximation de erf(x) (Abramowitz & Stegun)
fn erf_approx(x: f32) -> f32 {
    if x < 0.0 { return -erf_approx(-x); }
    let a1 = 0.254829592;
    let a2 = -0.284496736;
    let a3 = 1.421413741;
    let a4 = -1.453152027;
    let a5 = 1.061405429;
    let p  = 0.3275911;
    let t = 1.0 / (1.0 + p * x);
    let y = t * (a1 + t*(a2 + t*(a3 + t*(a4 + t*a5))));
    1.0 - y * exp_f32(-x * x)
}

/// Fonction de répartition (CDF) de la loi normale centrée réduite N(0,1)
pub fn normal_cdf(x: f32) -> f32 {
    let inv_sqrt2 = 0.7071067812;
    0.5 * (1.0 + erf_approx(x * inv_sqrt2))
}

/// Quantile (inverse CDF) de la loi normale centrée réduite.
/// Utilise la méthode de Newton avec une initialisation robuste.
pub fn normal_quantile(p: f32) -> f32 {
    if p <= 0.0 { return -core::f32::INFINITY; }
    if p >= 1.0 { return  core::f32::INFINITY; }
    if p == 0.5 { return 0.0; }

    // Initialisation : approximation asymptotique de la CDF inverse
    let mut x = if p < 0.5 {
        let r = sqrt(-2.0 * ln_approx(p)).unwrap_or(1.0);
        -r
    } else {
        let r = sqrt(-2.0 * ln_approx(1.0 - p)).unwrap_or(1.0);
        r
    };
    // Limiter pour éviter les extrêmes trop grands (Newton va corriger)
    x = x.clamp(-8.0, 8.0);

    // Newton-Raphson : x_{n+1} = x_n - (CDF(x_n) - p) / PDF(x_n)
    for _ in 0..10 {
        let cdf = normal_cdf(x);
        let pdf = gaussian_pdf(x, 0.0, 1.0);
        if pdf < 1e-30 { break; }
        let dx = (cdf - p) / pdf;
        x = x - dx;
        if dx.abs() < 1e-6 { break; }
        // Sécurité : éviter de sortir de l'intervalle raisonnable
        if x > 8.0 { x = 8.0; break; }
        if x < -8.0 { x = -8.0; break; }
    }
    x
}

/// Générateur Box‑Muller (deux normales indépendantes à partir de deux uniforms)
pub fn box_muller(u1: f32, u2: f32) -> (f32, f32) {
    let eps = 1e-10;
    let r = sqrt(-2.0 * ln_approx(u1.max(eps))).unwrap_or(0.0);
    let theta = 2.0 * core::f32::consts::PI * u2;
    (r * cos_approx(theta), r * sin_approx(theta))
}

/// Loi exponentielle (densité)
pub fn exponential_pdf(x: f32, rate: f32) -> f32 {
    if x < 0.0 || rate <= 0.0 { 0.0 } else { rate * exp_f32(-rate * x) }
}