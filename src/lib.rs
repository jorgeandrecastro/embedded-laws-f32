// Copyright (C) 2026 Jorge Andre Castro
// SPDX-License-Identifier: GPL-2.0-or-later
#![no_std]

use embedded_exp_f32::exp_f32;
use embedded_f32_sqrt::sqrt;
// Si les noms diffèrent (ex. sin_f32 / cos_f32), seule cette ligne change.
use embedded_trig_f32::{cos as cos_f32, sin as sin_f32};

/// Approximation of ln(x) for x > 0 (error < 1e-4 near 1, degrades near 0)
fn ln_approx(x: f32) -> f32 {
    if x <= 0.0 {
        return f32::NEG_INFINITY;
    }
    let z = (x - 1.0) / (x + 1.0);
    let z2 = z * z;
    let z3 = z2 * z;
    let z5 = z3 * z2;
    let z7 = z5 * z2;
    let z9 = z7 * z2;
    let atanh = z + z3 / 3.0 + z5 / 5.0 + z7 / 7.0 + z9 / 9.0;
    2.0 * atanh
}

/// Probability density function (PDF) of the normal distribution N(μ, σ²)
pub fn gaussian_pdf(x: f32, mu: f32, sigma: f32) -> f32 {
    if sigma <= 0.0 {
        return 0.0;
    }
    let z = (x - mu) / sigma;
    let inv_sqrt_2pi = 0.398_942_3;
    inv_sqrt_2pi / sigma * exp_f32(-0.5 * z * z)
}

/// Approximation of erf(x) (Abramowitz & Stegun 7.1.26)
fn erf_approx(x: f32) -> f32 {
    if x < 0.0 {
        return -erf_approx(-x);
    }
    let a1 = 0.254_829_6;
    let a2 = -0.284_496_73;
    let a3 = 1.421_413_8;
    let a4 = -1.453_152;
    let a5 = 1.061_405_4;
    let p = 0.327_591_1;
    let t = 1.0 / (1.0 + p * x);
    let y = t * (a1 + t * (a2 + t * (a3 + t * (a4 + t * a5))));
    1.0 - y * exp_f32(-x * x)
}

/// Cumulative distribution function (CDF) of the standard normal N(0,1)
pub fn normal_cdf(x: f32) -> f32 {
    let inv_sqrt2 = 0.707_106_8;
    0.5 * (1.0 + erf_approx(x * inv_sqrt2))
}

/// Quantile (inverse CDF) of the standard normal distribution.
/// Uses Newton's method with a robust initial guess.
pub fn normal_quantile(p: f32) -> f32 {
    if p <= 0.0 {
        return f32::NEG_INFINITY;
    }
    if p >= 1.0 {
        return f32::INFINITY;
    }
    if p == 0.5 {
        return 0.0;
    }

    let mut x = if p < 0.5 {
        -sqrt(-2.0 * ln_approx(p)).unwrap_or(1.0)
    } else {
        sqrt(-2.0 * ln_approx(1.0 - p)).unwrap_or(1.0)
    };
    x = x.clamp(-8.0, 8.0);

    for _ in 0..10 {
        let cdf = normal_cdf(x);
        let pdf = gaussian_pdf(x, 0.0, 1.0);
        if pdf < 1e-30 {
            break;
        }
        let dx = (cdf - p) / pdf;
        x -= dx;
        if dx.abs() < 1e-6 {
            break;
        }
        if x > 8.0 {
            x = 8.0;
            break;
        }
        if x < -8.0 {
            x = -8.0;
            break;
        }
    }
    x
}

/// Box-Muller generator (two independent normals from two uniforms)
pub fn box_muller(u1: f32, u2: f32) -> (f32, f32) {
    let eps = 1e-10;
    let r = sqrt(-2.0 * ln_approx(u1.max(eps))).unwrap_or(0.0);
    let theta = 2.0 * core::f32::consts::PI * u2;
    (r * cos_f32(theta), r * sin_f32(theta))
}

/// Exponential distribution (density)
pub fn exponential_pdf(x: f32, rate: f32) -> f32 {
    if x < 0.0 || rate <= 0.0 {
        0.0
    } else {
        rate * exp_f32(-rate * x)
    }
}