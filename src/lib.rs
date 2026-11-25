// Copyright (C) 2026 Jorge Andre Castro
// SPDX-License-Identifier: GPL-2.0-or-later
#![no_std]

//! # embedded-laws-f32
//!
//! Probability distributions in `f32` for microcontrollers, without `libm`.
//!
//! Each law exposes, where relevant: `*_pdf` (or `*_pmf`), `*_cdf`,
//! `*_quantile`, and a sampler `*_sample(u, ...)` taking a uniform
//! `u` in (0, 1).

use embedded_exp_f32::exp_f32;
use embedded_f32_sqrt::sqrt;
// If the names differ (e.g. sin_f32 / cos_f32), only this line changes.
use embedded_trig_f32::{cos as cos_f32, sin as sin_f32};

use core::f32::consts::{LN_2, PI, SQRT_2};

const INV_SQRT_2PI: f32 = 0.398_942_3;
const HALF_LN_2PI: f32 = 0.918_938_5;
const EPS: f32 = 1e-10;

// ---------------------------------------------------------------------------
// Internal primitives
// ---------------------------------------------------------------------------

#[inline]
fn sqrt_f(x: f32) -> f32 {
    sqrt(x).unwrap_or(0.0)
}

/// ln(x) for x > 0, accurate over the whole domain (~1e-7 relative error).
/// Reduction: x = m · 2^e with m ∈ [√½, √2], then an atanh series.
pub fn ln_approx(x: f32) -> f32 {
    if x.is_nan() || x < 0.0 {
        return f32::NAN;
    }
    if x == 0.0 {
        return f32::NEG_INFINITY;
    }
    if x == f32::INFINITY {
        return f32::INFINITY;
    }

    let mut x = x;
    let mut e: i32 = 0;
    // Subnormals: scale back into the normal range.
    if x < f32::MIN_POSITIVE {
        x *= 16_777_216.0; // 2^24
        e -= 24;
    }

    let bits = x.to_bits();
    e += ((bits >> 23) & 0xFF) as i32 - 127;
    let mut m = f32::from_bits((bits & 0x007F_FFFF) | 0x3F80_0000); // [1, 2)
    if m > SQRT_2 {
        m *= 0.5;
        e += 1;
    }

    let z = (m - 1.0) / (m + 1.0);
    let z2 = z * z;
    // atanh(z) = z + z³/3 + z⁵/5 + z⁷/7 + z⁹/9   (|z| ≤ 0.1716)
    let atanh = z * (1.0 + z2 * (1.0 / 3.0 + z2 * (0.2 + z2 * (1.0 / 7.0 + z2 / 9.0))));
    (e as f32) * LN_2 + 2.0 * atanh
}

/// x^y for x > 0.
#[inline]
fn pow_pos(x: f32, y: f32) -> f32 {
    exp_f32(y * ln_approx(x))
}

/// erfc(x) for x ≥ 0 (Abramowitz & Stegun 7.1.26, abs. error < 1.5e-7).
/// Computed directly: no precision loss in the tails.
fn erfc_pos(x: f32) -> f32 {
    let a1 = 0.254_829_6;
    let a2 = -0.284_496_73;
    let a3 = 1.421_413_8;
    let a4 = -1.453_152;
    let a5 = 1.061_405_4;
    let p = 0.327_591_1;
    let t = 1.0 / (1.0 + p * x);
    let y = t * (a1 + t * (a2 + t * (a3 + t * (a4 + t * a5))));
    y * exp_f32(-x * x)
}

/// erf(x)
pub fn erf_approx(x: f32) -> f32 {
    if x < 0.0 {
        -erf_approx(-x)
    } else {
        1.0 - erfc_pos(x)
    }
}

/// erfc(x)
pub fn erfc_approx(x: f32) -> f32 {
    if x < 0.0 {
        2.0 - erfc_pos(-x)
    } else {
        erfc_pos(x)
    }
}

/// ln Γ(x) for x > 0 (shift up to x ≥ 8, then Stirling series).
pub fn ln_gamma(x: f32) -> f32 {
    if x <= 0.0 || x.is_nan() {
        return f32::NAN;
    }
    let mut x = x;
    let mut prod = 1.0f32;
    while x < 8.0 {
        prod *= x;
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    let series = inv * (1.0 / 12.0 - inv2 * (1.0 / 360.0 - inv2 * (1.0 / 1260.0)));
    (x - 0.5) * ln_approx(x) - x + HALF_LN_2PI + series - ln_approx(prod)
}

/// ln(n!)
#[inline]
fn ln_factorial(n: u32) -> f32 {
    ln_gamma(n as f32 + 1.0)
}

// ---------------------------------------------------------------------------
// Gaussian
// ---------------------------------------------------------------------------

/// Density of N(μ, σ²)
pub fn gaussian_pdf(x: f32, mu: f32, sigma: f32) -> f32 {
    if sigma <= 0.0 {
        return 0.0;
    }
    let z = (x - mu) / sigma;
    INV_SQRT_2PI / sigma * exp_f32(-0.5 * z * z)
}

/// Density of N(0, 1)
#[inline]
pub fn normal_pdf(x: f32) -> f32 {
    INV_SQRT_2PI * exp_f32(-0.5 * x * x)
}

/// CDF of N(0, 1) — accurate tails thanks to erfc.
pub fn normal_cdf(x: f32) -> f32 {
    0.5 * erfc_approx(-x / SQRT_2)
}

/// CDF of N(μ, σ²)
pub fn gaussian_cdf(x: f32, mu: f32, sigma: f32) -> f32 {
    if sigma <= 0.0 {
        return if x < mu { 0.0 } else { 1.0 };
    }
    normal_cdf((x - mu) / sigma)
}

/// Quantile of N(0, 1): A&S 26.2.23 starting point, then 2 Halley iterations.
pub fn normal_quantile(p: f32) -> f32 {
    if p.is_nan() || !(0.0..=1.0).contains(&p) {
        return f32::NAN;
    }
    if p == 0.0 {
        return f32::NEG_INFINITY;
    }
    if p == 1.0 {
        return f32::INFINITY;
    }
    if p == 0.5 {
        return 0.0;
    }

    // Work on the lower tail, then mirror the result.
    let upper = p > 0.5;
    let q = if upper { 1.0 - p } else { p };
    let q = q.max(EPS);

    let t = sqrt_f(-2.0 * ln_approx(q));
    let num = 2.515_517 + t * (0.802_853 + t * 0.010_328);
    let den = 1.0 + t * (1.432_788 + t * (0.189_269 + t * 0.001_308));
    let mut x = -(t - num / den); // lower tail (x < 0)

    for _ in 0..2 {
        let pdf = normal_pdf(x);
        if pdf < 1e-30 {
            break;
        }
        let u = (normal_cdf(x) - q) / pdf;
        x -= u / (1.0 + 0.5 * x * u); // Halley
    }
    x = x.clamp(-9.0, 9.0);

    if upper {
        -x
    } else {
        x
    }
}

/// Quantile of N(μ, σ²)
pub fn gaussian_quantile(p: f32, mu: f32, sigma: f32) -> f32 {
    mu + sigma * normal_quantile(p)
}

/// Box-Muller: two independent N(0,1) samples from two uniforms.
pub fn box_muller(u1: f32, u2: f32) -> (f32, f32) {
    let r = sqrt_f(-2.0 * ln_approx(u1.max(EPS)));
    let theta = 2.0 * PI * u2;
    (r * cos_f32(theta), r * sin_f32(theta))
}

// ---------------------------------------------------------------------------
// Continuous uniform U(a, b)
// ---------------------------------------------------------------------------

pub fn uniform_pdf(x: f32, a: f32, b: f32) -> f32 {
    if b <= a || x < a || x > b {
        0.0
    } else {
        1.0 / (b - a)
    }
}

pub fn uniform_cdf(x: f32, a: f32, b: f32) -> f32 {
    if b <= a {
        return if x < a { 0.0 } else { 1.0 };
    }
    ((x - a) / (b - a)).clamp(0.0, 1.0)
}

pub fn uniform_quantile(p: f32, a: f32, b: f32) -> f32 {
    a + p.clamp(0.0, 1.0) * (b - a)
}

// ---------------------------------------------------------------------------
// Exponential Exp(λ)
// ---------------------------------------------------------------------------

/// Density of the exponential distribution
pub fn exponential_pdf(x: f32, rate: f32) -> f32 {
    if x < 0.0 || rate <= 0.0 {
        0.0
    } else {
        rate * exp_f32(-rate * x)
    }
}

pub fn exponential_cdf(x: f32, rate: f32) -> f32 {
    if x <= 0.0 || rate <= 0.0 {
        0.0
    } else {
        1.0 - exp_f32(-rate * x)
    }
}

pub fn exponential_quantile(p: f32, rate: f32) -> f32 {
    if rate <= 0.0 || !(0.0..1.0).contains(&p) {
        return if p >= 1.0 { f32::INFINITY } else { f32::NAN };
    }
    -ln_approx(1.0 - p) / rate
}

/// Exponential sample from a uniform u ∈ (0, 1).
pub fn exponential_sample(u: f32, rate: f32) -> f32 {
    -ln_approx(u.max(EPS)) / rate
}

// ---------------------------------------------------------------------------
// Laplace(μ, b)
// ---------------------------------------------------------------------------

pub fn laplace_pdf(x: f32, mu: f32, b: f32) -> f32 {
    if b <= 0.0 {
        return 0.0;
    }
    let d = if x >= mu { x - mu } else { mu - x };
    exp_f32(-d / b) / (2.0 * b)
}

pub fn laplace_cdf(x: f32, mu: f32, b: f32) -> f32 {
    if b <= 0.0 {
        return if x < mu { 0.0 } else { 1.0 };
    }
    if x < mu {
        0.5 * exp_f32((x - mu) / b)
    } else {
        1.0 - 0.5 * exp_f32(-(x - mu) / b)
    }
}

pub fn laplace_quantile(p: f32, mu: f32, b: f32) -> f32 {
    if !(0.0..=1.0).contains(&p) || b <= 0.0 {
        return f32::NAN;
    }
    if p == 0.0 {
        return f32::NEG_INFINITY;
    }
    if p == 1.0 {
        return f32::INFINITY;
    }
    if p < 0.5 {
        mu + b * ln_approx(2.0 * p)
    } else {
        mu - b * ln_approx(2.0 * (1.0 - p))
    }
}

// ---------------------------------------------------------------------------
// Logistic(μ, s)
// ---------------------------------------------------------------------------

pub fn logistic_pdf(x: f32, mu: f32, s: f32) -> f32 {
    if s <= 0.0 {
        return 0.0;
    }
    let e = exp_f32(-(x - mu).abs() / s);
    e / (s * (1.0 + e) * (1.0 + e))
}

pub fn logistic_cdf(x: f32, mu: f32, s: f32) -> f32 {
    if s <= 0.0 {
        return if x < mu { 0.0 } else { 1.0 };
    }
    let z = (x - mu) / s;
    if z >= 0.0 {
        1.0 / (1.0 + exp_f32(-z))
    } else {
        let e = exp_f32(z);
        e / (1.0 + e)
    }
}

pub fn logistic_quantile(p: f32, mu: f32, s: f32) -> f32 {
    if !(0.0..=1.0).contains(&p) || s <= 0.0 {
        return f32::NAN;
    }
    if p == 0.0 {
        return f32::NEG_INFINITY;
    }
    if p == 1.0 {
        return f32::INFINITY;
    }
    mu + s * ln_approx(p / (1.0 - p))
}

// ---------------------------------------------------------------------------
// Cauchy(x0, γ)
// ---------------------------------------------------------------------------

pub fn cauchy_pdf(x: f32, x0: f32, gamma: f32) -> f32 {
    if gamma <= 0.0 {
        return 0.0;
    }
    let z = (x - x0) / gamma;
    1.0 / (PI * gamma * (1.0 + z * z))
}

/// Quantile: x0 + γ·tan(π(p − ½)), with tan = sin/cos.
pub fn cauchy_quantile(p: f32, x0: f32, gamma: f32) -> f32 {
    if !(0.0..=1.0).contains(&p) || gamma <= 0.0 {
        return f32::NAN;
    }
    let a = PI * (p - 0.5);
    let c = cos_f32(a);
    if c.abs() < 1e-12 {
        return if p > 0.5 { f32::INFINITY } else { f32::NEG_INFINITY };
    }
    x0 + gamma * sin_f32(a) / c
}

// ---------------------------------------------------------------------------
// Rayleigh(σ)
// ---------------------------------------------------------------------------

pub fn rayleigh_pdf(x: f32, sigma: f32) -> f32 {
    if x < 0.0 || sigma <= 0.0 {
        return 0.0;
    }
    let s2 = sigma * sigma;
    x / s2 * exp_f32(-x * x / (2.0 * s2))
}

pub fn rayleigh_cdf(x: f32, sigma: f32) -> f32 {
    if x <= 0.0 || sigma <= 0.0 {
        return 0.0;
    }
    1.0 - exp_f32(-x * x / (2.0 * sigma * sigma))
}

pub fn rayleigh_quantile(p: f32, sigma: f32) -> f32 {
    if !(0.0..1.0).contains(&p) || sigma <= 0.0 {
        return if p >= 1.0 { f32::INFINITY } else { f32::NAN };
    }
    sigma * sqrt_f(-2.0 * ln_approx(1.0 - p))
}

// ---------------------------------------------------------------------------
// Weibull(k, λ)  — k = shape, λ = scale
// ---------------------------------------------------------------------------

pub fn weibull_pdf(x: f32, k: f32, lambda: f32) -> f32 {
    if x < 0.0 || k <= 0.0 || lambda <= 0.0 {
        return 0.0;
    }
    if x == 0.0 {
        return if k < 1.0 {
            f32::INFINITY
        } else if k == 1.0 {
            1.0 / lambda
        } else {
            0.0
        };
    }
    let r = x / lambda;
    (k / lambda) * pow_pos(r, k - 1.0) * exp_f32(-pow_pos(r, k))
}

pub fn weibull_cdf(x: f32, k: f32, lambda: f32) -> f32 {
    if x <= 0.0 || k <= 0.0 || lambda <= 0.0 {
        return 0.0;
    }
    1.0 - exp_f32(-pow_pos(x / lambda, k))
}

pub fn weibull_quantile(p: f32, k: f32, lambda: f32) -> f32 {
    if !(0.0..1.0).contains(&p) || k <= 0.0 || lambda <= 0.0 {
        return if p >= 1.0 { f32::INFINITY } else { f32::NAN };
    }
    lambda * pow_pos(-ln_approx(1.0 - p), 1.0 / k)
}

// ---------------------------------------------------------------------------
// Log-normal LogN(μ, σ)
// ---------------------------------------------------------------------------

pub fn lognormal_pdf(x: f32, mu: f32, sigma: f32) -> f32 {
    if x <= 0.0 || sigma <= 0.0 {
        return 0.0;
    }
    let z = (ln_approx(x) - mu) / sigma;
    INV_SQRT_2PI / (x * sigma) * exp_f32(-0.5 * z * z)
}

pub fn lognormal_cdf(x: f32, mu: f32, sigma: f32) -> f32 {
    if x <= 0.0 {
        return 0.0;
    }
    gaussian_cdf(ln_approx(x), mu, sigma)
}

pub fn lognormal_quantile(p: f32, mu: f32, sigma: f32) -> f32 {
    exp_f32(gaussian_quantile(p, mu, sigma))
}

// ---------------------------------------------------------------------------
// Gamma(k, θ), Beta(α, β), Student(ν) — densities
// ---------------------------------------------------------------------------

/// Gamma density (k = shape, θ = scale)
pub fn gamma_pdf(x: f32, k: f32, theta: f32) -> f32 {
    if x < 0.0 || k <= 0.0 || theta <= 0.0 {
        return 0.0;
    }
    if x == 0.0 {
        return if k < 1.0 {
            f32::INFINITY
        } else if k == 1.0 {
            1.0 / theta
        } else {
            0.0
        };
    }
    exp_f32((k - 1.0) * ln_approx(x) - x / theta - ln_gamma(k) - k * ln_approx(theta))
}

/// Beta(α, β) density on [0, 1]
pub fn beta_pdf(x: f32, alpha: f32, beta: f32) -> f32 {
    if alpha <= 0.0 || beta <= 0.0 || !(0.0..=1.0).contains(&x) {
        return 0.0;
    }
    if x == 0.0 || x == 1.0 {
        let a = if x == 0.0 { alpha } else { beta };
        return if a < 1.0 {
            f32::INFINITY
        } else if a == 1.0 {
            exp_f32(ln_gamma(alpha + beta) - ln_gamma(alpha) - ln_gamma(beta))
        } else {
            0.0
        };
    }
    let ln_b = ln_gamma(alpha) + ln_gamma(beta) - ln_gamma(alpha + beta);
    exp_f32((alpha - 1.0) * ln_approx(x) + (beta - 1.0) * ln_approx(1.0 - x) - ln_b)
}

/// Student's t density with ν degrees of freedom
pub fn student_t_pdf(x: f32, nu: f32) -> f32 {
    if nu <= 0.0 {
        return 0.0;
    }
    let c = ln_gamma(0.5 * (nu + 1.0)) - ln_gamma(0.5 * nu) - 0.5 * ln_approx(nu * PI);
    exp_f32(c - 0.5 * (nu + 1.0) * ln_approx(1.0 + x * x / nu))
}

// ---------------------------------------------------------------------------
// Discrete laws
// ---------------------------------------------------------------------------

/// Bernoulli(p): P(X = k), k ∈ {0, 1}
pub fn bernoulli_pmf(k: u32, p: f32) -> f32 {
    if !(0.0..=1.0).contains(&p) {
        return 0.0;
    }
    match k {
        0 => 1.0 - p,
        1 => p,
        _ => 0.0,
    }
}

/// Geometric(p): number of trials until the first success (k ≥ 1)
pub fn geometric_pmf(k: u32, p: f32) -> f32 {
    if k == 0 || p <= 0.0 || p > 1.0 {
        return 0.0;
    }
    if p == 1.0 {
        return if k == 1 { 1.0 } else { 0.0 };
    }
    p * exp_f32((k - 1) as f32 * ln_approx(1.0 - p))
}

pub fn geometric_cdf(k: u32, p: f32) -> f32 {
    if k == 0 || p <= 0.0 || p > 1.0 {
        return 0.0;
    }
    if p == 1.0 {
        return 1.0;
    }
    1.0 - exp_f32(k as f32 * ln_approx(1.0 - p))
}

/// Poisson(λ): P(X = k)
pub fn poisson_pmf(k: u32, lambda: f32) -> f32 {
    if lambda < 0.0 {
        return 0.0;
    }
    if lambda == 0.0 {
        return if k == 0 { 1.0 } else { 0.0 };
    }
    exp_f32(k as f32 * ln_approx(lambda) - lambda - ln_factorial(k))
}

/// Poisson(λ): P(X ≤ k) via the recurrence p(i+1) = p(i)·λ/(i+1)
pub fn poisson_cdf(k: u32, lambda: f32) -> f32 {
    if lambda < 0.0 {
        return 0.0;
    }
    let mut term = exp_f32(-lambda);
    let mut sum = term;
    for i in 0..k {
        term *= lambda / (i + 1) as f32;
        sum += term;
        if term < 1e-12 && (i as f32) > lambda {
            break;
        }
    }
    sum.min(1.0)
}

/// Binomial(n, p): P(X = k)
pub fn binomial_pmf(k: u32, n: u32, p: f32) -> f32 {
    if k > n || !(0.0..=1.0).contains(&p) {
        return 0.0;
    }
    if p == 0.0 {
        return if k == 0 { 1.0 } else { 0.0 };
    }
    if p == 1.0 {
        return if k == n { 1.0 } else { 0.0 };
    }
    let ln_c = ln_factorial(n) - ln_factorial(k) - ln_factorial(n - k);
    exp_f32(ln_c + k as f32 * ln_approx(p) + (n - k) as f32 * ln_approx(1.0 - p))
}

pub fn binomial_cdf(k: u32, n: u32, p: f32) -> f32 {
    let top = if k > n { n } else { k };
    let mut sum = 0.0;
    for i in 0..=top {
        sum += binomial_pmf(i, n, p);
    }
    sum.min(1.0)
}

// ---------------------------------------------------------------------------
// Pseudo-random generator and samplers
// ---------------------------------------------------------------------------

/// Xorshift32: tiny `no_std` PRNG (not cryptographic).
#[derive(Clone, Copy, Debug)]
pub struct Xorshift32 {
    state: u32,
}

impl Xorshift32 {
    pub const fn new(seed: u32) -> Self {
        Self {
            state: if seed == 0 { 0x9E37_79B9 } else { seed },
        }
    }

    pub fn next_u32(&mut self) -> u32 {
        let mut x = self.state;
        x ^= x << 13;
        x ^= x >> 17;
        x ^= x << 5;
        self.state = x;
        x
    }

    /// Open uniform in (0, 1) — never 0 nor 1.
    pub fn next_f32(&mut self) -> f32 {
        ((self.next_u32() >> 8) as f32 + 0.5) / 16_777_216.0
    }

    pub fn uniform(&mut self, a: f32, b: f32) -> f32 {
        uniform_quantile(self.next_f32(), a, b)
    }

    pub fn normal(&mut self, mu: f32, sigma: f32) -> f32 {
        let (z, _) = box_muller(self.next_f32(), self.next_f32());
        mu + sigma * z
    }

    /// Two N(μ, σ²) samples at once (wastes none).
    pub fn normal_pair(&mut self, mu: f32, sigma: f32) -> (f32, f32) {
        let (a, b) = box_muller(self.next_f32(), self.next_f32());
        (mu + sigma * a, mu + sigma * b)
    }

    pub fn exponential(&mut self, rate: f32) -> f32 {
        exponential_sample(self.next_f32(), rate)
    }

    pub fn laplace(&mut self, mu: f32, b: f32) -> f32 {
        laplace_quantile(self.next_f32(), mu, b)
    }

    pub fn logistic(&mut self, mu: f32, s: f32) -> f32 {
        logistic_quantile(self.next_f32(), mu, s)
    }

    pub fn rayleigh(&mut self, sigma: f32) -> f32 {
        rayleigh_quantile(self.next_f32(), sigma)
    }

    pub fn weibull(&mut self, k: f32, lambda: f32) -> f32 {
        weibull_quantile(self.next_f32(), k, lambda)
    }

    pub fn lognormal(&mut self, mu: f32, sigma: f32) -> f32 {
        exp_f32(self.normal(mu, sigma))
    }

    pub fn bernoulli(&mut self, p: f32) -> bool {
        self.next_f32() < p
    }

    /// Geometric(p) by inversion (k ≥ 1)
    pub fn geometric(&mut self, p: f32) -> u32 {
        if p >= 1.0 {
            return 1;
        }
        if p <= 0.0 {
            return u32::MAX;
        }
        let k = ln_approx(self.next_f32()) / ln_approx(1.0 - p);
        (k as u32).saturating_add(1)
    }

    /// Poisson(λ) via Knuth's method (suited to modest λ, ≲ 30)
    pub fn poisson(&mut self, lambda: f32) -> u32 {
        let limit = exp_f32(-lambda);
        let mut k = 0u32;
        let mut p = 1.0f32;
        loop {
            p *= self.next_f32();
            if p <= limit {
                return k;
            }
            k += 1;
            if k > 1000 {
                return k;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f32, b: f32, tol: f32) -> bool {
        (a - b).abs() <= tol
    }

    #[test]
    fn ln_is_accurate() {
        assert!(close(ln_approx(1.0), 0.0, 1e-6));
        assert!(close(ln_approx(core::f32::consts::E), 1.0, 1e-5));
        assert!(close(ln_approx(10.0), 2.302_585, 1e-5));
        assert!(close(ln_approx(1e-6), -13.815_511, 1e-4));
        assert!(close(ln_approx(1e6), 13.815_511, 1e-4));
        assert!(ln_approx(0.0) == f32::NEG_INFINITY);
        assert!(ln_approx(-1.0).is_nan());
    }

    #[test]
    fn ln_gamma_matches_factorials() {
        assert!(close(ln_gamma(1.0), 0.0, 1e-4));
        assert!(close(ln_gamma(5.0), 3.178_054, 1e-3)); // ln 24
        assert!(close(ln_gamma(0.5), 0.572_365, 1e-3)); // ln √π
    }

    #[test]
    fn normal_cdf_and_quantile_roundtrip() {
        assert!(close(normal_cdf(0.0), 0.5, 1e-6));
        assert!(close(normal_cdf(1.96), 0.975, 1e-3));
        for &p in &[0.001f32, 0.025, 0.1, 0.3, 0.5, 0.7, 0.9, 0.975, 0.999] {
            let x = normal_quantile(p);
            assert!(close(normal_cdf(x), p, 2e-4), "p = {p}");
        }
        assert!(close(normal_quantile(0.975), 1.959_964, 2e-3));
    }

    #[test]
    fn symmetric_quantile() {
        assert!(close(normal_quantile(0.2), -normal_quantile(0.8), 1e-4));
    }

    #[test]
    fn exponential_roundtrip() {
        let x = exponential_quantile(0.63, 2.0);
        assert!(close(exponential_cdf(x, 2.0), 0.63, 1e-4));
    }

    #[test]
    fn laplace_logistic_roundtrip() {
        for &p in &[0.05f32, 0.4, 0.6, 0.95] {
            assert!(close(laplace_cdf(laplace_quantile(p, 1.0, 2.0), 1.0, 2.0), p, 1e-4));
            assert!(close(logistic_cdf(logistic_quantile(p, 1.0, 2.0), 1.0, 2.0), p, 1e-4));
        }
    }

    #[test]
    fn weibull_rayleigh_roundtrip() {
        for &p in &[0.1f32, 0.5, 0.9] {
            assert!(close(weibull_cdf(weibull_quantile(p, 1.5, 2.0), 1.5, 2.0), p, 1e-3));
            assert!(close(rayleigh_cdf(rayleigh_quantile(p, 1.5), 1.5), p, 1e-4));
        }
    }

    #[test]
    fn poisson_binomial_sum_to_one() {
        assert!(close(poisson_cdf(40, 5.0), 1.0, 1e-4));
        assert!(close(binomial_cdf(10, 10, 0.3), 1.0, 1e-4));
        assert!(close(poisson_pmf(2, 3.0), 0.224_042, 1e-3));
        assert!(close(binomial_pmf(3, 10, 0.5), 0.117_187_5, 1e-3));
    }

    #[test]
    fn gamma_beta_student_are_densities() {
        // Gamma(1, θ) = Exp(1/θ)
        assert!(close(gamma_pdf(1.0, 1.0, 2.0), exponential_pdf(1.0, 0.5), 1e-3));
        // Beta(1, 1) = U(0, 1)
        assert!(close(beta_pdf(0.3, 1.0, 1.0), 1.0, 1e-3));
        // Student with large ν → normal
        assert!(close(student_t_pdf(0.0, 1000.0), normal_pdf(0.0), 1e-3));
    }

    #[test]
    fn rng_moments() {
        let mut rng = Xorshift32::new(42);
        let n = 20_000;
        let (mut s, mut s2) = (0.0f32, 0.0f32);
        for _ in 0..n {
            let x = rng.normal(0.0, 1.0);
            s += x;
            s2 += x * x;
        }
        let mean = s / n as f32;
        let var = s2 / n as f32 - mean * mean;
        assert!(close(mean, 0.0, 0.05));
        assert!(close(var, 1.0, 0.08));
    }
}