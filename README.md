# embedded-laws-f32

[![Crates.io](https://img.shields.io/crates/v/embedded-laws-f32.svg)](https://crates.io/crates/embedded-laws-f32)
[![Downloads](https://img.shields.io/crates/d/embedded-laws-f32.svg)](https://crates.io/crates/embedded-laws-f32)
[![docs.rs](https://img.shields.io/docsrs/embedded-laws-f32)](https://docs.rs/embedded-laws-f32)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/License-MIT%20or%20Apache--2.0-blue.svg)](https://opensource.org/licenses/MIT)

Probability distributions in `f32`, `no_std`, without `libm`: PDF/PMF, CDF,
quantile (inverse CDF) and sampling for 15+ continuous and discrete laws.

Designed for embedded targets (microcontrollers): no dependency on
libc/libm, no allocation. The transcendental functions are provided by
[`embedded-exp-f32`](https://crates.io/crates/embedded-exp-f32) (`exp`),
[`embedded-f32-sqrt`](https://crates.io/crates/embedded-f32-sqrt) (`sqrt`) and
[`embedded-trig-f32`](https://crates.io/crates/embedded-trig-f32) (`sin`, `cos`).
`ln`, `erf`/`erfc` and `ln Γ` are implemented in this crate.

## Installation

```toml
[dependencies]
embedded-laws-f32 = "0.7"
```

## Available laws

Convention: `*_pdf` is a density, `*_pmf` a probability mass function,
`*_cdf` the cumulative distribution function and `*_quantile` its inverse.

### Continuous

| Law | Functions |
|---|---|
| Normal N(0, 1) | `normal_pdf`, `normal_cdf`, `normal_quantile` |
| Gaussian N(μ, σ²) | `gaussian_pdf`, `gaussian_cdf`, `gaussian_quantile` |
| Uniform U(a, b) | `uniform_pdf`, `uniform_cdf`, `uniform_quantile` |
| Exponential Exp(λ) | `exponential_pdf`, `exponential_cdf`, `exponential_quantile`, `exponential_sample` |
| Laplace(μ, b) | `laplace_pdf`, `laplace_cdf`, `laplace_quantile` |
| Logistic(μ, s) | `logistic_pdf`, `logistic_cdf`, `logistic_quantile` |
| Cauchy(x₀, γ) | `cauchy_pdf`, `cauchy_quantile` |
| Rayleigh(σ) | `rayleigh_pdf`, `rayleigh_cdf`, `rayleigh_quantile` |
| Weibull(k, λ) | `weibull_pdf`, `weibull_cdf`, `weibull_quantile` |
| Log-normal(μ, σ) | `lognormal_pdf`, `lognormal_cdf`, `lognormal_quantile` |
| Gamma(k, θ) | `gamma_pdf` |
| Beta(α, β) | `beta_pdf` |
| Student's t(ν) | `student_t_pdf` |

### Discrete

| Law | Functions |
|---|---|
| Bernoulli(p) | `bernoulli_pmf` |
| Geometric(p) | `geometric_pmf`, `geometric_cdf` |
| Poisson(λ) | `poisson_pmf`, `poisson_cdf` |
| Binomial(n, p) | `binomial_pmf`, `binomial_cdf` |

### Helpers

| Function | Description |
|---|---|
| `box_muller(u1, u2)` | Two independent N(0, 1) samples from two uniforms on (0, 1) |
| `ln_approx(x)` | Natural logarithm, accurate over the whole `f32` range |
| `erf_approx(x)` / `erfc_approx(x)` | Error function and its complement |
| `ln_gamma(x)` | ln Γ(x) for x > 0 |
| `Xorshift32` | Tiny `no_std` PRNG with built-in samplers |

## Examples

### Gaussian density (PDF)

```rust
use embedded_laws_f32::gaussian_pdf;

// Density of N(0, 1) at x = 0: ≈ 0.39894228
let p = gaussian_pdf(0.0, 0.0, 1.0);
```

### Cumulative distribution function (CDF)

```rust
use embedded_laws_f32::{normal_cdf, gaussian_cdf};

// P(X <= 1) for X ~ N(0, 1): ≈ 0.8413447
let p = normal_cdf(1.0);

// P(X <= 25) for a sensor reading X ~ N(20, 3²): ≈ 0.9522
let q = gaussian_cdf(25.0, 20.0, 3.0);
```

### Quantile (inverse CDF)

```rust
use embedded_laws_f32::{normal_quantile, gaussian_quantile};

// Value x such that P(X <= x) = 0.975: ≈ 1.96
let x = normal_quantile(0.975);

// 95 % upper bound for X ~ N(20, 3²): ≈ 24.93
let hi = gaussian_quantile(0.975, 20.0, 3.0);
```

### Generating normal variables

```rust
use embedded_laws_f32::{box_muller, Xorshift32};

// Option 1: Box-Muller with your own uniforms (e.g. from a hardware RNG)
let (z1, z2) = box_muller(0.42, 0.13);

// Option 2: built-in PRNG (not cryptographic)
let mut rng = Xorshift32::new(0xC0FFEE);
let noise = rng.normal(0.0, 0.5);
let wait = rng.exponential(2.0);
let hits = rng.poisson(4.0);
```

### Reliability: Weibull and exponential

```rust
use embedded_laws_f32::{weibull_cdf, exponential_cdf};

// Probability that a component fails before t = 1000 h
let p_weibull = weibull_cdf(1000.0, 1.5, 2000.0);
let p_exp = exponential_cdf(1000.0, 1.0 / 2000.0);
```

### Discrete laws

```rust
use embedded_laws_f32::{poisson_pmf, binomial_pmf};

// P(X = 2) for X ~ Poisson(3): ≈ 0.2240
let a = poisson_pmf(2, 3.0);

// P(X = 3) for X ~ Binomial(10, 0.5): ≈ 0.1172
let b = binomial_pmf(3, 10, 0.5);
```

## Accuracy

All computations are done in single precision `f32`.

- `erfc` has an absolute error below ~1.5e-7 (Abramowitz & Stegun 7.1.26),
  computed directly so that the tails of the normal CDF stay accurate.
- `normal_quantile` uses an Abramowitz & Stegun 26.2.23 starting point
  refined by two Halley iterations; CDF/quantile round trips agree to
  about 1e-4.
- `ln_approx` uses exponent/mantissa range reduction followed by an
  `atanh` series, giving ~1e-7 relative error over the full domain.
- `Xorshift32::poisson` uses Knuth's method and is only suitable for
  modest λ (≲ 30). For larger λ, approximate with a Gaussian.

## no_std

This crate is `#![no_std]` and performs no allocation. It integrates
directly into a `no_std` firmware (e.g. Embassy on ESP32-C3, RP2350 or
STM32) without any additional configuration.

## 🛡️ License

Licensed under either of:

    MIT license (http://opensource.org/licenses/MIT)

    Apache License, Version 2.0 (http://www.apache.org/licenses/LICENSE-2.0)

at your option.

## 🦅 About

Developed by Jorge Andre Castro.