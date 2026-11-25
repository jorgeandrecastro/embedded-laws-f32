# embedded-laws-f32

[![Crates.io](https://img.shields.io/crates/v/embedded-laws-f32.svg)](https://crates.io/crates/embedded-laws-f32)
[![Downloads](https://img.shields.io/crates/d/embedded-laws-f32.svg)](https://crates.io/crates/embedded-laws-f32)
[![docs.rs](https://img.shields.io/docsrs/embedded-laws-f32)](https://docs.rs/embedded-laws-f32)
[![License](https://img.shields.io/crates/l/embedded-laws-f32.svg)](https://github.com/jorgeandrecastro/embedded-laws-f32/blob/main/LICENSE)

Probability distributions (Gaussian, normal, exponential) in `f32`, `no_std`, without `libm`.

Designed for embedded targets (microcontrollers): no dependency on
libc/libm, no allocation. The transcendental functions (`exp`, `sqrt`)
are provided by [`embedded-exp-f32`](https://crates.io/crates/embedded-exp-f32)
and [`embedded-f32-sqrt`](https://crates.io/crates/embedded-f32-sqrt).

## Installation

```toml
[dependencies]
embedded-laws-f32 = "0.3"
```

## Available functions

| Function | Description |
|---|---|
| `gaussian_pdf(x, mu, sigma)` | Density of the normal distribution N(μ, σ²) |
| `normal_cdf(x)` | Cumulative distribution function of N(0,1) |
| `normal_quantile(p)` | Quantile (inverse CDF) of N(0,1) |
| `box_muller(u1, u2)` | Generates two independent normals from two uniforms |
| `exponential_pdf(x, rate)` | Density of the exponential distribution |

## Examples

### Gaussian density (PDF)

```rust
use embedded_laws_f32::gaussian_pdf;

// Density of N(0, 1) at x = 0: ≈ 0.39894228
let p = gaussian_pdf(0.0, 0.0, 1.0);
```

### Normal cumulative distribution function (CDF)

```rust
use embedded_laws_f32::normal_cdf;

// P(X <= 1) for X ~ N(0,1): ≈ 0.8413447
let p = normal_cdf(1.0);
```

### Quantile (inverse CDF)

```rust
use embedded_laws_f32::normal_quantile;

// Value x such that P(X <= x) = 0.975: ≈ 1.96
let x = normal_quantile(0.975);
```

### Generating normal variables (Box-Muller)

```rust
use embedded_laws_f32::box_muller;

// u1, u2: two uniform samples on (0, 1), e.g. from a hardware RNG
let (z1, z2) = box_muller(0.42, 0.13);
```

### Exponential density

```rust
use embedded_laws_f32::exponential_pdf;

// Density at x = 0.5 for a rate (lambda) of 2.0
let p = exponential_pdf(0.5, 2.0);
```

## no_std

This crate is `#![no_std]` and performs no allocation. It integrates
directly into a `no_std` firmware (e.g. Embassy on ESP32-C3) without
any additional configuration.

## License

GPL-2.0-or-later

## Copyright (C) 2026 Jorge Andre Castro