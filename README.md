# embedded-laws-f32

[![Crates.io](https://img.shields.io/crates/v/embedded-laws-f32.svg)](https://crates.io/crates/embedded-laws-f32)
[![Downloads](https://img.shields.io/crates/d/embedded-laws-f32.svg)](https://crates.io/crates/embedded-laws-f32)
[![docs.rs](https://img.shields.io/docsrs/embedded-laws-f32)](https://docs.rs/embedded-laws-f32)
[![License](https://img.shields.io/crates/l/embedded-laws-f32.svg)](https://github.com/jorgeandrecastro/embedded-laws-f32/blob/main/LICENSE)

Lois de probabilité (gaussienne, normale, exponentielle) en `f32`, `no_std`, sans `libm`.

Pensé pour les cibles embarquées (microcontrôleurs) : aucune dépendance à la
libc/libm, pas d'allocation. Les fonctions transcendantes (`exp`, `sqrt`)
sont fournies par [`embedded-exp-f32`](https://crates.io/crates/embedded-exp-f32)
et [`embedded-f32-sqrt`](https://crates.io/crates/embedded-f32-sqrt).

## Installation

```toml
[dependencies]
embedded-laws-f32 = "0.1"
```

## Fonctions disponibles

| Fonction | Description |
|---|---|
| `gaussian_pdf(x, mu, sigma)` | Densité de la loi normale N(μ, σ²) |
| `normal_cdf(x)` | Fonction de répartition de N(0,1) |
| `normal_quantile(p)` | Quantile (inverse CDF) de N(0,1) |
| `box_muller(u1, u2)` | Génère deux normales indépendantes à partir de deux uniformes |
| `exponential_pdf(x, rate)` | Densité de la loi exponentielle |

## Exemples

### Densité gaussienne (PDF)

```rust
use embedded_laws_f32::gaussian_pdf;

// Densité de N(0, 1) en x = 0 : ≈ 0.39894228
let p = gaussian_pdf(0.0, 0.0, 1.0);
```

### Fonction de répartition normale (CDF)

```rust
use embedded_laws_f32::normal_cdf;

// P(X <= 1) pour X ~ N(0,1) : ≈ 0.8413447
let p = normal_cdf(1.0);
```

### Quantile (inverse CDF)

```rust
use embedded_laws_f32::normal_quantile;

// Valeur x telle que P(X <= x) = 0.975 : ≈ 1.96
let x = normal_quantile(0.975);
```

### Génération de variables normales (Box-Muller)

```rust
use embedded_laws_f32::box_muller;

// u1, u2 : deux échantillons uniformes sur (0, 1), ex. venant d'un RNG matériel
let (z1, z2) = box_muller(0.42, 0.13);
```

### Densité exponentielle

```rust
use embedded_laws_f32::exponential_pdf;

// Densité en x = 0.5 pour un taux (lambda) de 2.0
let p = exponential_pdf(0.5, 2.0);
```

## no_std

Ce crate est `#![no_std]` et ne fait aucune allocation. Il s'intègre
directement dans un firmware `no_std` (ex. Embassy sur ESP32-C3) sans
configuration supplémentaire.

## Licence

GPL-2.0-or-later

## Copyright (C) 2026 Jorge Andre Castro