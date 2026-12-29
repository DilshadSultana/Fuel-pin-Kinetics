# Sensitivity summary

4000 Latin hypercube samples, seed 1. Input ranges are ILLUSTRATIVE (see inputs/parameters.yaml).

Standardized rank regression coefficients (SRRC). Size shows influence. The sign refers to the numerical value of the input,
so for `alpha_T` (a negative number) a positive SRRC means that a less negative coefficient raises the output.

## Centerline temperature at base q' (C)
5th / median / 95th percentile: 833.8 / 1004 / 1253  (rank-regression R^2 = 0.931)

| Input | SRRC |
|---|---:|
| `k_f` | -0.766 |
| `k_g` | -0.476 |
| `gap` | +0.345 |
| `h` | -0.025 |
| `k_c` | -0.020 |
| `Lambda` | +0.010 |
| `alpha_T` | -0.001 |
| `beta_scale` | +0.001 |

## Heat rate at centerline melting (kW/m)
5th / median / 95th percentile: 48.31 / 65.59 / 86.94  (rank-regression R^2 = 0.931)

| Input | SRRC |
|---|---:|
| `k_f` | +0.766 |
| `k_g` | +0.476 |
| `gap` | -0.345 |
| `h` | +0.025 |
| `k_c` | +0.020 |
| `Lambda` | -0.010 |
| `alpha_T` | +0.001 |
| `beta_scale` | -0.001 |

## Final relative power after +100 pcm
5th / median / 95th percentile: 1.048 / 1.082 / 1.151  (rank-regression R^2 = 0.952)

| Input | SRRC |
|---|---:|
| `alpha_T` | +0.795 |
| `k_g` | +0.376 |
| `k_f` | +0.306 |
| `gap` | -0.280 |
| `h` | +0.025 |
| `k_c` | +0.017 |
| `Lambda` | -0.003 |
| `beta_scale` | +0.001 |

## Centerline temperature after +100 pcm (C)
5th / median / 95th percentile: 893.5 / 1064 / 1316  (rank-regression R^2 = 0.930)

| Input | SRRC |
|---|---:|
| `k_f` | -0.776 |
| `k_g` | -0.454 |
| `gap` | +0.329 |
| `alpha_T` | +0.126 |
| `h` | -0.023 |
| `k_c` | -0.020 |
| `Lambda` | +0.010 |
| `beta_scale` | +0.003 |

## Stable period for +100 pcm (s)
5th / median / 95th percentile: 48.11 / 55.15 / 62.4  (rank-regression R^2 = 0.999)

| Input | SRRC |
|---|---:|
| `beta_scale` | +0.997 |
| `Lambda` | +0.067 |
| `k_g` | -0.001 |
| `k_c` | -0.001 |
| `alpha_T` | +0.001 |
| `k_f` | +0.001 |
| `gap` | -0.000 |
| `h` | +0.000 |
