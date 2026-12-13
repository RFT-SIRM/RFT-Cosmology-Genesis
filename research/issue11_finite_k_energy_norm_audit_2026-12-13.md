# Finite-k transverse-mode energy and canonical transfer audit

**Date:** 2026-12-13
**Scope:** classical isolated entropy-mode equation on the straight `theta = pi` background.

## Energy norm

The quadratic physical energy density of the canonical entropy oscillator is

`E_s = 1/2 * H^2 * (Q_{s,N}^2 + W^2 Q_s^2)`,

where

`W^2 = k^2/(a^2 H^2) + m_s^2/H^2`.

For the transfer matrix `T_Q` in the standard initial coordinates `(Q_s, Q_{s,N})`,
the maximum square-root energy-density gain is

`G_E = (H/H0) * sigma_max(D(N) T_Q D(0)^(-1))`,

`D(N) = diag(W(N), 1)`.

This is an instantaneous classical energy-density norm. It is not a quantum-vacuum
normalization and is not an asymptotic stability theorem.

## Resolution and cross-checks

- Coupling/K trajectories: 20.
- Samples per trajectory: 3201.
- Total energy-profile samples: 64020.
- Maximum relative discrepancy against the archived k=0 energy audit: `2.829382e-15`.

The archived k=0 endpoint values for `g4=1e-8` and `g4=1e-7` are reproduced
as an independent normalization check.

## Finite-k results

| g4 | K_end | max energy gain | N at max | max after N=0.05 | final energy gain |
|---:|---:|---:|---:|---:|---:|
| `1.0e-12` | `0` | 1.00000000e+00 | 0.000000 | 9.04906283e-01 | 1.12389909e-04 |
| `1.0e-12` | `0.1` | 1.00000000e+00 | 0.000000 | 9.04906692e-01 | 1.14555460e-04 |
| `1.0e-12` | `1` | 1.00000000e+00 | 0.000000 | 9.04947157e-01 | 2.25020585e-04 |
| `1.0e-12` | `10` | 1.00000000e+00 | 0.000000 | 9.08657166e-01 | 3.05046714e-04 |
| `1.0e-10` | `0` | 1.00000000e+00 | 0.000000 | 9.04890043e-01 | 1.12369539e-04 |
| `1.0e-10` | `0.1` | 1.00000000e+00 | 0.000000 | 9.04890452e-01 | 1.14534705e-04 |
| `1.0e-10` | `1` | 1.00000000e+00 | 0.000000 | 9.04930916e-01 | 2.24980198e-04 |
| `1.0e-10` | `10` | 1.00000000e+00 | 0.000000 | 9.08640958e-01 | 3.04995319e-04 |
| `1.0e-08` | `0` | 1.00000000e+00 | 0.000000 | 8.71284966e-01 | 5.76161371e-05 |
| `1.0e-08` | `0.1` | 1.00000000e+00 | 0.000000 | 8.71285114e-01 | 5.87535880e-05 |
| `1.0e-08` | `1` | 1.00000000e+00 | 0.000000 | 8.71299743e-01 | 1.16741868e-04 |
| `1.0e-08` | `10` | 1.00000000e+00 | 0.000000 | 8.72735702e-01 | 1.58198044e-04 |
| `1.0e-07` | `0` | 1.00000000e+00 | 0.000000 | 8.62532756e-01 | 1.91596961e-05 |
| `1.0e-07` | `0.1` | 1.00000000e+00 | 0.000000 | 8.62532758e-01 | 1.95654992e-05 |
| `1.0e-07` | `1` | 1.00000000e+00 | 0.000000 | 8.62532959e-01 | 4.02097926e-05 |
| `1.0e-07` | `10` | 1.00000000e+00 | 0.000000 | 8.62552990e-01 | 5.17463354e-05 |
| `1.0e-06` | `0` | 1.00000000e+00 | 0.000000 | 8.60539477e-01 | 5.84851439e-06 |
| `1.0e-06` | `0.1` | 1.00000000e+00 | 0.000000 | 8.60539477e-01 | 5.97744163e-06 |
| `1.0e-06` | `1` | 1.00000000e+00 | 0.000000 | 8.60539478e-01 | 1.25530209e-05 |
| `1.0e-06` | `10` | 1.00000000e+00 | 0.000000 | 8.60539602e-01 | 1.61937412e-05 |

## Canonical variable

The frictionless variable `v = a^(3/2) Q_s` obeys

`v_ddot + Omega_v^2 v = 0`,

with

`Omega_v^2/H^2 = W^2 - 9/4 + 3 epsilon_H/2`.

The transfer matrix in `(v, v_dot/H0)` is checked to have determinant one.
This verifies preservation of the canonical two-dimensional symplectic area.
Its singular values describe squeezing in the stated fixed reference scaling.

| g4 | K_end | min Omega_v^2/H^2 | fraction of samples with Omega_v^2 < 0 | max canonical squeeze |
|---:|---:|---:|---:|---:|
| `1.0e-12` | `0` | 9.58995004e-01 | 0.000000 | 4.15654944e+02 |
| `1.0e-12` | `0.1` | 9.59019161e-01 | 0.000000 | 4.14902948e+02 |
| `1.0e-12` | `1` | 9.61177144e-01 | 0.000000 | 3.44173681e+02 |
| `1.0e-12` | `10` | 9.87537716e-01 | 0.000000 | 5.23090870e+01 |
| `1.0e-10` | `0` | 9.58995583e-01 | 0.000000 | 4.15656908e+02 |
| `1.0e-10` | `0.1` | 9.59019741e-01 | 0.000000 | 4.14904909e+02 |
| `1.0e-10` | `1` | 9.61178244e-01 | 0.000000 | 3.44175345e+02 |
| `1.0e-10` | `10` | 9.87623348e-01 | 0.000000 | 5.23093221e+01 |
| `1.0e-08` | `0` | 9.60973101e-01 | 0.000000 | 4.39826907e+02 |
| `1.0e-08` | `0.1` | 9.61011532e-01 | 0.000000 | 4.39034589e+02 |
| `1.0e-08` | `1` | 9.64568327e-01 | 0.000000 | 3.64496671e+02 |
| `1.0e-08` | `10` | 1.12750957e+00 | 0.000000 | 5.52592988e+01 |
| `1.0e-07` | `0` | 9.66854408e-01 | 0.000000 | 1.06879827e+03 |
| `1.0e-07` | `0.1` | 9.66944593e-01 | 0.000000 | 1.06688657e+03 |
| `1.0e-07` | `1` | 9.75262429e-01 | 0.000000 | 8.86962748e+02 |
| `1.0e-07` | `10` | 1.44231819e+00 | 0.000000 | 1.34135145e+02 |
| `1.0e-06` | `0` | 9.68124376e-01 | 0.000000 | 2.04085061e+03 |
| `1.0e-06` | `0.1` | 9.72307501e-01 | 0.000000 | 2.03727896e+03 |
| `1.0e-06` | `1` | 9.89009051e-01 | 0.000000 | 1.70077347e+03 |
| `1.0e-06` | `10` | 2.00045736e+00 | 0.000000 | 2.61905470e+02 |

## Limits

This calculation uses the already derived linear entropy-mode equation and the
prescribed `r=0.005` background. It does not include metric/adiabatic/radiation
perturbation coupling, higher KK fluctuations, a quantum initial state, or a
Boltzmann/CMB calculation. A negative `Omega_v^2` after removal of friction is
not, by itself, a tachyonic instability of the original damped equation.

The finite grid and finite integration interval do not establish global or
asymptotic stability.

## Artifacts

- `research/radion_wilson_finite_k_transverse_2026-12-13.py`
- `research/radion_wilson_finite_k_energy_norm_audit_2026-12-13.py`
- `research/data/radion_wilson_finite_k_transverse_profile_2026-12-13.csv`
- `research/data/radion_wilson_finite_k_energy_norm_summary_2026-12-13.csv`
- `research/data/radion_wilson_finite_k_energy_norm_profile_2026-12-13.csv`
