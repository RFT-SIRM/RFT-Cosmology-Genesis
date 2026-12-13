# Finite-k radion–Wilson transverse perturbation results

**Date:** 2026-12-13
**Branch:** `research/issue11-finite-k-perturbations-20261213`
**Status:** reproducible numerical research result; local verification passed.

## Scope

Linear angular and entropy perturbations on the straight `theta = pi` background. The background uses `r = 0.005`, with `x` from 5.996162523 to 103.833175057 and `N` from 0 to 4.269952228. The Hubble scale runs from `1.079784867e-7 GeV` to `2.097500327e-11 GeV`.

The grid contains five couplings and four final `K = k/(aH)` targets, for 20 integrations and 801 output samples per integration.

The angular equation uses friction `3 - 4X - epsilon_H` and frequency `K^2 + (g4*A)^2`. The entropy equation uses friction `3 - epsilon_H` and frequency `K^2 + (g4*A)^2 + geometry_term`.

## Initial-basis correction

The two integrated entropy solutions initially have fundamental matrix

`B0 = [[1, 0], [-2*X0, 1]]`

in units of the initial amplitude. The transfer matrix is converted to the standard initial coordinate basis `(Q_s, dQ_s/dN)` by right multiplication by `B0^{-1} = [[1, 0], [2*X0, 1]]`. The reported singular values therefore refer to this explicitly defined Euclidean coordinate norm, not to a quantum-vacuum or energy normalization.

## Numerical verification

- Trajectories: 20.
- Profile samples: 16020.
- Maximum `k=0` reference residual: `0.000000000000e+00`.
- Maximum `Q_s = f_theta * delta_theta` identity residual: `1.683610482621e-12`.
- Maximum `K_end=10` refinement residual: `2.374751042050e-11`.
- Maximum Wronskian–Liouville relative residual in summary: `1.503037957576e-10`.
- Maximum Wronskian–Liouville relative residual over all profile samples: `1.503037957576e-10`.

The refined `K_end=10` calculation halves the maximum step and tightens both solver tolerances by a factor of ten. All listed residuals satisfy the `2e-6` acceptance threshold.

The determinant is checked against

`det(T(N)) = exp(-integral[(3 - epsilon_H) dN])`.

The measured final determinant is approximately `0.0140729495` for all 20 trajectories and agrees with the independently evaluated Liouville factor.

## Final-time singular values

Each table cell contains `sigma_max / sigma_min` in the standard initial coordinate basis.

| g4 | K=0 | K=0.1 | K=1 | K=10 |
|---:|---:|---:|---:|---:|
| `1.0e-12` | 0.729733 / 0.0192851 | 0.729006 / 0.0193043 | 0.700452 / 0.0200912 | 0.714276 / 0.0197024 |
| `1.0e-10` | 0.729718 / 0.0192855 | 0.728991 / 0.0193047 | 0.700437 / 0.0200917 | 0.71426 / 0.0197028 |
| `1.0e-08` | 0.589428 / 0.0238756 | 0.588843 / 0.0238993 | 0.565987 / 0.0248645 | 0.577497 / 0.0243689 |
| `1.0e-07` | 1.85211 / 0.00759833 | 1.8501 / 0.0076066 | 1.7594 / 0.00799874 | 2.15791 / 0.00652158 |
| `1.0e-06` | 3.50589 / 0.00401409 | 3.50204 / 0.0040185 | 3.32585 / 0.00423139 | 4.32654 / 0.00325271 |

## Maximum sampled amplification over the interval

The following are maxima over the 801-point output grid, not certified continuous-time extrema.

| g4 | K=0 | K=0.1 | K=1 | K=10 |
|---:|---:|---:|---:|---:|
| `1.0e-12` | 1.11649 at N=1.348097 | 1.11649 at N=1.348097 | 1.11609 at N=1.342783 | 1.1604 at N=2.862510 |
| `1.0e-10` | 1.11648 at N=1.348097 | 1.11647 at N=1.348097 | 1.11607 at N=1.342783 | 1.16037 at N=2.862510 |
| `1.0e-08` | 1.00002 at N=0.021023 | 1.00002 at N=0.021023 | 1.00002 at N=0.021023 | 1.00003 at N=0.031535 |
| `1.0e-07` | 7.82249 at N=0.168161 | 7.82249 at N=0.168161 | 7.82251 at N=0.168161 | 7.82393 at N=0.168161 |
| `1.0e-06` | 90.5248 at N=0.015767 | 90.5248 at N=0.015767 | 90.5248 at N=0.015767 | 90.5249 at N=0.015767 |

## Interpretation and limitations

The finite-time transfer is anisotropic: the two singular values can differ substantially while their product follows the Liouville determinant. Some trajectories show pronounced intermediate amplification in the chosen `(Q_s, Q_{s,N})` Euclidean norm, even where the final-time `sigma_max` is below or above one.

This is not by itself a demonstration of physical instability. The coordinate norm is not a frequency-weighted oscillator energy, and this calculation does not impose quantum-vacuum normalization.

Not included: metric perturbations, adiabatic-mode coupling, radiation perturbations, coupled full cosmological perturbation evolution, or a Boltzmann/CMB calculation.

The result is restricted to the specified straight-background model, finite coupling grid, finite `K` grid, and finite integration interval. It does not establish global or asymptotic stability.

## Artifacts

- `research/radion_wilson_finite_k_transverse_2026-12-13.py`
- `research/data/radion_wilson_finite_k_transverse_summary_2026-12-13.csv`
- `research/data/radion_wilson_finite_k_transverse_profile_2026-12-13.csv`
- `research/issue11_finite_k_transverse_results_2026-12-13.md`

No observational or full-cosmology claim is made.
