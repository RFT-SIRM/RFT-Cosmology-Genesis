# Corrected vector zero-mode spectrum and energy budget

**Date:** 2026-12-13  
**Background:** radion FRW tracker, r=0.005, theta=pi.  
**Scope:** independent 5D U(1) gauge zero mode as a test field, not a full semiclassical Einstein-Maxwell solution.

## 1. Correction to the first calculation

The first PR #16 integration used an incorrect chain rule. For s=k eta and K=k/(aH), the correct system is

\[
dN/ds=1/K,\qquad dK/ds=\epsilon_H-1.
\]

The previous occupation numbers are superseded. The canonical mode obeys the conventionally normalized Wronskian i(v* v_s-v v_s*)=1; the stored real diagnostic -Im(v* v_s) is therefore 1/2 (as shown in the CSV). Initial data use a second-order adiabatic WKB frequency; the energy counterterm is fourth adiabatic order.

## 2. Background pump

The reproduced tracker spans x=5.9961625230 to 103.8331750572 and N=4.26995222825. It gives epsilon_H in [1.99908419, 2.00471253] and I''/[I(aH)^2] in [-0.23171042, -0.21929233]. The pump is negative throughout, so there is no tachyonic interval.

## 3. Corrected spectrum

| K0 | Final K | Initial WKB2 adiabaticity | |beta|^2 |
|---:|---:|---:|---:|
| 0.5 | 35.99055 | 4.3025 | 8.9984e-1 |
| 0.75 | 53.98583 | 8.1341e-1 | 5.9006e-2 |
| 1.0 | 71.98110 | 2.1269e-1 | 6.6046e-3 |
| 1.25 | 89.97638 | 5.9232e-2 | 1.0284e-3 |
| 1.5 | 107.97166 | 1.2765e-2 | 2.0301e-4 |
| 2.0 | 143.96221 | 6.5114e-3 | 1.3222e-5 |
| 3.0 | 215.94331 | 5.2263e-3 | 2.0954e-7 |
| 5.0 | 359.90552 | 1.5693e-3 | 7.8727e-10 |
| 10.0 | 719.81105 | 2.2176e-4 | 2.6872e-13 |
| 20.0 | 1439.62210 | 2.8550e-5 | 7.3080e-17 |
| 30.0 | 2159.43314 | 8.5053e-6 | 5.7573e-19 |

The full 27-point table is in the mode CSV. K0<=1 is not an adiabatic initial state; those rows expose initial-state sensitivity and are not a prediction. For K0>=1.25, the upper-spectrum fit gives |beta|^2 proportional to K0^-11.9035. The fitted particle UV tail beyond K0=30 is 5.90e-14 in the dimensionless integral.

Tightening tolerances and halving the maximum step changes |beta|^2 by less than 1.6e-8 relative at K0=10 and less than 1.1e-11 at K0=1.25, 1.5 and 3. The conventional Wronskian i(v* v_s-v v_s*) is conserved at 1 to within 4e-12; the CSV stores half this value, -Im(v* v_s)=1/2.

## 4. Produced-particle energy

For two transverse polarizations,

\[
\rho_{A,\mathrm{particles}}(N_f)
=\frac{H_0^4e^{-4N_f}}{\pi^2}
\int d\ln K_0\,K_0^4|\beta_{K_0}|^2.
\]

| Lower K0 | Integral | rho_A [GeV^4] | rho_A/rho_total |
|---:|---:|---:|---:|
| 0.5 | 1.91734e-2 | 1.00944e-38 | 1.28990e-54 |
| 0.75 | 4.87452e-3 | 2.56634e-39 | 3.27938e-55 |
| 1.0 | 1.45458e-3 | 7.65811e-40 | 9.78584e-56 |
| 1.25 | 4.90833e-4 | 2.58414e-40 | 3.30212e-56 |
| 1.5 | 1.85765e-4 | 9.78014e-41 | 1.24975e-56 |
| 2.0 | 2.92104e-5 | 1.53787e-41 | 1.96516e-57 |

The adiabatic-band result K0>=1.25 is 3.94e-56 of the prescribed radiation density. It cannot source that radiation bath in this scenario.

## 5. Fourth-order adiabatic energy subtraction

The dimensionless mode energy is

\[
\mathcal E_k=|v_{k,s}-(X/K)v_k|^2+|v_k|^2.
\]

Its fourth-order adiabatic vacuum expansion is

\[
\mathcal E_k^{(0-4)}
=1+\frac{X^2}{2K^2}
+\frac{3X^4-2X[A_N+(1-\epsilon_H)A]+A^2}{8K^4},
\quad A=X_N+(1-\epsilon_H)X.
\]

On the resolved band 1.25<=K0<=9.94934, the integral of K0^4 times the subtracted mode energy over d ln K0 is 8.69201e-4. Including two polarizations gives rho_sub,band=2.28809e-40 GeV^4, or 3.49e-56 of the prescribed radiation density.

This is a partial-band, scheme-dependent diagnostic, not a complete renormalized stress tensor. The UV vacuum-polarization tail, finite local gravitational counterterms and renormalization conditions have not been fixed.

## 6. Backreaction and conclusion

The produced-particle component in the adiabatic band has rho_A/rho_background about 3.30e-56. Its contribution to H and the radion source is negligible on this background. No self-consistent backreacted solution is claimed.

At the initial endpoint K_thermal=T_rad/H=2.4486e12. Extrapolating the fitted particle tail gives log10(|beta|^2) about -148; this is only an asymptotic diagnostic, not a direct integration.

The radion produces a nonzero spectrum, but its energy is negligibly small relative to the externally prescribed radiation. It cannot replace the radiation sector on this tracker interval. A complete calculation still needs a pre-tracker state, UV completion, fixed renormalization conditions, the relevant KK tower, and a semiclassical solution with the renormalized stress tensor. Issue #11 remains open.

## Reproduction

Run from the repository root:

python research/radion_vector_zero_mode_production_2026-12-13.py

Outputs:
- research/data/radion_vector_zero_mode_production_2026-12-13.csv
- research/data/radion_vector_zero_mode_energy_budget_2026-12-13.csv
