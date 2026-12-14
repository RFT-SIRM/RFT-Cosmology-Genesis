# Corrected vector zero-mode spectrum and energy budget

**Date:** 2026-12-13  
**Background:** radion FRW tracker, \(r=0.005,\theta=\pi\).  
**Scope:** independent five-dimensional U(1) gauge zero mode as a test field, not a full semiclassical Einstein-Maxwell solution.

## 1. Correction to the preliminary calculation

The first integration used an incorrect chain rule. For \(s=k\eta\) and \(K=k/(aH)\), the correct system is
\[
\frac{dN}{ds}=\frac1K,\qquad
\frac{dK}{ds}=\epsilon_H-1.
\]
The preliminary occupation numbers are superseded by the corrected integration.

The initial state uses a **second-order adiabatic WKB frequency**,
\[
W=\omega-\frac{\omega_{ss}}{4\omega^2}
+\frac{3\omega_s^2}{8\omega^3}.
\]
The energy counterterm is the separate **fourth-order adiabatic subtraction**. These are different adiabatic orders. The code stores \(-\operatorname{Im}(v^*v_s)=1/2\); the conventionally normalized Wronskian \(i(v^*v_s-vv_s^*)\) is therefore unity.

## 2. Background pump

The reproduced tracker spans \(x=5.9961625230\) to \(103.8331750572\), with \(N_{\rm end}=4.26995222825\). It gives
\[
1.99908419\leq\epsilon_H\leq2.00471253,
\qquad
-0.23171042\leq\frac{I''}{I(aH)^2}\leq-0.21929233.
\]
The pump is negative throughout, so no tachyonic interval occurs on this finite background.

## 3. Corrected spectrum

The table below uses actual sample points from the committed 27-row CSV. The column is WKB2 adiabaticity, not WKB4 adiabaticity.

| \(K_0\) | Final \(K\) | Initial WKB2 adiabaticity | \(|\beta|^2\) |
|---:|---:|---:|---:|
| 0.500000 | 35.99055 | 4.30249 | \(8.99838\times10^{-1}\) |
| 0.750000 | 53.98583 | 0.813407 | \(5.90056\times10^{-2}\) |
| 1.000000 | 71.98110 | 0.212695 | \(6.60455\times10^{-3}\) |
| 1.250000 | 89.97638 | 0.0592323 | \(1.02843\times10^{-3}\) |
| 1.500000 | 107.97166 | 0.0127653 | \(2.03005\times10^{-4}\) |
| 2.056088 | 147.99952 | 0.00688156 | \(1.00671\times10^{-5}\) |
| 2.818334 | 202.86673 | 0.00583218 | \(4.044997\times10^{-7}\) |
| 3.299648 | 237.51229 | 0.00432279 | \(7.60037\times10^{-8}\) |
| 5.295334 | 381.16400 | 0.00134537 | \(4.12443\times10^{-10}\) |
| 9.949343 | 716.16472 | 0.000225071 | \(2.85211\times10^{-13}\) |
| 18.693708 | 1345.59379 | 0.0000349186 | \(1.63451\times10^{-16}\) |
| 30.000000 | 2159.43314 | 0.00000850529 | \(5.75735\times10^{-19}\) |

The \(K_0\leq1\) rows are non-adiabatic initial-state diagnostics, not predictions. The working adiabatic band begins at \(K_0=1.25\). For \(K_0\geq1.25\), the fit to the upper end of the spectrum gives \(|\beta|^2\propto K_0^{-11.903452}\); the fitted particle tail beyond \(K_0=30\) contributes \(5.90053\times10^{-14}\) to the dimensionless integral.

The committed script checks the independent background evolution of \(K\) and the canonical Wronskian at every grid point. A separate vector-mode tolerance-sweep table is not currently emitted by the script.

## 4. Produced-particle energy

For two transverse polarizations,
\[
\rho_{A,\mathrm{particles}}(N_f)
=\frac{H_0^4e^{-4N_f}}{\pi^2}
\int d\ln K_0\,K_0^4|\beta_{K_0}|^2.
\]

The energy integrals use the actual sampled spectrum and the fitted UV tail:

| Lower \(K_0\) cutoff | Dimensionless integral | \(\rho_A\,[{\rm GeV}^4]\) | \(\rho_A/\rho_{\rm total}\) | \(\rho_A/\rho_{\rm prescribed\ radiation}\) |
|---:|---:|---:|---:|---:|
| 0.50 | \(1.9173366\times10^{-2}\) | \(1.0094407\times10^{-38}\) | \(1.2899044\times10^{-54}\) | \(1.5388014\times10^{-54}\) |
| 0.75 | \(4.8745232\times10^{-3}\) | \(2.5663423\times10^{-39}\) | \(3.2793768\times10^{-55}\) | \(3.9121576\times10^{-55}\) |
| 1.00 | \(1.4545850\times10^{-3}\) | \(7.6581090\times10^{-40}\) | \(9.7858438\times10^{-56}\) | \(1.1674097\times10^{-55}\) |
| 1.25 | \(4.9083321\times10^{-4}\) | \(2.5841420\times10^{-40}\) | \(3.3021220\times10^{-56}\) | \(3.9392917\times10^{-56}\) |
| 1.50 | \(1.8576453\times10^{-4}\) | \(9.7801437\times10^{-41}\) | \(1.2497466\times10^{-56}\) | \(1.4908948\times10^{-56}\) |
| 2.00 | \(2.9210437\times10^{-5}\) | \(1.5378731\times10^{-41}\) | \(1.9651569\times10^{-57}\) | \(2.3443489\times10^{-57}\) |

The adiabatic-band particle component \(K_0\geq1.25\) is \(3.93929\times10^{-56}\) of the prescribed radiation density. It cannot source that radiation bath in this scenario.

## 5. Fourth-order adiabatic-subtracted partial band

The dimensionless mode energy is
\[
\mathcal E_k=
\left|v_{k,s}-\frac{X}{K}v_k\right|^2+|v_k|^2.
\]
With \(A=X_N+(1-\epsilon_H)X\), the fourth-order adiabatic subtraction used by the code is
\[
\mathcal E_k^{(0-4)}
=1+\frac{X^2}{2K^2}
+\frac{3X^4-2X[A_N+(1-\epsilon_H)A]+A^2}{8K^4}.
\]

On the resolved band \(1.25\leq K_0\leq9.949343\), the integral of \(K_0^4\) times the subtracted mode energy over \(d\ln K_0\) is \(8.6920090\times10^{-4}\). Including two polarizations gives
\[
\rho_{\rm sub,band}=2.2880874\times10^{-40}\ {\rm GeV}^4,
\qquad
\frac{\rho_{\rm sub,band}}{\rho_{\rm prescribed\ radiation}}
=3.4879831\times10^{-56}.
\]
This is a scheme-dependent partial-band diagnostic, not a complete renormalized stress tensor. The UV vacuum-polarization tail, finite local gravitational counterterms, and renormalization conditions have not been fixed.

## 6. Backreaction and interpretation

For the working adiabatic band, the produced-particle component is negligible compared with the prescribed background. No self-consistent backreacted solution is claimed.

At the initial endpoint \(K_{\rm thermal}=T_{\rm rad}/H=2.4486\times10^{12}\). Extrapolating the fitted particle tail gives \(\log_{10}|\beta|^2\) of roughly \(-148\). This is only an extrapolation, not a direct integration at the thermal scale and not a determination of the occupation inherited from a pre-tracker state.

A complete calculation still requires a specified pre-tracker state, UV completion, renormalization conditions and counterterms, the relevant KK tower, and a semiclassical solution with the renormalized stress tensor. The result does not derive the radiation sector required by Issue #11.

## Reproduction

Run from the repository root:
python research/radion_vector_zero_mode_production_2026-12-13.py

Outputs:
- research/data/radion_vector_zero_mode_production_2026-12-13.csv
- research/data/radion_vector_zero_mode_energy_budget_2026-12-13.csv
