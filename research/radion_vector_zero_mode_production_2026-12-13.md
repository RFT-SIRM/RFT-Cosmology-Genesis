# Radion-driven production of the five-dimensional U(1) gauge zero mode

**Date:** 2026-12-13  
**Status:** corrected finite-interval test-field calculation on the prescribed-radiation FRW background. It is not a derivation of the cosmological radiation bath.

## 1. Reduction and mode equation

The five-dimensional action contains an independent canonical U(1) gauge field with kinetic term \(-\mathcal F_{MN}\mathcal F^{MN}/4\). It is distinct from the metric Kaluza–Klein graviphoton.

For the Einstein-frame metric
\[
d\hat s^2=\Phi^{-1/3}g_{\mu\nu}dx^\mu dx^\nu+
\Phi^{2/3}(dy+A_\mu dx^\mu)^2,
\]
the four-dimensional gauge zero-mode term is
\[
S_4\supset-\frac14\int d^4x\sqrt{-g}\,
Z(\chi)F_{\mu\nu}F^{\mu\nu},
\qquad Z=\Phi^{1/3}.
\]
Since the existing radion coordinate \(x\) is proportional to \(\Phi^{1/3}\), \(Z\propto x\). With \(I=\sqrt Z\propto\sqrt x\), the canonical transverse mode \(v_k=I A_k\) obeys
\[
v_k''+\left(k^2-\frac{I''}{I}\right)v_k=0.
\]
There are two transverse polarizations. This is the independent gauge zero mode, not the metric KK graviphoton and not the Wilson-line scalar \(A_5\).

## 2. Background and pump field

The calculation uses the existing \(r=0.005,\theta=\pi\) radion FRW tracker interval:
\[
x: 5.9961625230\longrightarrow103.8331750572,
\qquad N_{\rm end}=4.26995222825.
\]
With \(X=\dot\chi/(\sqrt6 M_4H)\) and \(\epsilon_H=-\dot H/H^2\),
\[
\frac{I''}{I(aH)^2}=X_N+(1-\epsilon_H)X+X^2.
\]
The reproduced background gives
\[
1.99908419\leq\epsilon_H\leq2.00471253,
\qquad
-0.23171042\leq\frac{I''}{I(aH)^2}\leq-0.21929233.
\]
The pump is negative throughout the selected interval, so there is no tachyonic band for \(k^2>0\) on this background.

## 3. Corrected mode calculation

Use \(K=k/(aH)\), \(s=k\eta\), and
\[
\omega^2=1-\frac{I''/[I(aH)^2]}{K^2}.
\]
The integrated system is
\[
\frac{d\ln K}{dN}=\epsilon_H-1,\qquad
\frac{dN}{ds}=\frac1K,\qquad
\frac{dK}{ds}=\epsilon_H-1,\qquad
v_{k,ss}+\omega^2v_k=0.
\]
Initial data use a **second-order adiabatic WKB frequency**. The endpoint occupation \(|\beta_k|^2\) is a finite-time, endpoint-basis-dependent diagnostic, not an asymptotic particle count.

The corrected 27-point spectrum is in the mode CSV. Selected rows (all values are taken from that CSV):

| Initial \(K_0\) | Final \(K\) | Initial WKB2 adiabaticity | \(|\beta_k|^2\) |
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

The \(K_0\leq1\) initial states are not adiabatic and their occupations are exploratory. The working adiabatic band begins at \(K_0=1.25\). The canonical Wronskian diagnostic remains \(1/2\) to within \(2.0\times10^{-12}\) across the stored grid.

## 4. Energy result and limits

The reproduced particle-energy integral over the working band \(K_0\geq1.25\), including the fitted particle UV tail, gives
\[
\rho_{A,\mathrm{particles}}=2.58414\times10^{-40}\ {\rm GeV}^4,
\qquad
\frac{\rho_A}{\rho_{\rm prescribed\ radiation}}
=3.93929\times10^{-56}.
\]
The fourth-order adiabatic-subtracted result is reported separately as a scheme-dependent partial-band diagnostic. Neither result is a complete renormalized stress tensor.

The radion induces a time-dependent gauge kinetic function and a nonzero finite-time spectrum, but this zero-mode production is far too small to source the externally prescribed radiation bath on this interval. No backreacted solution, thermalization, CMB spectrum, or higher-KK contribution is claimed.

For the energy integral, subtraction formula, UV-tail estimate, and renormalization caveats, see:
research/radion_vector_zero_mode_energy_budget_2026-12-13.md

## Reproduction

From the repository root, run:
python research/radion_vector_zero_mode_production_2026-12-13.py

The script writes the 27-point mode CSV and the energy-budget CSV under research/data/.
