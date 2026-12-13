# Radion-driven production of the five-dimensional U(1) gauge zero mode

**Date:** 2026-12-13  
**Status:** test-field calculation on the existing prescribed-radiation FRW background; not a derivation of the cosmological radiation bath.

## 1. Reduction and mode equation

The five-dimensional action contains an independent canonical U(1) gauge field \(\mathcal A_M\) with kinetic term \(-\mathcal F_{MN}\mathcal F^{MN}/4\). This field is distinct from the metric Kaluza–Klein graviphoton appearing in the metric ansatz below, which is set to zero in the background reduction. For the Einstein-frame metric
\[
d\hat s^2=\Phi^{-1/3}g_{\mu\nu}dx^\mu dx^\nu+\Phi^{2/3}(dy+A_\mu dx^\mu)^2,
\]
the four-dimensional zero-mode term is
\[
S_4\supset-\frac14\int d^4x\sqrt{-g}\,Z(\chi)F_{\mu\nu}F^{\mu\nu},
\qquad Z=\Phi^{1/3}.
\]
Since x is proportional to Phi^(1/3), Z is proportional to x. The canonical conformal-time mode v_k=I A_k, I=sqrt(Z) proportional to sqrt(x), obeys
\[
v_k''+\left(k^2-\frac{I''}{I}\right)v_k=0.
\]
This is the four-dimensional vector zero mode, not the Wilson-line scalar A_5. It has two transverse polarizations.

## 2. Background and pump field

The calculation uses the existing r=0.005, theta=pi FRW tracker interval: x=5.9961625230 to x=103.8331750572, lasting N=4.2699522276 e-folds. The background was independently integrated from the repository's potential series and tracker initial condition; the duration agrees with the reference CSV within 5e-5.

With X=dot(chi)/(sqrt(6) M4 H) and epsilon_H=-dot(H)/H^2, d ln(I)/dN=X, hence
\[
\frac{I''}{I(aH)^2}=X_N+(1-\epsilon_H)X+X^2.
\]
The numerical background gives epsilon_H in [1.99908419, 2.00471254] and
\[
-0.23171042\leq \frac{I''}{I(aH)^2}\leq -0.21929233.
\]
The pump term is negative throughout. Therefore k^2-I''/I remains positive for k^2>0: there is no tachyonic band on this interval.

## 3. Mode integration

Define K=k/(aH), s=k eta and omega^2=1-[I''/I]/k^2. The system integrated is
\[
dN/ds=1/K,\quad dK/ds=(\epsilon_H-1)K,\quad v_{ss}+\omega^2v=0.
\]
The initial state is the leading adiabatic WKB state, including the derivative of its amplitude. At the final endpoint, alpha and beta are projected onto the corresponding instantaneous frequency basis. The resulting |beta|^2 is a finite-time, endpoint-basis-dependent occupation diagnostic, not an asymptotic particle count.

| Initial K | Final K | Initial adiabaticity | |beta|^2 |
|---:|---:|---:|---:|
| 0.5 | 35.99055249 | 7.06492e-1 | 2.34743906e-2 |
| 0.75 | 53.98582873 | 3.30589e-1 | 4.10689967e-3 |
| 1 | 71.98110497 | 1.70294e-1 | 9.13601933e-4 |
| 1.5 | 107.97165746 | 5.92655e-2 | 8.15583538e-5 |
| 2 | 143.96220994 | 2.65661e-2 | 1.24742441e-5 |
| 3 | 215.94331491 | 8.23275e-3 | 7.42994657e-7 |
| 4 | 287.92441989 | 3.52931e-3 | 9.10877137e-8 |
| 5 | 359.90552486 | 1.82057e-3 | 1.71149823e-8 |
| 7.5 | 539.85828729 | 5.43448e-4 | 7.62425420e-10 |
| 10 | 719.81104972 | 2.29865e-4 | 8.05343002e-11 |
| 15 | 1079.71657457 | 6.82354e-5 | 3.27630665e-12 |
| 20 | 1439.62209943 | 2.88056e-5 | 3.33097023e-13 |
| 30 | 2159.43314915 | 8.53898e-6 | 1.31428580e-14 |

Production is rapidly suppressed as initial k/(aH) increases. The K0=0.5 and 0.75 rows have initial adiabaticity 0.706 and 0.331, respectively; their initial WKB vacuum prescription is not well controlled. Treat these two occupation values as exploratory finite-time diagnostics. From K0=1.5 onward the initial adiabaticity is below 0.06 and decreases monotonically across the grid.

## 4. Canonical normalization and convergence

The normalized Wronskian is conserved with absolute drift below 8.5e-13 in all four integrations. Tightening tolerances and halving the maximum step for K0=3 and K0=10 leaves |beta|^2 unchanged to the displayed precision:
- K0=3: 7.42994656624e-7 in both runs.
- K0=10: 8.05343002051e-11 versus 8.05343001039e-11.

## 5. Comparison with the prescribed thermal scale

The reference FRW CSV gives initial T_rad=2.64395864e5 GeV and H=1.07978487e-7 GeV, hence K_thermal=T_rad/H=2.44859760e12. At this scale the initial adiabaticity is approximately 3.85e-28. The highly oscillatory thermal-scale mode was not integrated; its local adiabaticity was evaluated directly. This does not determine its occupation number from an earlier pre-window state.

Over the interval, Z grows by 17.3166 and I=sqrt(Z) grows by 4.16132. A rolling gauge coupling alone does not establish a thermal photon bath.

## 6. Energy scale and limits

At the initial endpoint H^2/(3 M4^2)=6.55e-52. This is the scale H^4 relative to the background density 3 M4^2 H^2; it is not the computed vector energy fraction. A physical energy fraction requires a renormalized full-spectrum integral, a specified initial state, vacuum subtraction, and backreaction. None is claimed here.

This is a test-field calculation on a finite tracker interval with externally prescribed radiation. It covers the four-dimensional gauge zero mode, not higher KK vector modes. It does not calculate reheating, thermalization, the photon distribution, the CMB monopole, or prove that this mode replaces the external radiation fluid.

**Conclusion:** radion evolution induces a time-dependent gauge kinetic function. On this interval there is no tachyonic band, and finite-time production is strongly suppressed for high-frequency/subhorizon modes. This does not yet derive the radiation sector required by Issue #11.

## Reproduction

Run from the repository root:
python research/radion_vector_zero_mode_production_2026-12-13.py

The script writes research/data/radion_vector_zero_mode_production_2026-12-13.csv.
