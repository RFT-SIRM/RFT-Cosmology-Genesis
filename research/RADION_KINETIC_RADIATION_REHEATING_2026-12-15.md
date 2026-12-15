# Conditional radion-kination BBN consistency diagnostic

**Date:** 2026-12-15  
**Status:** conditional 4D Einstein-frame zero-mode calculation. The radiation-production efficiency is assumed, not derived. This is not a complete reheating model or a no-go theorem for the full 5D theory.

## Question and assumptions

Test whether a small initial radiation seed can make the radion-kination solution radiation-dominated by the BBN reference epoch.

The initial seed is parameterized as
\[
\rho_{r,i}=C_{\rm grav}\,g_{*,i}H_i^4,\qquad
C_{\rm grav}=10^{-2},\qquad g_{*,i}=g_{*s,i}=106.75.
\]
The coefficient \(C_{\rm grav}\) is an explicit phenomenological input. This repository calculation does not derive it from a quantum transition or particle-production calculation.

The background uses the existing radion potential with \(r=0.005\), the H4-accuracy threshold \(x_i=5.996162523\), \(m_\psi=10^{10}\) GeV, and \(L=3.0\times10^{-17}\) GeV\(^{-1}\). The scan parameter is
\[
\eta=\frac{H_i}{m_{{\rm KK},1,i}}\in\{0.10,0.20,0.30,0.35,0.50,0.75,1.00\}.
\]
The endpoint \(\eta=1\) is the edge of the zero-mode regime, not a parametrically controlled 4D limit.

## Einstein-frame KK normalization

The 5D metric in the source model is
\[
d\hat{s}^2=\Phi^{-1/3}g_{\mu\nu}dx^\mu dx^\nu
+\Phi^{2/3}(dy+A_\mu dx^\mu)^2,\qquad y\sim y+L.
\]
Here \(L\) is the coordinate circumference and \(L_{\rm phys}=L\Phi^{1/3}\) is the proper circumference.

The KK momentum term in the 4D Einstein-frame spectrum is
\[
\frac{(2\pi n+q\theta)^2}{\Phi L^2}.
\]
Therefore the first massless KK gap is
\[
m_{{\rm KK},1}=\frac{2\pi}{L\sqrt{\Phi}}
=\frac{2\pi}{L(\Phi^{1/3})^{3/2}}.
\]
This is not \(2\pi/L_{\rm phys}\). The latter is the inverse proper circumference scale. The script keeps both quantities separate. The KK expression follows the spectrum in Abe, Inami, Kawamura and Koyama, *PTEP* 2014, 073B04, especially Eq. (7): [DOI 10.1093/ptep/ptu097](https://doi.org/10.1093/ptep/ptu097).

## Evolution and BBN test

The calculation evolves the radion plus a seed radiation component in e-fold time \(N=\ln a\). To preserve an initial radiation fraction as small as \(10^{-25}\), it evolves \(\Omega_r,\ln x,\ln H\), reconstructing
\[
Z=\frac{V(x)}{3M_4^2H^2},\qquad
X=\sqrt{1-\Omega_r-Z},\qquad
\epsilon_H=3X^2+2\Omega_r,
\]
with
\[
\Omega_r'=\Omega_r(-4+2\epsilon_H),\qquad
(\ln x)'=2X,\qquad
(\ln H)'=-\epsilon_H.
\]
The ODE uses constant \(g_*=106.75\) during the integration. The BBN slice is located using entropy conservation,
\[
T a g_{*s}^{1/3}=\mathrm{constant},
\]
and the radiation density is post-corrected to \(g_*=g_{*s}=10.75\):
\[
\rho_{r,\mathrm{BBN}}
=\rho_{r,i}e^{-4N_{\mathrm{BBN}}}
\frac{g_{*,\mathrm{BBN}}}{g_{*,i}}
\left(\frac{g_{*s,i}}{g_{*s,\mathrm{BBN}}}\right)^{4/3}.
\]
The code checks that this corrected density agrees with \(\pi^2g_{*,\mathrm{BBN}}T_{\mathrm{BBN}}^4/30\). Since the radiation fraction is very small in all scanned cases, the fixed-\(g_*\) approximation to \(H\) does not materially alter the conclusion at this diagnostic epoch. It is not a substitute for a full variable-\(g_*(T)\), coupled thermal-history calculation.

The reference temperature is \(T_{\mathrm{BBN}}=5.96\) MeV. A joint BBN/CMB/large-scale-structure analysis reports a 95% CL lower bound \(T_{\rm RH}>5.96\) MeV; see Barbieri et al., *Phys. Rev. Lett.* 135, 181003 (2025): [DOI 10.1103/j5rj-dz1k](https://doi.org/10.1103/j5rj-dz1k). This comparison is used only as a reference epoch for testing whether the assumed radiation component has become dynamically important. The present diagnostic is not a reheating-temperature likelihood or a full light-element abundance calculation.

### Results

| \(\eta=H_i/m_{{\rm KK},1,i}\) | \(\Omega_r\) at 5.96 MeV | \(H/H_{\rm rad}\) at 5.96 MeV | \(\Delta\chi/M_4\) by BBN | \(m_{{\rm KK},1}\) at BBN (eV) |
|---:|---:|---:|---:|---:|
| 0.10 | \(8.83\times10^{-12}\) | \(3.37\times10^5\) | 42.57 | \(5.33\times10^{-8}\) |
| 0.20 | \(1.41\times10^{-10}\) | \(8.41\times10^4\) | 44.27 | \(6.66\times10^{-9}\) |
| 0.30 | \(7.15\times10^{-10}\) | \(3.74\times10^4\) | 45.26 | \(1.97\times10^{-9}\) |
| 0.35 | \(1.32\times10^{-9}\) | \(2.75\times10^4\) | 45.64 | \(1.24\times10^{-9}\) |
| 0.50 | \(5.52\times10^{-9}\) | \(1.35\times10^4\) | 46.51 | \(4.26\times10^{-10}\) |
| 0.75 | \(2.79\times10^{-8}\) | \(5.98\times10^3\) | 47.51 | \(1.26\times10^{-10}\) |
| 1.00 | \(8.83\times10^{-8}\) | \(3.37\times10^3\) | 48.21 | \(5.33\times10^{-11}\) |

At the illustrative \(\eta=0.35\), the BBN radiation fraction is only \(1.32\times10^{-9}\), while the Hubble rate is about \(2.75\times10^4\) times the standard radiation-dominated value at the same temperature. Even at the boundary value \(\eta=1\), the radiation fraction is below \(10^{-7}\) and the expansion rate remains over \(3\times10^3\) times the radiation-dominated value.

Thus, for the stated seed coefficient and every scanned initial Hubble scale at or below the first Einstein-frame KK gap, the 4D zero-mode kination ansatz does not produce radiation domination by the BBN reference epoch.

## What this result does and does not say

This is a conditional negative result for the specified zero-mode ansatz. It depends on the assumed seed \(C_{\rm grav}=10^{-2}\), the chosen radion potential and initial slice, and the fixed-\(g_*\) evolution with entropy correction at the BBN slice. It does not rule out:
- a different, explicitly derived radiation-production mechanism;
- a transition with larger or differently distributed particle production;
- a full 5D evolution in which KK modes are populated and backreact;
- additional fields or interactions absent from the current zero-mode model.

The KK tower is a central limitation. At BBN, the temperature is between \(10^{14}\) and \(10^{17}\) times the first Einstein-frame KK gap in the scan. Whether these modes actually thermalize depends on their couplings and production history, which are not computed here. Their energy density, entropy and backreaction could invalidate the zero-mode truncation.

The canonical radion excursion by the BBN slice is about \(43\)–\(48\,M_4\). Control of the compactification and quantum-gravity corrections over this trans-Planckian range has not been established. The calculation also omits radion stabilization, the late-time vacuum-energy sector, perturbation spectra, entropy transfer into the visible sector, and a full BBN abundance calculation.

## Numerical checks

The script checks:
- the canonical radion equation against a finite-difference derivative of the reconstructed \(X(N)\);
- the integrated \(x(N)\) and \(H(N)\) equations independently;
- radiation continuity along the ODE trajectory;
- agreement of the entropy-corrected BBN radiation density with the thermal density at 5.96 MeV.

These are checks of the stated conditional 4D system, not validations of the assumed gravitational-production coefficient or the full 5D theory.

## Reproduction

From the repository root:

    python research/radion_kinetic_radiation_reheating_2026-12-15.py

The script writes:

    research/data/radion_kinetic_radiation_reheating_2026-12-15.csv
