# Covariant Wilson-line entropy-mass and mode-transfer calculation

**Date:** 2026-12-13  
**Background:** Einstein-frame radion FRW tracker at \(r=0.005,\theta=\pi\).  
**Field content:** two-scalar zero-mode model from the five-dimensional Einstein-Hilbert and U(1) reduction. Radiation remains the externally prescribed fluid used by the tracker.

## 1. Field-space geometry and entropy mass

The field-space metric is
\[
ds_{\rm fs}^2=d\chi^2+f(\chi)^2d\theta^2,\qquad
f(\chi)=\frac{1}{g'_4 L}\exp\!\left(-\frac{\beta\chi}{M_4}\right),
\qquad \beta=\sqrt{\frac23}.
\]
Its scalar curvature is
\[
R_{\rm fs}=-\frac{4}{3M_4^2}.
\]

On the radial \(\theta=\pi\) background the turn rate vanishes. The covariant entropy mass is
\[
m_s^2=V_{;ss}+\frac12R_{\rm fs}\dot\sigma^2
=\frac{V_{\theta\theta}}{f^2}
-\frac{\beta}{M_4}V_\chi
-\frac{\beta^2}{M_4^2}\dot\chi^2.
\]
Using \(X=\dot\chi/(\sqrt6M_4H)\), \(f^{-2}=g_4'^2x^2/M_{\rm ch}^2\), and \(V_\chi=\beta xV_x/M_4\),
\[
\frac{m_s^2}{H^2}
=g_4'^2\frac{x^2}{M_{\rm ch}^2}\frac{V_{\theta\theta}}{H^2}
-\frac{\beta V_\chi}{M_4H^2}
-4X^2.
\]
The three terms are, respectively, the angular potential curvature, the covariant-Hessian connection term, and the negative field-space-curvature contribution. The potential derivatives are evaluated using the same one-loop potential implementation as the reference FRW calculation.

The reproduced background interval is
\[
x:5.9961625230\longrightarrow103.8331750572,
\qquad N_{\rm end}=4.2699522276.
\]

## 2. Entropy mass scan

The six tested couplings are \(g'_4=10^{-12},10^{-10},10^{-8},
\sqrt{10^{-15}},10^{-7},10^{-6}\). The minimum sampled value of \(m_s^2/H^2\) is positive in every case:

| \(g'_4\) | Minimum \(m_s^2/H^2\) | \(N\) at minimum | Initial \(m_s^2/H^2\) | Final \(m_s^2/H^2\) |
|---:|---:|---:|---:|---:|
| \(10^{-12}\) | 0.20319051 | 1.2080 | 0.21823746 | 0.21105557 |
| \(10^{-10}\) | 0.20319133 | 1.2080 | 0.21832310 | 0.21105557 |
| \(10^{-8}\) | 0.20612933 | 1.4439 | 1.07463892 | 0.21105557 |
| \(\sqrt{10^{-15}}\) | 0.21024634 | 1.6681 | 8.78225209 | 0.21105557 |
| \(10^{-7}\) | 0.21105557 | 4.2700 | 85.85838383 | 0.21105557 |
| \(10^{-6}\) | 0.21105557 | 4.2700 | 8564.23287467 | 0.21105557 |

**Result:** no negative-mass-squared entropy interval is found on the sampled finite FRW background for these six couplings. This is not a proof of nonlinear stability or of a global basin of attraction.

## 3. Superhorizon entropy-mode transfer

For \(k/(aH)\to0\) and vanishing turn rate, the canonical entropy perturbation \(Q_s=f\,\delta\theta\) obeys
\[
Q_{s,NN}+(3-\epsilon_H)Q_{s,N}
+\frac{m_s^2}{H^2}Q_s=0.
\]
The initial conditions are \(Q_s(0)=1\) and \(Q_{s,N}(0)=-2X(0)\). They correspond to an initial coordinate-phase displacement with zero initial coordinate angular velocity, because
\[
\frac{f_N}{f}=-2X.
\]
Since \(f\propto x^{-1}\), the coordinate-phase transfer is
\[
\frac{\delta\theta(N)}{\delta\theta(0)}
=\frac{Q_s(N)}{Q_s(0)}\frac{x(N)}{x(0)}.
\]

| \(g'_4\) | Final \(Q_s/Q_s(0)\) | Final \(\delta\theta/\delta\theta(0)\) | Maximum absolute phase-transfer factor |
|---:|---:|---:|---:|
| \(10^{-12}\) | 0.05774804 | 0.99999997 | 1.00000000 |
| \(10^{-10}\) | 0.05773222 | 0.99972598 | 1.00000000 |
| \(10^{-8}\) | -0.09427184 | -1.63246819 | 1.63246819 |
| \(\sqrt{10^{-15}}\) | -0.97297990 | -16.84870809 | 16.84870809 |
| \(10^{-7}\) | 1.79571455 | 31.09567875 | 31.09567875 |
| \(10^{-6}\) | 3.41580881 | 59.15021032 | 59.15021032 |

These are linear transfer coefficients; the result for an infinitesimal initial displacement scales linearly with that displacement. Growth of the coordinate-phase transfer at larger coupling is not itself a tachyonic entropy-mass instability. It reflects the finite-time evolution of \(Q_s\) together with the shrinking field-space factor \(f\). A positive entropy mass alone therefore does not establish that \(\theta=\pi\) is an attractor for coordinate-phase perturbations.

For the two largest couplings, the final phase-transfer coefficient was recomputed with tighter solver settings:

| \(g'_4\) | Standard transfer | Refined transfer | Relative difference |
|---:|---:|---:|---:|
| \(10^{-7}\) | 31.09567875249 | 31.09567875249 | \(2.319\times10^{-14}\) |
| \(10^{-6}\) | 59.15021031728 | 59.15021029066 | \(4.501\times10^{-10}\) |

Both differences are below the \(10^{-7}\) convergence threshold used by the script.

## 4. Interpretation and scope

The calculation distinguishes two statements:

1. No linear tachyonic entropy-mass interval is found on the tested \(r=0.005\) FRW interval for the six sampled couplings.
2. No general attraction to \(\theta=\pi\) follows. For small \(g'_4\), the coordinate phase is nearly frozen; for larger \(g'_4\), the finite-interval phase-transfer coefficient can grow substantially.

This is a zero-mode, superhorizon, linear perturbation diagnostic on a prescribed-radiation background. It does not include finite-\(k\) metric/adiabatic mode coupling, nonlinear basin scans, higher-KK fluctuations, loop corrections to the field-space metric, or a radiation sector derived from the five-dimensional action. It is not a Lean theorem and does not close Issue #11.

## Reproduction

Run from the repository root:
python research/radion_wilson_entropy_mass_stability_2026-12-13.py

The script writes:
- research/data/radion_wilson_entropy_mass_summary_2026-12-13.csv
- research/data/radion_wilson_entropy_mode_evolution_2026-12-13.csv
- research/data/radion_wilson_entropy_mode_convergence_2026-12-13.csv

The full mode-evolution CSV is uploaded as a GitHub Actions artifact by the CI workflow.
