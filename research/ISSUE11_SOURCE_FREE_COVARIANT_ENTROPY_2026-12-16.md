# Covariant Wilson-line entropy stability on source-free radion FRW backgrounds

**Date:** 2026-12-16  
**Status:** reproducible finite-time classical linear stability calculation. Issue #11 remains open.

## 1. Purpose

PR #23 established a homogeneous source-free background for the radion and Wilson-line phase. Earlier covariant entropy-mass and finite-\(k\) calculations used the older tracker with an externally prescribed radiation fluid. This calculation repeats the linear entropy analysis on a source-free two-scalar background.

The background is the invariant straight trajectory
\[
\theta=\pi,\qquad Z=0,\qquad \Omega_r=0.
\]
Reflection symmetry gives \(V_\theta=0\) on this path, and the turn rate vanishes. The entropy perturbation therefore decouples from the adiabatic mode at linear order.

## 2. Covariant entropy mass

The Einstein-frame field-space metric is
\[
ds_{\rm fs}^2=d\chi^2+f_\theta(\chi)^2d\theta^2,\qquad
f_\theta=\frac{M_\psi}{g'_4x},\qquad
\beta=\sqrt{\frac23}.
\]
Its scalar curvature is
\[
R_{\rm fs}=-\frac{2\beta^2}{M_4^2}
=-\frac{4}{3M_4^2}.
\]
The relevant connection coefficient is
\[
\Gamma^\chi_{\theta\theta}
=-f_\theta\partial_\chi f_\theta
=\frac{\beta f_\theta^2}{M_4}.
\]
Thus
\[
V_{;ss}=\frac{V_{\theta\theta}}{f_\theta^2}
-\frac{\beta}{M_4}V_\chi.
\]
For a straight background,
\[
m_s^2=V_{;ss}+\frac12R_{\rm fs}\dot\sigma^2,
\qquad
\dot\sigma^2=6M_4^2H^2X^2,
\]
so
\[
\boxed{
\frac{m_s^2}{H^2}
=\frac{V_{\theta\theta}}{f_\theta^2H^2}
-\frac{\beta V_\chi}{M_4H^2}
-4X^2.
}
\]
The three terms stored separately are the angular potential curvature, covariant-Hessian connection term, and negative field-space-curvature term.

There are two independent algebraic cross-checks:
\[
\frac{V_{;ss}}{H^2}
=\frac{V_{\theta\theta}}{f_\theta^2H^2}
+3\beta\lambda_\chi Y^2,
\qquad
\lambda_\chi=-M_4\frac{V_\chi}{V},
\qquad
Y^2=\frac{V}{3M_4^2H^2},
\]
and the tensor expression using \(\Gamma^\chi_{\theta\theta}\). Both are evaluated independently against the decomposed expression.

## 3. Source-free backgrounds and mode grid

Four straight source-free backgrounds are independently reintegrated at
\[
x_0=1.02\,x_{\rm lower}=6.116085774,\qquad
X_0\in\{-0.20,0.10,0.40,0.70\},\qquad
Z_0=0,\qquad\theta_0=\pi.
\]
The finite interval is
\[
x\in[5.996162523,103.833175057],\qquad r=0.005.
\]
The scalar-only constraint is used to set \(Y_0^2=1-X_0^2\). No radiation fluid, radiation-production term, or Chern–Simons source is present.

The coupling and mode grids are
\[
g'_4\in\{10^{-12},10^{-10},10^{-8},\sqrt{10^{-15}},10^{-7},10^{-6}\},
\]
\[
K_{\rm end}=\frac{k}{a_{\rm end}H_{\rm end}}\in\{0,0.1,1,10\}.
\]
There are 24 background/coupling pairs and 96 mode integrations. Each background has 2401 samples; each mode solution is output at 401 samples. The \(K_{\rm end}=10\) solution is repeated with ten-times tighter tolerances and half the maximum step.

## 4. Perturbation equation and transfer diagnostics

For zero turn rate, the canonical entropy perturbation \(Q_s\) obeys
\[
Q_{s,NN}+(3-\epsilon_H)Q_{s,N}
+\left[
\left(\frac{k}{aH}\right)^2+\frac{m_s^2}{H^2}
\right]Q_s=0,
\qquad
\epsilon_H=3X^2.
\]
The wave ratio evolves as
\[
K(N)=K_{\rm end}\exp(N_{\rm end}-N)
\frac{H_{\rm end}}{H(N)}.
\]

Two independent fundamental solutions start from
\[
(Q_1,Q_{1,N})=(1,0),\qquad
(Q_2,Q_{2,N})=(0,1).
\]
The transfer matrix singular values are computed in the explicitly defined Euclidean coordinate norm on \((Q_s,Q_{s,N})\). That norm is not a frequency-weighted oscillator energy and is not a particle number.

For an initial coordinate phase displacement with zero initial coordinate angular velocity, \(Q_s=f_\theta\delta\theta\) and \(f_{\theta,N}/f_\theta=-2X\), so the corresponding initial entropy data are
\[
(Q_s,Q_{s,N})=(1,-2X_0).
\]
The coordinate-phase transfer is
\[
\frac{\delta\theta(N)}{\delta\theta(0)}
=\frac{x(N)}{x_0}\left[Q_1(N)-2X_0Q_2(N)\right].
\]
It is reported separately from the covariant entropy mass and from the Euclidean transfer singular values.

The fundamental-matrix determinant is checked against Liouville's identity,
\[
\det T(N)=\exp\left[-\int_{N_0}^{N}(3-\epsilon_H)\,dN\right].
\]

## 5. Numerical results

The final focused workflow completed all 96 mode integrations and uploaded three CSV artifacts.

### Background behaviour

All four source-free backgrounds reach the upper boundary of the selected interval. Their durations are 1.464–1.608 e-folds. At the endpoint:
\[
X_{\rm end}=0.9999411\text{--}0.9999623,\qquad
w_{\phi,\rm end}=0.9997644\text{--}0.9998491.
\]
The background Friedmann residual is at most \(2.60\times10^{-14}\); the integrated continuity residual is at most \(1.31\times10^{-6}\).

### Covariant entropy mass

Across the 24 background/coupling pairs, \(m_s^2/H^2\) becomes negative in every case. The first sampled onset occurs in
\[
N=0.1281\text{--}0.7035,
\]
and the negative-mass interval lasts
\[
0.9065\text{--}1.3375\text{ e-folds}.
\]
The minimum sampled value across the grid is
\[
\left(m_s^2/H^2\right)_{\min}=-3.9987629.
\]
The negative value approaches \(-4\), as expected when the negative field-space-curvature term approaches \(-4X^2\) with \(X^2\to1\), while the phase-dependent angular curvature becomes negligible.

At the final boundary, the separate terms have the ranges
\[
\frac{V_{\theta\theta}}{f_\theta^2H^2}
=2.30\times10^{-49}\text{--}3.59\times10^{-37},
\]
\[
-\frac{\beta V_\chi}{M_4H^2}
=9.35\times10^{-4}\text{--}1.46\times10^{-3},
\]
\[
-4X^2=-3.999698\text{--}-3.999529.
\]
Thus the small positive connection contribution does not offset the field-space-curvature term once the angular potential barrier has disappeared.

### Finite-\(k\) frequency

The total squared frequency in Hubble units is
\[
\frac{\omega_k^2}{H^2}=K^2+\frac{m_s^2}{H^2}.
\]
Its minimum is negative in:
- 24/24 runs at \(K_{\rm end}=0\);
- 24/24 runs at \(K_{\rm end}=0.1\);
- 24/24 runs at \(K_{\rm end}=1\);
- 21/24 runs at \(K_{\rm end}=10\).

For the \(K_{\rm end}=10\) grid, the negative-frequency duration ranges from 0.0329 to 0.4904 e-folds in the 21 tachyonic cases. The three non-tachyonic \(K_{\rm end}=10\) cases have \(g'_4=10^{-6}\) and \(X_0=-0.20,0.10,0.40\). The \(X_0=0.70,\ g'_4=10^{-6}\) case remains weakly tachyonic for 0.0329 e-folds.

### Linear transfer

The maximum sampled coordinate-phase transfer amplitude over all runs is
\[
\max|\delta\theta/\delta\theta_0|=1.4573\times10^3.
\]
The final coordinate-phase transfer ranges from \(-419.18\) to \(+1457.35\). The largest final transfer-matrix singular value is 195.67; the largest sampled singular value during the interval is 369.04.

These are classical linear transfer coefficients in the stated coordinates. In particular, the coordinate-phase transfer includes \(x/x_0\) through \(f_\theta\propto x^{-1}\); it is not an energy amplification factor. Arbitrarily small initial perturbations scale linearly while the linearized equations remain valid.

### Numerical checks

| Check | Maximum residual |
|---|---:|
| Potential/derivative source agreement | \(2.20\times10^{-16}\) |
| Covariant Hessian tensor identity | \(2.91\times10^{-11}\) |
| Independent slope-factorization identity | \(1.78\times10^{-15}\) |
| Field-space curvature identity | 0 |
| Source-free background Friedmann closure | \(2.60\times10^{-14}\) |
| Source-free background integrated continuity | \(1.31\times10^{-6}\) |
| Liouville/Wronskian relative residual | \(6.53\times10^{-7}\) |
| Refined \(K_{\rm end}=10\) mode difference | \(1.07\times10^{-11}\) |

All are below the declared workflow thresholds.

## 6. Comparison with the prescribed-radiation calculation

The earlier entropy-mass scan on the prescribed-radiation tracker reported a positive minimum \(m_s^2/H^2\), between approximately 0.20319 and 0.21106 for its six couplings. On the source-free backgrounds studied here, the entropy mass instead becomes negative in every tested background/coupling pair and approaches \(-4\) at the endpoint.

The two scans use the same reduced field-space geometry and one-loop \(r=0.005\) potential, but their background solutions and initial data are not identical. Therefore this comparison establishes background sensitivity and a tachyonic result for the source-free grid; it does not isolate the radiation component as the sole cause of the sign change.

## 7. Interpretation and limits

The source-free homogeneous solution evolves toward a kinetic-dominated regime. The negative curvature of the hyperbolic field space then dominates the covariant entropy mass as the angular potential term vanishes. The straight trajectory \(\theta=\pi\) is therefore linearly entropy-unstable over a substantial part of the tested finite interval, even though the angular potential curvature itself is nonnegative.

This is a stronger conclusion than coordinate-phase drift alone: the covariant entropy mass is negative, and the finite-\(k\) total frequency is negative in 93 of 96 tested mode integrations.

It remains a finite-time, classical, linear result. It does not prove:
- nonlinear departure from the straight trajectory for finite initial amplitudes;
- a global basin boundary or late-time attractor structure;
- quantum particle production or a Bogoliubov coefficient;
- the renormalized perturbation stress tensor or backreaction;
- transfer to a thermal radiation bath;
- stability after the selected positive-potential interval;
- stability after including the full metric-coupled adiabatic sector, higher-KK modes, or UV corrections.

In particular, large linear transfer coefficients do not by themselves quantify a reheating efficiency. A separate nonlinear evolution and a controlled stress-tensor calculation are required before making that claim.

## 8. Reproduction

Run:
\`python research/issue11_source_free_covariant_entropy_2026-12-16.py\`

Outputs:
- \`research/data/issue11_source_free_entropy_mode_profile_2026-12-16.csv\`;
- \`research/data/issue11_source_free_entropy_mode_summary_2026-12-16.csv\`;
- \`research/data/issue11_source_free_entropy_mass_components_2026-12-16.csv\`.

The focused GitHub Actions workflow reruns all 96 integrations and requires all three CSV artifacts. Issue #11 remains open.
