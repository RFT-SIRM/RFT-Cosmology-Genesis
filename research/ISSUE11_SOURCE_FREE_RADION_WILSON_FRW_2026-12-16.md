# Source-free radion/Wilson-line FRW audit

**Date:** 2026-12-16  
**Status:** validated finite-time homogeneous two-scalar calculation on the selected positive-potential H4/tracker interval. This does not close Issue #11.

## 1. Question

The existing radion tracker used an externally specified, separately conserved radiation fluid. The BBN calculation in PR #20 used an explicitly phenomenological gravitational-production coefficient. Neither construction derives radiation from the radion/Wilson-line action.

This audit removes the radiation fluid entirely and evolves only the two scalar zero modes derived from the repository's five-dimensional Einstein-frame reduction:
\[
S_4=\int d^4x\sqrt{-g}\left[
\frac{M_4^2}{2}R
-\frac12(\partial\chi)^2
-\frac12 f_\theta(\chi)^2(\partial\theta)^2
-V(\chi,\theta)
\right].
\]
For the one-charged/four-neutral massive Dirac field content already used in the repository,
\[
f_\theta=\frac{M_\psi}{g'_4x},\qquad
x=Lm_\psi\Phi^{1/3},\qquad
V=\frac{3m_\psi^6L^2}{\pi^2x^6}U_r(x,\theta).
\]
No radiation density, matter component, Chern–Simons source, external friction, or phenomenological energy-transfer term is added.

## 2. Equations

Set \(N=\ln a\), and define
\[
X=\frac{\dot\chi}{\sqrt6M_4H},\qquad
Z=\frac{f_\theta\dot\theta}{\sqrt6M_4H},\qquad
Y^2=\frac{V}{3M_4^2H^2}.
\]
The scalar-only Friedmann constraint is
\[
X^2+Z^2+Y^2=1.
\]
For
\[
\lambda_\chi=-M_4\frac{V_\chi}{V},\qquad
\lambda_\theta=-M_4\frac{V_\theta}{f_\theta V},
\qquad \epsilon_H=3(X^2+Z^2),
\]
the autonomous system is
\[
\begin{aligned}
u'&=2X,\qquad u=\ln x,\\
\theta'&=\frac{\sqrt6M_4}{f_\theta}Z,\\
X'&=-3X-2Z^2+\sqrt{\frac32}\lambda_\chi Y^2+\epsilon_HX,\\
Z'&=-3Z+2XZ+\sqrt{\frac32}\lambda_\theta Y^2+\epsilon_HZ,\\
(\ln H)'&=-\epsilon_H.
\end{aligned}
\]
The \(-2Z^2\) and \(+2XZ\) terms are the field-space connection contributions for \(ds_{\rm fs}^2=d\chi^2+f_\theta^2d\theta^2\); omitting them would not be the same reduced action.

The scalar equation of state is
\[
w_\phi=\frac{X^2+Z^2-Y^2}{X^2+Z^2+Y^2}
=2(X^2+Z^2)-1.
\]
A radiation-like scalar interval is therefore a diagnostic condition \(w_\phi\simeq1/3\), not an assumed radiation fluid.

## 3. Numerical design

The script uses the existing \(r=0.005\) positive-potential/H4/tracker interval:
\[
x\in[5.996162523,\ 103.833175057].
\]
It starts at \(x_0=1.02\,x_{\rm lower}=6.116085774\), close to the phase-sensitive lower edge, and terminates at the upper edge of this selected interval. The local interval is a controlled finite domain; this calculation does not claim to continue to the first \(U_r=0\) surface or beyond it.

The 180 initial conditions comprise:

- \(g'_4\in\{10^{-8},\sqrt{10^{-15}},10^{-7}\}\);
- \(X_0\in\{-0.20,0.10,0.40,0.70\}\);
- \(Z_0\in\{-0.02,0,0.02\}\);
- \(\theta_0-\pi\in\{-1,-0.3,0,0.3,1\}\) radians.

This is a finite sensitivity grid, not a global basin proof. Initial \(Y_0^2=1-X_0^2-Z_0^2\) is reconstructed from the scalar-only Friedmann constraint. \(H_0\) follows from the one-loop potential and this initial constraint.

## 4. Numerical controls

For every stored profile point, the script independently reconstructs
\[
Y_{\rm action}^2=\frac{V(x,\theta)}{3M_4^2H^2}
\]
and checks the Friedmann closure. It tests the scalar continuity identity
\[
\frac{d\ln\rho_\phi}{dN}+3(1+w_\phi)=0
\]
using an integrated residual; a differential finite-grid derivative is retained as a separate resolution diagnostic.

The local series and its derivatives are independently checked against the repository's reference implementation, finite differences, and reflection symmetry. The maximum relative residual in this source/derivative audit is \(1.37\times10^{-9}\).

Reflection symmetry about \(\theta=\pi\) is tested in paired initial conditions
\[
(\delta\theta_0,Z_0)\longleftrightarrow(-\delta\theta_0,-Z_0).
\]
All 96 unique reflection orbits are covered. The maximum reflected phase residual is \(8.19\times10^{-12}\) rad; the maximum relative \(H\) residual is \(4.98\times10^{-14}\).

The reported angular curvature is the **potential-only** contribution \(V_{\theta\theta}/(f_\theta^2H^2)\). It is not labelled the full entropy mass: a full covariant perturbation mass also includes field-space curvature and trajectory-turn contributions.

## 5. Results

The focused GitHub Actions calculation completed all 180 trajectories and uploaded the profile and summary CSV files.

| Diagnostic | Result |
|---|---:|
| Initial \(x\) | 6.116085774 |
| Local interval | 5.996162523–103.833175057 |
| \(\lambda_{\rm eff}\) on the selected interval | 4.815522907–5.059065875 |
| Minimum \(\lambda_{\rm eff}^2\) | 23.189260867 |
| Initial phase-barrier fraction, grid mean | \(4.2930\times10^{-3}\) |
| Initial phase-barrier fraction, maximum | \(9.7823\times10^{-3}\) |
| Duration to upper \(x\)-boundary, median | 1.5555 e-folds |
| Final \(w_\phi\), across 180 trajectories | 0.999641–0.999849 |
| Maximum total e-fold measure with \(|w_\phi-1/3|\le0.05\) | 0.027993 |
| Maximum absolute phase winding | 109.35 turns |
| Maximum Friedmann residual | \(3.27\times10^{-13}\) |
| Maximum integrated continuity residual | \(1.28\times10^{-5}\) |
| Maximum differential continuity grid diagnostic | \(4.18\times10^{-4}\) |

All 180 trajectories reached the upper boundary of the selected local interval. The mean final equation of state is \(w_\phi=0.999773\). The phase-dependent barrier vanishes to numerical precision at that boundary. The absolute phase winding depends strongly on the chosen \(g'_4\); the largest winding occurs at \(g'_4=10^{-7}\).

Thus, on this finite interval and for this tested initial grid, the source-free homogeneous two-scalar system evolves toward a kinetic-dominated equation of state rather than sustaining a radiation-like scalar component. The longest sampled radiation-like measure is about \(2.8\times10^{-2}\) e-fold, far shorter than the approximately 1.5–1.6 e-fold duration of the integration window.

This is a negative result for the **homogeneous radion/Wilson-line zero-mode sector alone on the tested interval**. It is not a no-go theorem for particle production, inhomogeneous fluctuations, gauge fields, nonperturbative effects, or a different UV-complete field content.

## 6. Interpretation and limits

The calculation shows that removing the externally supplied radiation fluid does not leave a sustained radiation-like homogeneous source in the selected interval. The steep local radion potential has \(\lambda_{\rm eff}^2\gg6\), and the direct trajectories end with \(w_\phi\) close to the kinetic limit.

The Wilson-line phase is dynamical and can undergo many finite-time rotations. The phase-dependent part of the potential becomes negligible toward the upper boundary, so the angular restoring force also disappears there. This is not evidence of asymptotic stabilization at \(\theta=\pi\).

The calculation does **not** establish:
- a global or asymptotic basin of attraction;
- a radiation bath, particle-production rate, or thermalization;
- gauge/fermion production backreaction on the homogeneous background;
- the full covariant scalar, vector, and tensor perturbation spectrum;
- continuation through or beyond the first \(U_r=0\) surface;
- a UV completion or control of the trans-Planckian radion excursion;
- an H4 refinement amplitude derived from the five-dimensional field content.

In particular, the potential-zero continuation was attempted but not accepted as a result: the \(N\)-time integration developed a Friedmann-constraint drift of order \(4.5\times10^{-5}\) near the rapidly rotating, low-\(H\) regime. It is therefore excluded from the validated dataset. A separate constraint-preserving continuation method is required before making statements beyond the local interval.

## 7. Reproduction

Run:
\`python research/issue11_source_free_radion_wilson_frw_2026-12-16.py\`

Outputs:
- \`research/data/issue11_source_free_frw_profile_2026-12-16.csv\`;
- \`research/data/issue11_source_free_frw_summary_2026-12-16.csv\`.

The focused GitHub Actions workflow reruns this calculation and requires both CSV artifacts.
