# Source-free radion/Wilson-line FRW audit

**Date:** 2026-12-16  
**Status:** finite-time numerical test of the homogeneous two-scalar zero-mode system. This does not close Issue #11.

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

The script uses the existing \(r=0.005\) positive-potential/H4/tracker interval and does not modify its source datasets. It starts at \(x=10\), inside the previously selected interval, and terminates when a trajectory reaches either interval boundary. The initial grid is:

- \(g'_4\in\{10^{-8},\sqrt{10^{-15}},10^{-7}\}\);
- \(X_0\in\{-0.20,0.10,0.40,0.70\}\);
- \(Z_0\in\{-0.02,0,0.02\}\);
- \(\theta_0-\pi\in\{-1,-0.3,0,0.3,1\}\) radians.

This is a finite 180-trajectory sensitivity grid, not a global basin proof. Initial \(Y_0^2=1-X_0^2-Z_0^2\) is reconstructed from the scalar-only Friedmann constraint. \(H_0\) follows from the one-loop potential and this initial constraint.

## 4. Numerical controls

For every stored profile point, the script independently reconstructs
\[
Y_{\rm action}^2=\frac{V(x,\theta)}{3M_4^2H^2}
\]
and checks the Friedmann closure. It also tests the scalar continuity identity
\[
\frac{d\ln\rho_\phi}{dN}+3(1+w_\phi)=0
\]
from the numerical solution.

Reflection symmetry about \(\theta=\pi\) is tested in paired initial conditions
\[
(\delta\theta_0,Z_0)\longleftrightarrow(-\delta\theta_0,-Z_0).
\]
The audit requires every pair to be present and compares \(x,X,H\) as even quantities and \(\theta-\pi,Z\) as odd quantities.

The reported angular curvature is the **potential-only** contribution \(V_{\theta\theta}/(f_\theta^2H^2)\). It is not labelled the full entropy mass: a full covariant perturbation mass also includes field-space curvature and trajectory-turn contributions.

## 5. What this test can decide

The calculation directly answers whether the selected steep-potential window produces a scalar-only trajectory with \(w_\phi\) near \(1/3\), and whether the phase returns toward or drifts away from \(\theta=\pi\) over the tested interval and initial grid.

It does **not** establish:
- a global or asymptotic basin of attraction;
- a radiation bath or thermalization;
- particle-production backreaction;
- the full covariant perturbation spectrum;
- validity beyond the selected positive-potential interval;
- a UV completion or control of the trans-Planckian radion excursion;
- an H4 refinement amplitude derived from the five-dimensional field content.

For a canonical scalar with a steep exponential potential in the scalar-dominated limit, the familiar asymptotic solution is kinetic dominated (\(w_\phi\to1\)); a radiation-like interval, if found here, must therefore be reported as finite-time behaviour and not assumed to be a late-time radiation attractor.

## 6. Reproduction

Run:
\`python research/issue11_source_free_radion_wilson_frw_2026-12-16.py\`

Outputs:
- \`research/data/issue11_source_free_frw_profile_2026-12-16.csv\`;
- \`research/data/issue11_source_free_frw_summary_2026-12-16.csv\`.

The focused GitHub Actions workflow reruns this calculation and requires both CSV artifacts.
