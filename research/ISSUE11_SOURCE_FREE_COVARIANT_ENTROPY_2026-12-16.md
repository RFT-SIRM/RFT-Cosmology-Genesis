# Covariant Wilson-line entropy stability on source-free radion FRW backgrounds

**Date:** 2026-12-16  
**Status:** finite-time classical linear stability and transfer calculation. This report does not close Issue #11.

## 1. Purpose

PR #23 established a reproducible homogeneous source-free background for the radion and Wilson-line phase. Previous covariant entropy-mass and finite-\(k\) calculations used the older tracker with an externally prescribed radiation fluid. This calculation repeats the linear entropy analysis on the source-free two-scalar background.

The background is the invariant straight trajectory
\[
\theta=\pi,\qquad Z=0,\qquad \Omega_r=0.
\]
Reflection symmetry makes \(V_\theta=0\) on this path, and the turn rate vanishes. The entropy perturbation therefore decouples from the adiabatic mode at linear order.

## 2. Covariant entropy mass

The field-space metric derived from the five-dimensional Einstein-frame reduction is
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
The nonzero connection coefficient relevant to the angular Hessian is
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
For a straight background, the covariant entropy mass is
\[
m_s^2=V_{;ss}+\frac12R_{\rm fs}\dot\sigma^2,
\]
where \(\dot\sigma^2=\dot\chi^2=6M_4^2H^2X^2\). Hence
\[
\boxed{
\frac{m_s^2}{H^2}
=\frac{V_{\theta\theta}}{f_\theta^2H^2}
-\frac{\beta V_\chi}{M_4H^2}
-4X^2.
}
\]
The three separately stored contributions are the angular potential curvature, covariant-Hessian connection term, and negative field-space-curvature term. The script also evaluates the Hessian in tensor form using \(\Gamma^\chi_{\theta\theta}\) and checks agreement with the decomposed expression.

## 3. Backgrounds and numerical grid

Four source-free backgrounds are independently reintegrated from the scalar-only Friedmann constraint at
\[
x_0=1.02\,x_{\rm lower}=6.116085774
\]
with
\[
X_0\in\{-0.20,0.10,0.40,0.70\},\qquad Z_0=0,\qquad\theta_0=\pi.
\]
The selected finite interval is
\[
x\in[5.996162523,103.833175057],\qquad r=0.005.
\]
No radiation fluid or radiation-production term is present.

The entropy-mass coupling grid is
\[
g'_4\in\{10^{-12},10^{-10},10^{-8},\sqrt{10^{-15}},10^{-7},10^{-6}\}.
\]
The mode grid uses final
\[
K_{\rm end}=\frac{k}{a_{\rm end}H_{\rm end}}\in\{0,0.1,1,10\}.
\]
This produces 96 mode integrations. For each coupling and background, the mass decomposition is evaluated on 2401 background samples; modes are output on 401 samples. The \(K_{\rm end}=10\) integration is repeated with ten-times tighter tolerances and half the maximum step.

## 4. Perturbation equation and transfer diagnostics

For a straight trajectory with zero turn, the canonical entropy perturbation \(Q_s\) obeys
\[
Q_{s,NN}+(3-\epsilon_H)Q_{s,N}
+\left[\left(\frac{k}{aH}\right)^2+\frac{m_s^2}{H^2}\right]Q_s=0,
\qquad
\epsilon_H=3(X^2+Z^2).
\]
The physical wave ratio evolves as
\[
K(N)=K_{\rm end}
\exp(N_{\rm end}-N)\frac{H_{\rm end}}{H(N)}.
\]

Two independent fundamental solutions start from
\[
(Q_1,Q_{1,N})=(1,0),\qquad
(Q_2,Q_{2,N})=(0,1).
\]
The transfer matrix and its singular values are reported in this explicitly defined Euclidean \((Q_s,Q_{s,N})\) coordinate norm. This norm is not a frequency-weighted oscillator energy, and no Bunch–Davies or other quantum-vacuum initial state is imposed.

For an initial coordinate phase displacement with zero initial coordinate angular velocity, \(Q_s=f_\theta\delta\theta\) and \(f_{\theta,N}/f_\theta=-2X\), so the corresponding initial entropy data are
\[
(Q_s,Q_{s,N})=(1,-2X_0).
\]
The reported coordinate-phase transfer is
\[
\frac{\delta\theta(N)}{\delta\theta(0)}
=\frac{x(N)}{x_0}\left[Q_1(N)-2X_0Q_2(N)\right].
\]
Its finite-time amplification is not identical to a negative entropy mass; the two diagnostics are kept distinct.

The determinant of the fundamental matrix is checked against Liouville's identity,
\[
\det T(N)=\exp\left[-\int_{N_0}^{N}(3-\epsilon_H)\,dN\right].
\]
The determinant residual tests the mode solver and damping implementation independently of the amplitude-transfer interpretation.

## 5. Reproducibility checks

The workflow requires:
- all four source-free backgrounds to reach the selected upper boundary;
- Friedmann closure and integrated scalar continuity on every background;
- \(\theta=\pi\) and \(Z=0\) to remain invariant to numerical precision;
- independent agreement of the potential derivatives with the reference series implementation;
- algebraic agreement between the covariant Hessian tensor expression and the decomposed mass;
- the exact field-space curvature identity;
- the Liouville/Wronskian determinant identity for every mode integration;
- a refined \(K_{\rm end}=10\) comparison below the declared tolerance;
- both the mode profile, summary, and mass-component CSV files to be uploaded.

## 6. Scope and limitations

This is a finite-time **classical linear entropy-stability** calculation on a straight, homogeneous, source-free background. It is not:
- a nonlinear basin-of-attraction proof;
- a quantum Bogoliubov particle-production calculation;
- a gauge/fermion/radion backreaction calculation;
- a derivation of a radiation bath or thermalization;
- a metric-coupled adiabatic/entropy calculation on a turning trajectory;
- a full higher-KK perturbation or UV-completion analysis.

The transfer singular values refer to the declared coordinate norm and must not be interpreted as particle numbers or energy amplification without an additional canonical quantum-state and stress-tensor calculation. The result applies only to the stated field content, coupling grid, mode grid, and finite \(r=0.005\) interval.

Issue #11 remains open.
