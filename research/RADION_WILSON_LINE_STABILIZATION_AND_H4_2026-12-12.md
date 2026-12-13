# Radion stabilization with a massive Wilson-line fermion and the H4 profile

**Date:** 2026-12-12

## 1. Five-dimensional setup

Use the Einstein-frame Kaluza-Klein metric

\[
d\hat s^2=
\Phi^{-1/3}g_{\mu\nu}dx^\mu dx^\nu
+\Phi^{2/3}(dy+A_\mu dx^\mu)^2,
\qquad y\sim y+L.
\]

The physical circumference is

\[
L_{\rm phys}=L\Phi^{1/3}.
\]

For the zero-mode sector, set the metric KK vector and the four-
dimensional gauge-vector background to zero. Let the radion
\(\Phi(x)>0\) and Wilson-line phase \(\theta(x)\) remain dynamical.

Assume a canonical five-dimensional Einstein-Hilbert term with
coefficient \(M_5^3/2\) and a canonical five-dimensional
\(U(1)\) field-strength term \(-F_{MN}F^{MN}/4\). With
\(M_4^2=M_5^3L\), dimensional reduction gives

\[
S_4=\int d^4x\sqrt{-g}\left[
\frac{M_4^2}{2}R
-\frac{M_4^2}{12}(\partial\ln\Phi)^2
-\frac{\Phi^{-2/3}}{2g_4'^2L^2}(\partial\theta)^2
-V(\Phi,\theta)
\right].
\]

The Wilson-line normalization follows from
\(B_5=\theta/(g_5'L)\) and \(g'_4=g'_5/\sqrt L\).

Define the canonical radion

\[
\chi=\frac{M_4}{\sqrt6}\ln\Phi.
\]

The two-scalar field-space metric is

\[
ds_{\rm field}^2=d\chi^2+
f_\theta^2(\chi)d\theta^2,
\qquad
f_\theta(\chi)=
\frac{1}{g'_4L}
e^{-\sqrt{2/3}\chi/M_4}.
\]

This is the zero-mode Einstein-frame reduction. It does not include
the higher KK perturbations or their loop corrections to the kinetic
metric.

## 2. One-loop potential

Follow the one-loop potential of Abe, Inami, Kawamura and Koyama.
Use one charged massive 5D Dirac fermion and four neutral massive
5D Dirac fermions:

\[
c_1=1,\qquad c_2=4.
\]

Let \(m_\psi\) be the charged mass, \(\mu\) the common neutral
mass, and

\[
r=\frac{\mu}{m_\psi},
\qquad
x=Lm_\psi\Phi^{1/3}.
\]

Define

\[
\mathcal P(x,\theta)=
\sum_{n=1}^{\infty}
\frac{e^{-nx}}{n^5}
\left(1+nx+\frac{n^2x^2}{3}\right)
\cos(n\theta).
\]

Then the full potential is

\[
V(\Phi,\theta)=
\frac{3}{\pi^2\Phi^2L^4}
\left[-2\zeta(5)+\mathcal P(x,\theta)+4\mathcal P(rx,0)\right].
\]

Equivalently,

\[
V(x,\theta)=
\frac{3m_\psi^6L^2}{\pi^2x^6}U_r(x,\theta),
\]

where

\[
U_r(x,\theta)=
-2\zeta(5)+\mathcal P(x,\theta)+4\mathcal P(rx,0).
\]

For this field content the published radion-stability condition
\(c_2>c_1+2\) is satisfied. The phase minimum occurs at
\(\theta=\pi\).

## 3. Stationarity and Hessian

At \(\theta=\pi\), a stationary radion satisfies

\[
x\,\partial_xU_r(x,\pi)-6U_r(x,\pi)=0.
\]

At a stationary point, define

\[
W(x,\theta)=\frac{U_r(x,\theta)}{x^6}.
\]

Its relevant curvatures are

\[
W_{xx}=
\frac{U_{xx}-30U/x^2}{x^6},
\qquad
W_{\theta\theta}=
\frac{U_{\theta\theta}}{x^6}.
\]

The canonical masses at the stationary point are

\[
m_\chi^2=
\frac{2x_*^2}{3M_4^2}
\frac{3m_\psi^6L^2}{\pi^2}W_{xx},
\]

and

\[
m_\theta^2=
g_4'^2\frac{x_*^2}{m_\psi^2}
\frac{3m_\psi^6L^2}{\pi^2}W_{\theta\theta}.
\]

The mixed Hessian vanishes at theta = pi by reflection symmetry.

## 4. Mass-ratio scan

Use the illustrative parameters

\[
m_\psi=10^{10}\ {\rm GeV},\qquad
L=3\cdot10^{-17}\ {\rm GeV}^{-1},
\qquad
M_4=2.435\cdot10^{18}\ {\rm GeV}.
\]

The following results are obtained by solving the stationarity
equation and evaluating the positive-s H4 profile bound:

| r = mu/m_psi | x_star | B(x_star) |
|---:|---:|---:|
| 1.00 | 1.999457 | 4.36380e-2 |
| 0.50 | 5.066489 | 2.45392e-3 |
| 0.30 | 8.932397 | 5.65976e-5 |
| 0.25 | 10.753690 | 9.38208e-6 |

For the fixed field content, the numerical mass-ratio thresholds
are approximately:

| Required uniform H4 bound | Maximum r |
|---:|---:|
| 1e-3 | 0.433999 |
| 1e-4 | 0.320056 |
| 1e-5 | 0.251495 |

Thus radion stabilization and a high-accuracy H4 angular profile
can coexist in this one-loop example if the neutral fermions are
lighter than the charged fermion.

The price is a smaller phase-dependent barrier relative to the
radion potential. It is about 2.39% for r = 0.30 and 0.528% for
r = 0.25.

## 5. Vacuum-energy and field-scale diagnostics

For the same illustrative parameter choices, the minimum is
negative. The calculation gives approximately

- r = 1: V_min = -1.2152e24 GeV^4;
- r = 0.30: V_min = -2.1707e20 GeV^4;
- r = 0.25: V_min = -7.2041e19 GeV^4.

Using the project's H0 = 67.36 km/s/Mpc and the reduced Planck
mass above, the magnitude is still about 66 to 71 orders of
magnitude above the reference critical density. The model does
not solve the four-dimensional cosmological-constant problem.
An uplift or counterterm would be an additional physical input.

The canonical radion displacement relative to Phi = 1 is also
large: roughly 19 to 21 reduced Planck units in this example.
The UV validity of the one-loop compactification must therefore
be assessed separately, including the KK tower and the 5D
cutoff.

## 6. Why this is not yet the Pass-1 radiation source

At a static minimum,

\[
\dot\chi=\dot\theta=0,\qquad
\rho=V_{\min},\qquad p=-V_{\min},
\]

so the stabilized contribution is vacuum-like, \(w=-1\), not
radiation-like.

For small oscillations around a quadratic minimum, after
subtracting the vacuum offset, the averaged equation of state
is matter-like rather than radiation-like. The one-loop
Wilson-line potential therefore supplies a controlled H4-like
angular profile and a radion-stabilization example, but does
not derive the Pass-1 \(a^{-4}\) cosmological source.

The H4 refinement amplitude

\[
A_\ell=16\frac{3^{\ell-1}+1}{3^{\ell+1}+3}
\]

has not been derived from the 5D species count or from the
radion minimum. The refinement level \(\ell\), the charged
fermion mass \(m_\psi\), and the neutral mass \(\mu\) are
distinct parameters.

## 7. Research conclusion

The massive Wilson-line mechanism passes a restricted but
nontrivial test:

- it admits a stabilized radion for the chosen field content;
- it supports a controlled H4 angular approximation;
- both canonically normalized scalar masses are positive at
  the computed minima.

It does not yet pass the cosmological-source test:
the static effective potential has \(w=-1\), its vacuum energy
requires an enormous uplift, and no derivation of the
H4 refinement amplitude has been obtained.

The next physical task is to derive and solve the coupled
Einstein-frame radion/Wilson-line FRW equations, then determine
whether any controlled dynamical regime yields an effective
radiation-like contribution without violating the modulus
equations or stability.

## References

- Y. Abe, T. Inami, Y. Kawamura and Y. Koyama,
  Radion stabilization in the presence of a Wilson line phase,
  PTEP 2014, 073B04, especially Eqs. (2), (6), (9), (12), (14),
  (24) and the stability discussion:
  https://doi.org/10.1093/ptep/ptu097
- D. W. Overduin and P. S. Wesson, Kaluza-Klein Gravity,
  Physics Reports 283 (1997), 303-378:
  https://doi.org/10.1016/S0370-1573(96)00046-4
