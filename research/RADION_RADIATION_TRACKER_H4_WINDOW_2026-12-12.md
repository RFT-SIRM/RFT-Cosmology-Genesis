# Radion radiation-tracker window and the H4 Wilson-line profile

**Date:** 2026-12-12

## 1. Motivation

The previous radion scan considered neutral-to-charged mass ratios
r >= 0.25. It established local minima of the one-loop potential and
positive zero-mode Hessian eigenvalues for those sample points.

The current calculation extends the scan to smaller neutral masses.
The purpose is to test whether three properties can coexist on the
positive-potential branch:

1. the normalized Wilson-line potential has H4 profile error <= 1e-3;
2. the canonical radion potential is close to an exponential;
3. its local slope permits the standard radiation-scaling solution.

This is a local potential-shape diagnostic. It is not a solution of
the full FRW equations.

## 2. Einstein-frame radion and potential

Use

\[
\chi=\frac{M_4}{\sqrt6}\ln\Phi,
\qquad
x=Lm_\psi\Phi^{1/3}.
\]

Then

\[
\frac{d\ln x}{d(\chi/M_4)}=\sqrt{\frac23}.
\]

For one charged and four neutral periodic 5D Dirac fermions, with
r = mu/m_psi, the potential at theta = pi is

\[
V(x)=\frac{3m_\psi^6L^2}{\pi^2}\frac{U_r(x,\pi)}{x^6},
\]

where

\[
U_r(x,\pi)=
-2\zeta(5)+P(x,\pi)+4P(rx,0),
\]

and

\[
P(x,\theta)=
\sum_{n=1}^{\infty}
\frac{e^{-nx}}{n^5}
\left(1+nx+\frac{n^2x^2}{3}\right)\cos(n\theta).
\]

This is the one-loop potential of Abe, Inami, Kawamura and Koyama
for c1=1 and c2=4.

Write W_r(x)=U_r(x,pi)/x^6. Define the local logarithmic slope

\[
\lambda_{\rm eff}(x)=
-M_4\frac{V_\chi}{V}
=-\sqrt{\frac23}\,x\frac{W_r'}{W_r}
\]

and the curvature diagnostic

\[
\Gamma_{\rm eff}(x)=
\frac{VV_{\chi\chi}}{V_\chi^2}
=
\frac{W_r(x)[xW_r'(x)+x^2W_r''(x)]}
{[xW_r'(x)]^2}.
\]

For an exact exponential potential, lambda is constant and Gamma=1.

## 3. Radiation tracker reference

For a canonical scalar with

\[
V(\chi)=V_0e^{-\lambda\chi/M_4}
\]

in a radiation-dominated background, the standard scaling solution
exists for lambda squared > 4. It has

\[
w_\chi=\frac13,\qquad
\Omega_\chi=\frac4{\lambda^2}.
\]

When lambda varies slowly, lambda_eff and Gamma_eff provide local
diagnostics of how closely the potential resembles the exponential
tracker model. The condition |Gamma_eff-1| <= 0.01 used here is an
explicit numerical selection criterion, not an exact theorem that
the full dynamical system tracks.

The corresponding local tracker relation is

\[
\frac{d\ln x}{dN}\simeq
\frac{4\sqrt{2/3}}{\lambda_{\rm eff}(x)}.
\]

Therefore the estimated number of e-folds across a selected interval
is

\[
\Delta N_{\rm quasi}=
\int_{x_{\rm low}}^{x_{\rm high}}
\frac{\lambda_{\rm eff}(x)}
{4\sqrt{2/3}}\frac{dx}{x}.
\]

This is a quasi-tracker estimate, not the result of integrating the
full two-field Einstein-scalar equations.

## 4. H4 profile condition

The charged Wilson-line contribution has Fourier coefficients

\[
a_n(x)=
\frac{e^{-nx}}{n^5}
\left(1+nx+\frac{n^2x^2}{3}\right).
\]

The normalized angular profile obeys

\[
\sup_{\theta\in[0,\pi]}
\left|
\frac{F_x(\theta)}{F_x(\pi)}
-\sin^2(\theta/2)
\right|
\le
B(x),
\]

where

\[
B(x)=\sum_{n=2}^{\infty}n^2\frac{a_n(x)}{a_1(x)}.
\]

The threshold B(x) <= 1e-3 occurs at approximately x=5.99616.
This condition is independent of the neutral mass ratio r.

## 5. Numerical small-r windows

For c1=1, c2=4, the small-r scan gives the following approximate
intervals satisfying all four local conditions:

- U_r(x,pi)>0;
- B(x)<=1e-3;
- lambda_eff squared > 4;
- |Gamma_eff-1|<=0.01.

| r | x interval | Quasi-tracker e-fold estimate |
|---:|---:|---:|
| 0.030 | 6.404 - 17.294 | 1.507 |
| 0.020 | 6.071 - 25.948 | 2.197 |
| 0.010 | 5.996 - 51.910 | 3.256 |
| 0.005 | 5.996 - 103.791 | 4.296 |

Across these intervals, lambda_eff is approximately 4.82 to 5.06.
The local tracker scalar fraction is about 0.156 to 0.172 of the
total radiation-plus-scalar density. Equivalently, the scalar-to-
background-radiation ratio is about 0.185 to 0.208.

The positive-potential zero occurs farther out:

\[
x_0\simeq\frac{2.27409}{r}.
\]

The scalar potential can therefore remain positive throughout the
selected local tracker window.

## 6. Crucial amplitude limitation

The Wilson-line phase barrier relative to the full positive
radion potential is

\[
\frac{\Delta V_\theta}{V(\theta=\pi)}
=
\frac{P(x,0)-P(x,\pi)}{U_r(x,\pi)}.
\]

Although the normalized angular shape becomes more accurately H4,
the absolute phase-dependent contribution is exponentially
suppressed as x grows.

For r=0.01, it decreases from approximately 4.67% at the beginning
of the selected interval to a negligible value at its upper end.
The quasi-tracker duration while this phase barrier remains above
1% of the full potential is only about 0.43 e-folds. Above 0.1%,
the duration is about 0.88 e-folds.

Thus the radion sector may approximately track radiation for a
longer interval than the H4-sensitive Wilson-line contribution
remains dynamically significant.

This distinction is essential: a radiation-like total radion
energy density does not imply that the H4 phase-dependent part
itself scales as a^-4.

## 7. Interpretation

The small-r extension identifies a nonempty parameter region where:

- the radion potential is positive;
- the normalized Wilson-line profile is uniformly close to H4;
- the local canonical potential is close to exponential;
- the local exponential slope admits a radiation tracker.

This is a stronger compatibility result than the earlier r>=0.25
stabilized-minimum scan.

It is not yet a cosmological solution. The next step must integrate
the full FRW system, test whether the field follows the local
tracker, and track the phase-dependent energy fraction along the
trajectory. The full trajectory must also be checked against
radiation-era bounds, including BBN and CMB constraints.

The one-loop Wilson-line term remains a four-dimensional effective
potential. The scan does not prove that the phase-dependent
correction itself is a separately conserved radiation fluid.

## References

- Y. Abe, T. Inami, Y. Kawamura and Y. Koyama, Radion stabilization
  in the presence of a Wilson line phase, PTEP 2014, 073B04,
  especially Eqs. (2), (6), (12), (14), (24)-(27):
  https://doi.org/10.1093/ptep/ptu097
- E. J. Copeland, A. R. Liddle and D. Wands, Exponential potentials
  and cosmological scaling solutions, Phys. Rev. D 57, 4686 (1998):
  https://doi.org/10.1103/PhysRevD.57.4686
