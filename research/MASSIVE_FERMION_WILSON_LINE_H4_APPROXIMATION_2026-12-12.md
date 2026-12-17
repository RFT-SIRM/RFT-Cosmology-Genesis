# Massive Wilson-line fermion as a controlled H4 profile approximation

**Date:** 2026-12-12

## 1. Physical setup

Consider a five-dimensional theory on M4 x S1 with a charged
massive field and a background U(1) Wilson-line phase theta.
Let L be the circumference of the circle and phi the radion
variable in the convention of Abe et al.

The dimensionless mass-radius parameter is

$$
x=Lm\phi^{1/3}.
$$

For the massive one-loop contribution, Abe et al. derive

$$
V^{\rm eff}(m,\theta)
=-\frac{3}{4\pi^2\phi^2L^4}
\operatorname{Re}\left[
\operatorname{Li}_5(e^{-x+i\theta})
+x\operatorname{Li}_4(e^{-x+i\theta})
+\frac{x^2}{3}\operatorname{Li}_3(e^{-x+i\theta})
\right].
$$

The formula follows from the shifted KK spectrum and the
Euclidean momentum integral. Their field-counting convention
assigns +2 to a complex scalar and -4 to a 5D Dirac fermion.
Thus the Dirac-fermion contribution has the opposite sign to
the complex scalar contribution.

For one unit-charge 5D Dirac fermion, subtracting the value at
theta = 0 gives

$$
\Delta V_\psi(\theta)
=-\frac{3}{\pi^2\phi^2L^4}F_x(\theta),
$$

where

$$
F_x(\theta)=\sum_{n=1}^{\infty}
a_n(x)(1-\cos(n\theta)),
$$

and

$$
a_n(x)=
\frac{e^{-nx}}{n^5}
\left(1+nx+\frac{n^2x^2}{3}\right).
$$

The sign is negative, matching the sign of the H4 correction
for positive epsilon.

## 2. Relation to H4

The exact H4 invariant can be written as

$$
I_m(\theta)=-A_m\sin^2(\theta/2),
$$

with

$$
A_m=16\frac{3^{m-1}+1}{3^{m+1}+3}.
$$

The normalized massive Wilson-line profile is

$$
H_x(\theta)=\frac{F_x(\theta)}{F_x(\pi)}.
$$

For x > 0, all coefficients a_n(x) are positive. The first
winding dominates as x increases, so

$$
\lim_{x\to\infty}H_x(\theta)
=\sin^2(\theta/2)
$$

uniformly on [0, pi].

Unlike the massless Li5 case, massive fields provide an
exponential control parameter for the suppression of higher
harmonics.

## 3. Uniform approximation bound

Write

$$
F_x(\theta)=a_1(x)(1-\cos\theta)
\left[1+r_x(\theta)\right],
$$

where

$$
r_x(\theta)=
\sum_{n=2}^{\infty}
\frac{a_n(x)}{a_1(x)}
\frac{1-\cos(n\theta)}{1-\cos\theta}.
$$

The elementary inequality

$$
|\sin(nu)|\le n|\sin u|
$$

implies

$$
0\le r_x(\theta)\le
B(x),
\qquad
B(x)=\sum_{n=2}^{\infty}
n^2\frac{a_n(x)}{a_1(x)}.
$$

Since the value at theta = pi also has a nonnegative correction,

$$
\boxed{
\sup_{\theta\in[0,\pi]}
\left|H_x(\theta)-\sin^2(\theta/2)\right|
\le B(x).
}
$$

For x large, the leading term is

$$
B(x)\sim\frac12e^{-x}.
$$

Thus the normalized H4 approximation improves exponentially
with the mass-radius parameter.

The script computes B(x) and bounds its remaining infinite tail
using a geometric ratio estimate. It separately bounds the
profile error introduced by truncating the Fourier series.

## 4. Numerical results

The calculation uses 2001 equally spaced phases on [0, pi].

Representative values:

| x | Maximum sampled profile error | Uniform bound |
|---:|---:|---:|
| 3 | 4.2235e-3 | 1.7395e-2 |
| 4 | 1.6802e-3 | 6.7950e-3 |
| 5 | 6.5127e-4 | 2.6158e-3 |
| 6 | 2.4869e-4 | 9.9629e-4 |
| 8 | 3.5366e-5 | 1.4150e-4 |
| 10 | 4.9389e-6 | 1.9756e-5 |
| 12 | 6.8304e-7 | 2.7322e-6 |

The first winding coefficient is

$$
a_1(x)=e^{-x}(1+x+x^2/3).
$$

It decreases as x grows. The shape becomes more accurate while
the absolute one-loop amplitude is suppressed. The CSV records
both quantities, so shape accuracy is not confused with
amplitude generation.

## 5. Amplitude condition

If N_D identical 5D Dirac fermions contribute, the phase
difference at theta = pi has magnitude

$$
|\Delta V_\psi(\pi)|
=
\frac{3N_D}{\pi^2\phi^2L^4}F_x(\pi).
$$

A provisional amplitude match to the H4 target would require

$$
\frac{3N_D}{\pi^2\phi^2L^4}F_x(\pi)
=
\epsilon A_m\rho_{\gamma,0}.
$$

This equation is a necessary normalization condition, not a
prediction. A physical model must determine L, phi, the fermion
mass, multiplicities and the radion dynamics independently.

The H4 refinement amplitude A_m has not been derived from this
5D field theory.

## 6. Crucial cosmological limitation

At fixed radion and fixed Wilson-line phase, the one-loop
potential is a four-dimensional vacuum potential. Its stress
tensor has

$$
p=-\rho,
$$

not the radiation equation of state p = rho/3.

Therefore this mechanism can reproduce the H4 angular shape
approximately, but it does not by itself reproduce the
Pass-1 effective source scaling a^-4.

A viable cosmological realization would require dynamical
radion/Wilson-line evolution or an additional covariant
mechanism. Its equations must establish the energy-exchange
identity, solve the modulus equations and demonstrate
stability.

Abe et al. explicitly study the coupled radion/Wilson-line
effective potential and show that additional field content,
including neutral fermions, matters for radion stabilization.

## 7. Scope

This is a controlled one-loop angular-profile comparison in a
specified 5D field-theory setup. It does not establish:

- a completed H4-derived five-dimensional action;
- a derivation of the refinement amplitude A_m;
- a radiation-like cosmological stress tensor;
- radion stabilization for the proposed H4 identification;
- an observationally viable cosmological model.

It extends the earlier massless Wilson-line test: massive
fields suppress higher winding harmonics exponentially, but
do not remove them exactly at finite x.

## Reference

- Y. Abe, T. Inami, Y. Kawamura and Y. Koyama,
  Radion stabilization in the presence of a Wilson line phase,
  PTEP 2014, 073B04, equations (7)-(12):
  https://doi.org/10.1093/ptep/ptu097
