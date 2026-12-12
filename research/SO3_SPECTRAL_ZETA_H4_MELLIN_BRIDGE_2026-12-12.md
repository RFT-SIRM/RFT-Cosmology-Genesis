# SO(3) heat-kernel defect and its twisted spectral zeta function

**Date:** 2026-12-12

## 1. Heat-trace interpretation

Let SO(3) carry the bi-invariant metric normalized by

\[
-\Delta\chi_j=j(j+1)\chi_j,
\qquad j=0,1,2,\ldots.
\]

The Peter-Weyl character expansion gives

\[
\operatorname{Tr}(e^{-t\Delta})
=\sum_{j=0}^{\infty}(2j+1)^2e^{-tj(j+1)}.
\]

For the operator of left translation by U(theta),

\[
\operatorname{Tr}(L_{U(\theta)}e^{-t\Delta})
=\sum_{j=0}^{\infty}
(2j+1)\chi_j(U(\theta))e^{-tj(j+1)}.
\]

Their difference removes the trivial representation and is

\[
D_t(\theta)=
\sum_{j=1}^{\infty}
(2j+1)d_j(\theta)e^{-tj(j+1)},
\]

where

\[
d_j(\theta)=(2j+1)-\chi_j(U(\theta)).
\]

This identifies the heat-kernel defect as an identity-minus-twisted
heat-trace difference on the compact group.

## 2. Mellin transform

Define the twisted spectral-zeta defect

\[
\mathcal Z_s(\theta)=
\sum_{j=1}^{\infty}
\frac{(2j+1)d_j(\theta)}{[j(j+1)]^s}.
\]

Using

\[
\int_0^\infty t^{s-1}e^{-\lambda t}\,dt
=\Gamma(s)\lambda^{-s},
\]

one obtains

\[
\boxed{
\mathcal Z_s(\theta)=
\frac{1}{\Gamma(s)}
\int_0^\infty t^{s-1}D_t(\theta)\,dt
}
\]

for Re(s) > 3/2.

Indeed, d_j(theta) <= 4j, so the summand is bounded by a
constant multiple of j^(2-2 Re(s)). The series therefore
converges absolutely in that half-plane.

This is a group-element-twisted spectral-zeta defect, not the
ordinary scalar spectral zeta function of SO(3).

## 3. Exact Fourier decomposition

The character identity gives

\[
d_j(\theta)=
4\sum_{w=1}^j\sin^2(w\theta/2)
=
2\sum_{w=1}^j(1-\cos(w\theta)).
\]

For Re(s) > 3/2, the order of summation can be exchanged:

\[
\mathcal Z_s(\theta)=
\sum_{w=1}^{\infty}b_w(s)(1-\cos(w\theta)),
\]

where

\[
b_w(s)=
2\sum_{j=w}^{\infty}
\frac{2j+1}{[j(j+1)]^s}.
\]

Every coefficient is strictly positive:

\[
b_w(s)>0.
\]

Consequently, every Fourier harmonic survives for finite real
s > 3/2. Thus the finite-s twisted spectral-zeta profile is not
exactly the H4 single-harmonic profile.

This is a useful distinction from the heat-kernel limit: the
heat kernel isolates the lowest representation at large heat
time, whereas its Mellin transform integrates over all heat
times and retains all representations.

## 4. Large-s H4 limit

The first eigenvalue is lambda_1 = 2 and the next is lambda_2 = 6.
Therefore the j = 1 sector dominates the inverse spectral moments
as s tends to infinity.

Since

\[
d_1(\theta)=4\sin^2(\theta/2),
\]

one obtains

\[
\lim_{s\to\infty}
\frac{\mathcal Z_s(\theta)}{\mathcal Z_s(\pi)}
=\sin^2(\theta/2).
\]

The first higher Fourier modes are exponentially suppressed
relative to the first:

\[
\frac{b_2(s)}{b_1(s)}
\sim\frac53\,3^{-s},
\]

and

\[
\frac{b_3(s)}{b_1(s)}
=O(6^{-s}).
\]

## 5. Uniform profile estimate

For 0 <= theta <= pi,

\[
|\sin(w\theta/2)|
\le w|\sin(\theta/2)|.
\]

Hence

\[
\frac{d_j(\theta)}{d_1(\theta)}
\le
\sum_{w=1}^jw^2
=
\frac{j(j+1)(2j+1)}6.
\]

Factor the first spectral contribution:

\[
\mathcal Z_s(\theta)
=3d_1(\theta)2^{-s}(1+r_s(\theta)),
\]

where

\[
0\le r_s(\theta)\le B_s,
\]

and

\[
B_s=
\sum_{j=2}^{\infty}
\frac{(2j+1)^2j(j+1)}{18}
\left(\frac{2}{j(j+1)}\right)^s.
\]

This series converges for s > 5/2. It follows that

\[
\boxed{
\sup_{\theta\in[0,\pi]}
\left|
\frac{\mathcal Z_s(\theta)}{\mathcal Z_s(\pi)}
-\sin^2(\theta/2)
\right|
\le B_s.
}
\]

The leading term is

\[
B_s=\frac{25}{3}3^{-s}+O(6^{-s}).
\]

The accompanying calculation bounds the tail after j = 100000
by comparison with an explicit convergent power integral.

## 6. Numerical results

The script
`so3_spectral_zeta_h4_profile_2026-12-12.py` evaluates the
spectral sum through j = 12000 on 129 angles, independently
rearranges the finite sum into Fourier coefficients, and checks
the uniform analytical bound.

Representative results:

| s | Maximum sampled profile error | Uniform bound |
|---:|---:|---:|
| 3 | 7.4808e-2 | 9.0663e-1 |
| 4 | 2.2468e-2 | 1.4655e-1 |
| 5 | 7.1581e-3 | 3.9840e-2 |
| 6 | 2.3353e-3 | 1.2246e-2 |
| 8 | 2.5538e-4 | 1.2906e-3 |
| 10 | 2.8263e-5 | 1.4168e-4 |
| 15 | 1.1616e-7 | 5.8083e-7 |
| 20 | 4.7800e-10 | 2.3900e-9 |

The profile CSV stores all sampled angles. The summary CSV
stores the uniform bound, truncation estimates and leading
Fourier coefficient ratios.

## 7. Important physical distinction

The convergent series above is defined for Re(s) > 3/2, and the
uniform profile estimate requires s > 5/2. This is a positive
inverse-spectral-moment regime.

It is not yet a Casimir energy or a zeta-regularized determinant.

For a static spatial manifold, the formal zero-point energy is
instead associated with the analytically continued value

\[
E_{\rm Cas}=\frac12\zeta_\Delta(-1/2).
\]

A zeta determinant is associated with the derivative at zero.
These statements require meromorphic continuation and a
renormalization prescription. The appropriate spectral value
also depends on whether SO(3) is the spatial manifold itself or
an internal Kaluza-Klein space.

Thus no physical vacuum-energy claim follows from the
large-positive-s H4 limit. The next physical task is to define
the complete higher-dimensional field operator, determine its
spectrum and multiplicities, and analytically continue the
corresponding one-loop quantity.

## References

- R. S. Laugesen, Spectral Theory of Partial Differential
  Equations, Chapter 15, Lemma 15.1:
  https://publish.illinois.edu/rlaugesen/files/2023/07/595Lectures.pdf
- F. L. Williams, Lectures on zeta functions, L-functions and
  modular forms with some physical applications, MSRI
  Publications 57 (2010), Lecture 7:
  https://library.slmath.org/books/Book57/files/10williams.pdf
- H. D. Fegan, The fundamental solution of the heat equation
  on a compact Lie group, Journal of Differential Geometry 18
  (1983), 659-668:
  https://doi.org/10.4310/jdg/1214438176
