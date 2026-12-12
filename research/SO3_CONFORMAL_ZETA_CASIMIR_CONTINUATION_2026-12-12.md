# Conformal SO(3) spectral zeta: analytic continuation to the Casimir point

**Date:** 2026-12-12

## 1. Geometry and conformal operator

SO(3) is diffeomorphic to RP3. Choose the bi-invariant metric
normalization for which the scalar Laplacian spectrum is

\[
\lambda_j=j(j+1),\qquad d_j=(2j+1)^2,\qquad j=0,1,\ldots.
\]

This is the round RP3 metric of radius 2, obtained as the
antipodal quotient of the radius-2 three-sphere with only
even-degree spherical harmonics retained.

The scalar curvature is

\[
R_3=\frac{6}{2^2}=\frac32.
\]

Consider a four-dimensional Einstein-static spacetime
\(\mathbb R\times RP^3\). Its scalar curvature is \(R_4=3/2\).
For a four-dimensional conformally coupled scalar,

\[
\xi_4=\frac16.
\]

The spatial operator is consequently

\[
P=-\Delta+\xi_4R_4
=-\Delta+\frac14,
\]

with eigenvalues

\[
\lambda_j^{\rm conf}
=j(j+1)+\frac14
=(j+\tfrac12)^2.
\]

This is a specified conformal scalar model. It is not the same
operator as the unshifted Laplacian used in the preceding
positive-s heat-kernel and Mellin-profile calculations.

## 2. Ordinary scalar Casimir energy

The ordinary scalar spectral zeta function is

\[
\zeta_P(s)
=\sum_{j=0}^{\infty}(2j+1)^2
(j+\tfrac12)^{-2s}.
\]

Since \(2j+1=2(j+\tfrac12)\),

\[
\zeta_P(s)=4\zeta_H(2s-2,\tfrac12).
\]

Using

\[
\zeta_H(s,\tfrac12)=(2^s-1)\zeta_R(s),
\]

one obtains

\[
\zeta_P(-\tfrac12)
=4\zeta_H(-3,\tfrac12)
=-\frac7{240}.
\]

The zeta-regularized zero-point energy is

\[
E_{\rm Cas}=\frac12\zeta_P(-\tfrac12)
=-\frac7{480},
\]

in the radius-2 metric normalization. For a general overall
length scale, the energy scales inversely with that length.

This is a negative Casimir energy on RP3. It contains no
continuous angular parameter theta and therefore does not by
itself generate the H4 angular profile.

## 3. Equivariant trace diagnostic

Let \(L_{U(\theta)}\) act by left translation on functions on SO(3).
Its trace in the spin-j sector is

\[
\operatorname{Tr}_{V_j\otimes V_j^*} L_{U(\theta)}
=(2j+1)\chi_j(U(\theta)).
\]

Define the equivariant zeta defect

\[
Z_{\rm eq}(s,\theta)
=
\operatorname{Tr}\left[(1-L_{U(\theta)})P^{-s}\right].
\]

Its series is

\[
Z_{\rm eq}(s,\theta)
=
\sum_{j=0}^{\infty}
(2j+1)\left[(2j+1)-\chi_j(U(\theta))\right]
(j+\tfrac12)^{-2s}.
\]

This is a group-element-inserted trace. It is not the ordinary
scalar spectral zeta function and is not automatically a
physical Wilson-line potential or Casimir energy.

## 4. Analytic continuation at s = -1/2

Set \(n=j+\tfrac12\) and \(x=\theta/2\). The SU(2) character is

\[
\chi_j(U(\theta))=\frac{\sin(n\theta)}{\sin x}.
\]

Therefore, at the Casimir spectral point,

\[
Z_{\rm eq}(-\tfrac12,\theta)
=
4\sum_{j=0}^{\infty}n^3
-\frac{2}{\sin x}
\sum_{j=0}^{\infty}n^2\sin(n\theta),
\]

where both sums are understood by analytic continuation.

The first sum is

\[
4\zeta_H(-3,\tfrac12)=-\frac7{240}.
\]

For the second, begin with the Abel-regulated generating function

\[
\sum_{j=0}^{\infty}
r^j(j+\tfrac12)^2e^{i(j+\tfrac12)\theta}
=
e^{i\theta/2}
\frac{1+6re^{i\theta}+r^2e^{2i\theta}}
{4(1-re^{i\theta})^3}.
\]

Taking the imaginary part and then the limit \(r\to1^-\)
gives

\[
\operatorname{AC}\sum_{j=0}^{\infty}
(j+\tfrac12)^2\sin((j+\tfrac12)\theta)
=
-\frac{2-\sin^2(\theta/2)}
{8\sin^3(\theta/2)}
\]

for \(0<\theta\le\pi\).

Consequently,

\[
\boxed{
Z_{\rm eq}(-\tfrac12,\theta)
=
-\frac7{240}
+
\frac{2-\sin^2(\theta/2)}
{4\sin^4(\theta/2)}.
}
\]

The angularly dependent term is

\[
F(\theta)=
\frac{2-\sin^2(\theta/2)}
{4\sin^4(\theta/2)}.
\]

At the two reference angles,

\[
F(\pi)=\frac14,\qquad F(\pi/2)=\frac32.
\]

Hence

\[
\frac{F(\pi/2)}{F(\pi)}=6,
\]

whereas the normalized H4 profile has value

\[
\sin^2(\pi/4)=\frac12.
\]

The analytic continuation of this equivariant trace therefore
does not reproduce the H4 angular profile. Moreover,
\(F(\theta)\sim8/\theta^4\) as theta approaches zero, unlike
the H4 profile, which vanishes quadratically.

## 5. Interpretation

Three distinct mathematical objects must remain separate:

1. The ordinary spectral zeta function of the conformal scalar,
   which gives the negative RP3 Casimir energy.
2. The equivariant zeta defect with a left-translation insertion,
   whose analytic continuation has the explicit angular
   dependence derived above.
3. The positive-s inverse spectral moments of the unshifted
   SO(3) heat-kernel defect, whose large-s limit is H4.

The third object has a controlled H4 limit. The second does not
have the H4 profile at the Casimir point. The first has no
continuous theta dependence.

The calculation therefore does not identify a physical H4
source. It shows that the positive-s heat-kernel limit cannot
be relabelled as a Casimir energy.

A physical compactification model would need to derive the
phase-dependent eigenvalue shifts from its covariant field
operator and boundary conditions. A group-element insertion
alone does not establish that physics.

Also, this is a four-dimensional scalar on a spacetime whose
spatial section is RP3. An internal SO(3) factor in a
higher-dimensional Kaluza-Klein model would have a different
spacetime dimension, conformal coupling, radion sector and
stress tensor.

## References

- SO(3) = RP3 and the integer-spin Laplacian spectrum:
  https://aif.centre-mersenne.org/item/10.5802/aif.3329.pdf
- Four-dimensional conformal scalar coupling and the
  Einstein-static S3 spectrum:
  https://empg.maths.ed.ac.uk/Activities/STS/ABJM/lectures.pdf
- H. D. Fegan, The fundamental solution of the heat equation
  on a compact Lie group, J. Differential Geometry 18 (1983):
  https://doi.org/10.4310/jdg/1214438176
