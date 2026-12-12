# Wilson-line Casimir potential versus the H4 angular invariant

**Date:** 2026-12-12

## 1. Motivation

A Wilson-line phase on a compact internal circle is a genuine
gauge-invariant angular degree of freedom. It is therefore a
natural candidate to compare with the angle theta appearing in
the H4 trace defect.

No identification of the two angles is assumed. This is a
functional-form test of the simplest candidate.

## 2. H4 angular dependence

The exact H4 invariant is

\[
I_m(\theta)=
-16\frac{3^{m-1}+1}{3^{m+1}+3}
\sin^2\left(\frac{\theta}{2}\right).
\]

Define

\[
A_m=16\frac{3^{m-1}+1}{3^{m+1}+3}.
\]

Then

\[
I_m(\theta)=-A_m\sin^2(\theta/2),
\qquad
\frac{I_m(\theta)}{I_m(\pi)}
=\sin^2(\theta/2).
\]

The normalized angular shape is independent of the refinement
level m. The m-dependence occurs only in the amplitude A_m.

## 3. Wilson-line one-loop potential

For a charged field on a five-dimensional spacetime with an
additional circle, a Wilson-line phase shifts the Kaluza-Klein
spectrum. The one-loop radion/Wilson-line effective potential
contains polylogarithms. For a massless charged contribution,
the phase-dependent part is proportional, up to an overall
statistics and normalization factor, to

\[
\operatorname{Re}\operatorname{Li}_5(e^{i\theta})
=\sum_{n=1}^{\infty}\frac{\cos(n\theta)}{n^5}.
\]

Subtracting the value at theta=0 gives the nonnegative shape

\[
F_5(\theta)
=\zeta(5)-\operatorname{Re}\operatorname{Li}_5(e^{i\theta})
=\sum_{n=1}^{\infty}\frac{1-\cos(n\theta)}{n^5}.
\]

Normalize it by its value at theta=pi:

\[
W_5(\theta)=\frac{F_5(\theta)}{F_5(\pi)}.
\]

The normalization removes the overall one-loop coefficient and
the radion-dependent amplitude. The remaining comparison is
purely angular.

## 4. Exact mismatch

The relevant special values are

\[
F_5(\pi)=\frac{31}{16}\zeta(5),
\]

and

\[
F_5(\pi/2)=\frac{527}{512}\zeta(5).
\]

Therefore

\[
W_5(\pi/2)=\frac{17}{32},
\qquad
H_4(\pi/2)=\frac12.
\]

Thus

\[
W_5(\pi/2)-H_4(\pi/2)=\frac1{32}.
\]

The mismatch is exact, not a numerical fitting artifact.

The Fourier structures also differ:

- H4 has only the first cosine harmonic:
  \[
  \sin^2(\theta/2)=\frac12-\frac12\cos\theta.
  \]
- The single-field Wilson-line potential contains all harmonics:
  \[
  \sum_{n=1}^{\infty}\frac{\cos(n\theta)}{n^5}.
  \]

A theta-independent counterterm cannot remove the higher
harmonics.

## 5. Numerical verification

The script `wilson_line_h4_shape_test_2026-12-12.py` evaluates
the convergent Fourier series and compares the normalized shapes
on theta in [0, pi] for m = 1, 2, 3, 5 and 10.

The CSV contains the raw H4 invariant, normalized H4 profile,
normalized Wilson-line profile and their difference.

## 6. Conclusion and scope

The simplest one-loop Wilson-line Casimir contribution from a
single massless charged field does not reproduce the exact H4
angular dependence.

This is a restricted functional-form obstruction. It does not
exclude:

- several fields with different charges and statistics;
- nontrivial representations or boundary conditions;
- interacting or non-minimal field operators;
- a spectral operator whose heat-kernel coefficients are
  constructed from the H4 refinement data.

Any such extension must derive its spectrum and multiplicities
from a specified action. Tuning Fourier coefficients to reproduce
H4 after the fact would not constitute a physical derivation.

A separate issue is the radion: at fixed compactification radius,
the Casimir contribution is a four-dimensional effective
potential, not automatically a radiation fluid. The radion
equation and its stress tensor must be included.

## References

- Y. Abe, T. Inami, Y. Kawamura and Y. Koyama,
  Radion stabilization in the presence of a Wilson line phase,
  PTEP 2014, 073B04:
  https://doi.org/10.1093/ptep/ptu097
- Y. Sakamura, Quantum Vacuum Energy and Geometry of the Extra
  Dimension, PTEP 2026, 063B01:
  https://doi.org/10.1093/ptep/ptag078
