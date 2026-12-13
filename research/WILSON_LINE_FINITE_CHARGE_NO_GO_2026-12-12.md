# Finite-charge Wilson-line obstruction for the H4 angular profile

**Date:** 2026-12-12

## 1. Setup

For a massless field on a five-dimensional spacetime with a
periodic extra circle, the one-loop Wilson-line effective
potential contains a term proportional to

\[
\operatorname{Re}\operatorname{Li}_5(e^{ir\theta}),
\]

where r is the integer U(1) charge after normalization by the
minimal charge. Bosonic and fermionic contributions can have
opposite signs.

Consider the most general finite sum in this class:

\[
V(\theta)=
\sum_{r\in Q}c_r
\operatorname{Re}\operatorname{Li}_5(e^{ir\theta}),
\]

where Q is a finite set of positive integers and c_r are
arbitrary real coefficients. This deliberately allows more
freedom than physical integer multiplicities.

The phase-independent part of the potential is irrelevant to
the comparison.

## 2. Fourier coefficients

Using

\[
\operatorname{Re}\operatorname{Li}_5(e^{ir\theta})
=\sum_{n=1}^{\infty}\frac{\cos(nr\theta)}{n^5},
\]

the coefficient of cos(k theta) is

\[
a_k=\frac{1}{k^5}
\sum_{\substack{r\in Q\\r\mid k}}c_r r^5.
\]

The H4 invariant requires, up to an overall amplitude and a
theta-independent additive constant,

\[
\sin^2(\theta/2)=\frac12-\frac12\cos\theta.
\]

Thus a nonzero first harmonic is required and every harmonic
k >= 2 must vanish.

## 3. Exact finite-support obstruction

Let R be the largest charge in Q. If charge 1 is absent,
the first harmonic vanishes, so assume c_1 != 0.

Choose a prime p > R. Since Q is finite, the only charge in Q
that divides p is r = 1. Therefore

\[
a_p=\frac{c_1}{p^5}\ne0.
\]

This contradicts the requirement that all higher harmonics
vanish.

Therefore no finite set of standard massless periodic
five-dimensional Wilson-line contributions with integer
charges can produce an exact pure first-harmonic profile.

The argument permits arbitrary signed real c_r. It is not
restricted to positive bosonic coefficients or to a particular
finite particle multiplicity.

## 4. Exact cancellation experiment

The accompanying script chooses charges 1 through N and
constructs rational coefficients recursively to cancel every
harmonic k = 2,...,N while preserving a_1 = 1.

It then selects a prime p > N. The remaining coefficient is
exactly

\[
a_p=\frac{1}{p^5}.
\]

All calculations use Python rational arithmetic. The CSV stores
the exact numerator and denominator of each constructed weight,
together with the prime witness.

This experiment illustrates the theorem; it is not needed for
the proof itself.

## 5. Scope

The result applies to finite sums of the massless Li5 Wilson-line
contributions described above. It does not establish a no-go for:

- massive fields, whose potentials contain additional
  mass-dependent Li4 and Li3 terms;
- non-periodic or twisted boundary conditions;
- non-Abelian holonomies and more general representation data;
- interacting or higher-loop effective actions;
- compact spaces other than a circle;
- operators derived directly from the H4 refinement geometry.

A theta-dependent counterterm chosen to cancel the unwanted
harmonics would insert the desired profile independently and
would not derive it from the finite field spectrum.

The result therefore rules out a specific finite-field
construction, not the entire possibility of a physical
spectral origin for H4.

## Reference

- Y. Abe, T. Inami, Y. Kawamura and Y. Koyama,
  Radion stabilization in the presence of a Wilson line phase,
  Progress of Theoretical and Experimental Physics 2014,
  073B04:
  https://doi.org/10.1093/ptep/ptu097
