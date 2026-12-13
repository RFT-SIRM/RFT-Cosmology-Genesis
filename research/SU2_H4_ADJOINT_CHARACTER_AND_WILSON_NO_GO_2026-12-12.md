# H4 as an SU(2) adjoint-character defect and a finite-representation obstruction

**Date:** 2026-12-12

## 1. Holonomy convention

Use the fundamental SU(2) holonomy

\[
U(\theta)=
\begin{pmatrix}
e^{i\theta/2}&0\\
0&e^{-i\theta/2}
\end{pmatrix}.
\]

In the spin-one (adjoint) representation its eigenvalues are
\(e^{i\theta},1,e^{-i\theta}\). Hence

\[
\chi_1(U(\theta))=1+2\cos\theta.
\]

It follows exactly that

\[
3-\chi_1(U(\theta))
=2(1-\cos\theta)
=4\sin^2(\theta/2).
\]

## 2. Exact H4 identity

The formalized H4 invariant is

\[
I_m(\theta)=
-16\frac{3^{m-1}+1}{3^{m+1}+3}
\sin^2(\theta/2).
\]

Therefore

\[
\boxed{
I_m(\theta)=
-4\frac{3^{m-1}+1}{3^{m+1}+3}
\left(3-\chi_1(U(\theta))\right).
}
\]

The normalized angular profile is

\[
\frac{I_m(\theta)}{I_m(\pi)}
=\frac{3-\chi_1(U(\theta))}{4}.
\]

This is an exact character identity. It identifies the angular dependence
with the adjoint-character deficit; it does not yet identify a physical
Wilson-line field or a compactification mechanism.

## 3. Standard one-loop winding potential

For a massless field on a five-dimensional spacetime with an additional
circle, the one-loop Wilson-line potential has a winding expansion with
kernel \(1/n^5\). A five-dimensional SU(2) gauge-theory example is
derived explicitly by Irges and Knechtli, arXiv:hep-lat/0609045,
Appendix A.1, equations (A.13)-(A.29).

For an integer-spin representation j, the character is

\[
\chi_j(U(\theta)^n)
=1+2\sum_{w=1}^{j}\cos(nw\theta).
\]

Consider a finite collection of such contributions, with arbitrary
real signed coefficients \(c_j\):

\[
V(\theta)=
\sum_{j=1}^{J}c_j
\sum_{n=1}^{\infty}
\frac{\chi_j(U(\theta)^n)-\chi_j(1)}{n^5}.
\]

The subtraction changes only the phase-independent constant.

Define the cumulative weight coefficient

\[
C_w=\sum_{j=w}^{J}c_j.
\]

The coefficient of \(\cos(k\theta)\) is

\[
a_k=
\frac{2}{k^5}
\sum_{\substack{w\mid k\\1\leq w\leq J}}
w^5C_w.
\]

## 4. Prime-harmonic obstruction

The H4 character deficit has one nonconstant harmonic only:
\[
3-\chi_1(U(\theta))=2-2\cos\theta.
\]

Thus a potential proportional to the H4 profile requires a nonzero
first harmonic and vanishing coefficients for every \(k\geq2\).

If the first harmonic is nonzero, then \(C_1\ne0\). Choose a prime
\(p>J\). Among the positive integer weights \(w\leq J\), only
\(w=1\) divides p. Consequently,

\[
a_p=\frac{2C_1}{p^5}\ne0.
\]

This contradicts the required absence of higher harmonics.

Therefore no finite sum of the standard massless \(n^{-5}\)
one-loop winding contributions from integer-spin SU(2)
representations can produce an exact pure H4 angular profile.
The result permits arbitrary real signed coefficients and therefore
includes cancellations between bosonic and fermionic contributions.

The companion Python script illustrates the proof using exact rational
arithmetic: it cancels harmonics 2 through J and verifies that the
first prime harmonic above J remains exactly \(2/p^5\).

## 5. Scope and limitations

The statement is restricted to:

- a single circle with the standard one-loop \(n^{-5}\) winding kernel;
- a finite set of integer-spin SU(2) representations;
- the holonomy convention specified in Section 1;
- coefficients independent of the winding number.

It does not rule out half-integer representations, twisted boundary
conditions, massive fields with different winding kernels, interacting
or higher-loop determinants, non-circle compact spaces, infinite
spectra, or an operator constructed directly from the refinement
geometry.

In particular, it is not a no-go theorem for every possible SU(2)
spectral mechanism. It identifies precisely why the ordinary finite
integer-spin Hosotani one-loop construction does not directly yield H4.

## 6. Research implication

The H4 trace defect already has an exact representation-theoretic
form. The remaining physical problem is not to fit its angular
dependence with arbitrary fields. It is to derive a spectral operator
whose determinant or regularized trace produces the required
character deficit without the unwanted standard winding tower.

Such a construction must specify the operator, its spectrum,
multiplicities, boundary conditions, regularization and the resulting
four-dimensional stress tensor.

## References

- N. Irges and F. Knechtli, Lattice Gauge Theory Approach to
  Spontaneous Symmetry Breaking from an Extra Dimension,
  arXiv:hep-lat/0609045, Appendix A.1:
  https://arxiv.org/abs/hep-lat/0609045
- Y. Abe, T. Inami, Y. Kawamura and Y. Koyama, Radion stabilization
  in the presence of a Wilson line phase, PTEP 2014, 073B04:
  https://doi.org/10.1093/ptep/ptu097
