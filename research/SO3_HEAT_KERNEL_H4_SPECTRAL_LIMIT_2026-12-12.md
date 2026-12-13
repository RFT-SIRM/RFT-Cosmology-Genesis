# H4 as the lowest nontrivial SO(3) heat-kernel character defect

**Date:** 2026-12-12

## 1. Motivation

The exact H4 angular profile is the adjoint-character deficit of
SU(2), equivalently the spin-one character of SO(3).

The standard heat kernel on a compact group has a character
expansion. On SO(3), only integer spins occur. With the Laplacian
normalization

\[
-\Delta_{SO(3)}\chi_j=j(j+1)\chi_j,
\]

the heat kernel from the identity is

\[
K_t(U)=
\sum_{j=0}^{\infty}
(2j+1)e^{-tj(j+1)}\chi_j(U).
\]

This character expansion and the SO(3) Casimir eigenvalue are
standard; see Kawamoto, Nielsen and Sato, Section 5.1,
equations (5.6)-(5.13).

Define the heat-kernel defect after removing the singlet:

\[
D_t(\theta)=K_t(I)-K_t(U(\theta))
=
\sum_{j=1}^{\infty}
(2j+1)e^{-tj(j+1)}
\left[(2j+1)-\chi_j(U(\theta))\right].
\]

For integer spin,

\[
\chi_j(U(\theta))
=1+2\sum_{w=1}^{j}\cos(w\theta).
\]

Therefore each defect term is nonnegative:

\[
d_j(\theta)
=(2j+1)-\chi_j(U(\theta))
=4\sum_{w=1}^{j}\sin^2(w\theta/2).
\]

## 2. Leading adjoint sector

For j = 1,

\[
d_1(\theta)=3-\chi_1(U(\theta))
=4\sin^2(\theta/2).
\]

The first nontrivial heat-kernel contribution is thus

\[
D_t(\theta)=
3e^{-2t}\,4\sin^2(\theta/2)
+\sum_{j=2}^{\infty}
(2j+1)e^{-tj(j+1)}d_j(\theta).
\]

The next eigenvalue is j(j+1)=6, so the first correction is
suppressed relative to the adjoint sector by e^{-4t}.

Define the normalized profile

\[
H_t(\theta)=\frac{D_t(\theta)}{D_t(\pi)}.
\]

Then

\[
\lim_{t\to\infty}H_t(\theta)=\sin^2(\theta/2)
\]

uniformly on [0, pi].

This makes H4 the lowest nontrivial spectral character profile
of the SO(3) group heat kernel after removal of the trivial sector.

## 3. Uniform error bound

For every positive integer w,

\[
|\sin(wx)|\le w|\sin x|.
\]

Consequently,

\[
\frac{d_j(\theta)}{d_1(\theta)}
=
\sum_{w=1}^{j}
\frac{\sin^2(w\theta/2)}
{\sin^2(\theta/2)}
\le
\sum_{w=1}^{j}w^2
=
\frac{j(j+1)(2j+1)}6.
\]

Write

\[
D_t(\theta)
=3e^{-2t}d_1(\theta)(1+r_t(\theta)).
\]

The nonnegative correction satisfies

\[
0\le r_t(\theta)\le B(t),
\]

where

\[
B(t)=
\sum_{j=2}^{\infty}
\frac{(2j+1)^2j(j+1)}{18}
e^{-t(j(j+1)-2)}.
\]

Since d_1(theta)/d_1(pi) = sin^2(theta/2),

\[
H_t(\theta)
=\sin^2(\theta/2)
\frac{1+r_t(\theta)}{1+r_t(\pi)}.
\]

Both r_t(theta) and r_t(pi) lie in [0,B(t)], so

\[
\boxed{
\sup_{\theta\in[0,\pi]}
|H_t(\theta)-\sin^2(\theta/2)|
\le B(t).
}
\]

At large t,

\[
B(t)=\frac{25}{3}e^{-4t}+O(e^{-10t}).
\]

The first omitted term in the heat-kernel calculation is
bounded separately. For t >= 0.75, the sum after j=60 is
less than 10^-1203. The tail of B(t) after j=100 is less than
10^-3314. These estimates follow from polynomial bounds on
the positive summands and a geometric ratio bound.

## 4. Numerical results

The script `so3_heat_kernel_h4_limit_2026-12-12.py` evaluates
the normalized heat-kernel defect on 2001 equally spaced angles
in [0, pi], for t from 0.75 to 6.0.

Representative values:

| t | Maximum sampled profile error | Uniform analytic bound |
|---:|---:|---:|
| 0.75 | 7.7649e-2 | 4.3308e-1 |
| 1.00 | 2.9719e-2 | 1.5411e-1 |
| 1.50 | 4.1150e-3 | 2.0666e-2 |
| 2.00 | 5.5880e-4 | 2.7956e-3 |
| 3.00 | 1.0240e-5 | 5.1202e-5 |
| 4.00 | 1.8756e-7 | 9.3779e-7 |
| 5.00 | 3.4353e-9 | 1.7176e-8 |
| 6.00 | 6.2919e-11 | 3.1459e-10 |

The CSV contains results for refinement levels m = 1, 2, 3, 5
and 10. The refinement level changes the exact H4 amplitude

\[
A_m=16\frac{3^{m-1}+1}{3^{m+1}+3},
\]

but not its normalized angular profile.

For the regularized H4 amplitude

\[
I_{m,t}(\theta)=-A_m H_t(\theta),
\]

the absolute error from the exact invariant is bounded by
A_m B(t).

## 5. Interpretation and limitations

This is a genuine spectral construction of a regulated class
function from the SO(3) group Laplacian. It explains why the
adjoint character is singled out: it is the lowest nontrivial
integer-spin sector, and higher representations are exponentially
suppressed at large heat time.

It is not yet a physical cosmological mechanism.

In particular:

- t is heat-kernel diffusion time in the spectral regularization.
  It is not cosmic time, scale factor or the refinement level m.
- The factor A_m remains the H4 refinement amplitude. This
  calculation does not derive A_m from the SO(3) spectrum.
- D_t is a heat-kernel character defect, not automatically a
  vacuum energy or a stress-energy tensor.
- No compactification action, radion equation, matter coupling
  or stability analysis has been supplied.
- A physical Casimir calculation would require the full
  higher-dimensional field operator, its complete spectrum,
  boundary conditions and renormalized stress tensor.

Thus this result is a mathematically controlled spectral bridge:
the exact H4 profile is the large-t limit of a canonical
SO(3) heat-kernel defect. It is stronger than a fitted Fourier
ansatz, but does not yet establish the physical origin of the
cosmological correction.

## References

- N. Kawamoto, H. B. Nielsen and N. Sato, Lattice Chern-Simons
  Gravity via Ponzano-Regge Model, arXiv:hep-th/9902165,
  Section 5.1, equations (5.6)-(5.13):
  https://arxiv.org/abs/hep-th/9902165
- J. Cheeger, M. Gromov and M. Taylor, The fundamental solution
  of the heat equation on a compact Riemannian manifold,
  Journal of Differential Geometry 18 (1983), 661-684:
  https://doi.org/10.4310/jdg/1214438176
