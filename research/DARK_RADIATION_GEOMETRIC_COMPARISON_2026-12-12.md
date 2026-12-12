# H4 correction and the braneworld dark-radiation comparison

**Date:** 2026-12-12

## 1. Pass-1 background equation

For a fixed refinement level and angle, the current model uses a
constant multiplier q_m:

\[
E_q^2(a)=
\Omega_m a^{-3}
+(\Omega_\nu+q_m\Omega_\gamma)a^{-4}
+\Omega_\Lambda(q_m),
\]

where flatness and the fixed present-day Hubble parameter impose

\[
\Omega_\Lambda(q_m)
=1-\Omega_m-\Omega_\nu-q_m\Omega_\gamma.
\]

Relative to q=1,

\[
\Delta E^2(a)
=(q_m-1)\Omega_\gamma(a^{-4}-1).
\]

The constant term is required because the code preserves E(1)=1.

## 2. Exact mapping to a dark-radiation background term

A flat low-energy braneworld Friedmann equation can contain a term

\[
H^2=\ldots+\frac{C_{\rm bulk}}{a^4}
+\frac{\Lambda_4}{3}.
\]

At the level of the homogeneous background, the Pass-1 difference
can be represented by

\[
\frac{C_{\rm bulk}}{H_0^2}
=(q_m-1)\Omega_\gamma
=\epsilon I_m(\theta)\Omega_\gamma,
\]

together with

\[
\frac{\Delta\Lambda_4}{3H_0^2}
=-\frac{C_{\rm bulk}}{H_0^2}.
\]

Thus the exact Pass-1 comparison is not a pure a^-4 term alone:
it also requires the corresponding cosmological-constant shift.

The numerical identities are checked at z=0, z=10 and z=z_star by
`dark_radiation_comparison_2026-12-12.py`.

## 3. Sign test

The exact H4 invariant is nonpositive:

\[
-\frac83\le I_m(\theta)\le0.
\]

Therefore, for epsilon > 0 and nonzero invariant,

\[
C_{\rm bulk}<0.
\]

In the standard flat Schwarzschild-AdS braneworld construction,
the dark-radiation coefficient is associated with the bulk
black-hole mass parameter. Maartens and Koyama use nonnegative mass
to avoid a naked singularity. Their review notes a restricted
negative-mass possibility for hyperbolic spatial curvature K=-1;
that exception does not apply to the spatially flat Pass-1 model.

Consequently, the ordinary regular flat Schwarzschild-AdS dark-
radiation branch does not directly realize the epsilon > 0 sign.

For epsilon < 0, the coefficient is positive, so this particular
sign obstruction is absent. That is not a derivation of the H4
mechanism and does not establish an observationally viable model.

## 4. Additional structural differences

The Randall-Sundrum Friedmann equation also contains a high-energy
quadratic density correction, proportional to rho^2/lambda. The
Pass-1 equation does not. A comparison would therefore require the
braneworld low-energy regime or an independent demonstration that
this term is negligible.

The projected bulk Weyl tensor is nonlocal from the brane
perspective. Its perturbations and anisotropic stresses are not
determined by the homogeneous four-dimensional Friedmann equation
alone. A background-level match cannot establish equality of the
perturbation theories.

No identification is made between the H4 refinement index and the
bulk black-hole mass parameter. They are distinct quantities.

## 5. Research conclusion

The braneworld dark-radiation term is a genuine covariant geometric
example with the same a^-4 background scaling. It provides a useful
comparison and a sign test, but it is not currently an identified
physical origin of the H4 invariant.

The positive-epsilon branch fails the sign/regularity test for the
standard spatially flat Schwarzschild-AdS bulk interpretation.
Other modified-gravity or higher-dimensional mechanisms remain
open, but must be derived from their own action and field equations.

## References

- R. Maartens and K. Koyama, Brane-World Gravity,
  Living Reviews in Relativity 13, 5 (2010):
  https://link.springer.com/article/10.12942/lrr-2010-5

- M. Minamitsuji and M. Sasaki, Local conservation law and dark
  radiation in cosmological braneworld, Physical Review D 70,
  044021 (2004):
  https://doi.org/10.1103/PhysRevD.70.044021
