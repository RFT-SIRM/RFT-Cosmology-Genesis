# Dark-radiation background versus acoustic consistency

**Date:** 2026-12-12

## 1. The distinction

The Pass-1 model changes both the radiation contribution to the
background expansion and the photon density used in the baryon-photon
sound speed.

Its baryon-photon inertia ratio is

\[
R_{\rm Pass1}(z)
=\frac{3\Omega_b}
{4q_m\Omega_\gamma(1+z)}.
\]

A geometric Weyl/dark-radiation contribution changes the background
expansion, but it is not an additional physical photon bath. The
ordinary photon density remains unchanged. Consequently,

\[
R_{\rm Weyl}(z)
=\frac{3\Omega_b}
{4\Omega_\gamma(1+z)}.
\]

Thus a background-level identification does not establish equality
of the acoustic models.

## 2. Independent numerical comparison

The script
`dark_radiation_acoustic_split_2026-12-12.py` compares three cases
using the same matter, neutrino and photon reference parameters:

1. Standard background: q = 1.
2. Pass-1: q modifies both H(z) and R(z).
3. Weyl-like background: q modifies H(z), while the physical
   baryon-photon ratio remains standard.

For m = 1, theta = pi and epsilon = 0.01, the exact H4 invariant
gives q = 0.973333333333.

The independently integrated results are approximately:

| Scenario | r_s [Mpc] | chi [Mpc] | theta_s shift |
|---|---:|---:|---:|
| Standard | 144.475249 | 13894.151643 | 0 |
| Pass-1: q in H and R | 144.675157 | 13895.158084 | +0.13112% |
| Weyl background: q in H only | 145.055878 | 13895.158084 | +0.39462% |

The comoving distance chi is identical in the two modified cases,
because their H(z) functions are identical. The sound horizon differs
because the baryon-photon sound speed differs.

This comparison is a reduced background/acoustic calculation. It is
not a recombination calculation or a full Einstein-Boltzmann result.

## 3. Consequence for a braneworld interpretation

The Randall-Sundrum effective Friedmann equation contains a Weyl
dark-radiation term proportional to a^{-4}. In the standard
Schwarzschild-AdS5 construction, the corresponding coefficient is
related to the bulk black-hole mass parameter. The review by
Maartens and Koyama assumes nonnegative bulk mass to avoid a naked
singularity for the spatially flat case; the stated negative-mass
exception applies to hyperbolic spatial curvature K = -1.

For clarity, denote the bulk mass parameter by mu_BH. The cosmological
refinement level remains m; these are unrelated quantities.

The sign mapping for epsilon > 0 gives a negative effective
radiation correction. This does not fit the standard regular,
spatially flat Schwarzschild-AdS5 branch. For epsilon < 0, the
effective dark-radiation sign is positive, but this is only a
necessary sign condition, not a derivation of the H4 coefficient.

The RS Friedmann equation also contains a high-energy rho^2/lambda
correction. A four-dimensional low-energy comparison must state the
regime in which this term is negligible.

## 4. Perturbation-level limitation

The projected Weyl tensor contributes not only an effective
background density but also momentum density and anisotropic stress.
The latter carries nonlocal bulk information. The four-dimensional
brane equations alone do not close the perturbation system; solving
the five-dimensional bulk equations is required.

Therefore, even the Weyl-only acoustic comparison above is a
background-level diagnostic, not a complete braneworld prediction
for CMB anisotropies.

## 5. Conclusion

The current Pass-1 acoustic response cannot be identified with a
pure geometric dark-radiation response without changing its
baryon-photon sound-speed prescription.

The two physical interpretations must remain distinct:

- Physical photon modification: q changes the photon bath and
  baryon-photon inertia, and must satisfy blackbody normalization.
- Geometric Weyl correction: q changes the expansion background,
  but not the physical photon temperature or baryon-photon inertia.

The H4 invariant does not yet select either mechanism. A covariant
action and its perturbation equations are still required.

## References

- R. Maartens and K. Koyama, Brane-World Gravity,
  Living Reviews in Relativity 13, 5 (2010), especially
  Sections 3.4, 5 and 6:
  https://doi.org/10.12942/lrr-2010-5
- M. Minamitsuji and M. Sasaki, Local conservation law and dark
  radiation in cosmological braneworld, Physical Review D 70,
  044021 (2004):
  https://doi.org/10.1103/PhysRevD.70.044021
