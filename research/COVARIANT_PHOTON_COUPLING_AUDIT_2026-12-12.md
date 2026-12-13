# Covariant photon-coupling audit

**Date:** 2026-12-12

## 1. Updated physical-blackbody normalization

The Particle Data Group 2025 review gives

\[
T_{\gamma,0}=2.7255\pm0.0006\ {\rm K}
\]

at one standard deviation. For a Planckian photon bath,

\[
n_\gamma\propto T_\gamma^3,\qquad
\rho_\gamma\propto T_\gamma^4.
\]

If the Pass-1 multiplier is interpreted as a physical photon-density
multiplier at the present epoch, then

\[
q_m=\left(\frac{T_{\rm eff,0}}{T_{\gamma,0}}\right)^4.
\]

The exact H4 invariant has the sharp lower bound

\[
I_m(\theta)\geq-\frac83,
\]

attained at \(m=1,\theta=\pi\). In that case,

\[
q_1(\pi)=1-\frac83\epsilon.
\]

The updated one-sigma interval is computed by
`cmb_monopole_bound_2026-12-12.py`. This is a conditional normalization
consistency interval, not a model-independent likelihood limit on epsilon.

## 2. Background decomposition

The current Pass-1 background equation can be written as

\[
3M_{\rm Pl}^2H^2=
\rho_b+\rho_c+\rho_\nu+q_m\rho_\gamma+\rho_\Lambda.
\]

For constant \(q_m\), define the effective residual source

\[
\rho_X=(q_m-1)\rho_\gamma,\qquad
p_X=\frac13(q_m-1)\rho_\gamma.
\]

If the standard photon bath obeys

\[
\dot\rho_\gamma+4H\rho_\gamma=0,
\]

then

\[
\dot\rho_X+4H\rho_X=0.
\]

Thus the background correction is algebraically equivalent to a
radiation-like source. This decomposition does not identify its
microscopic origin or prove that it is a physical fluid.

For epsilon >= 0, the exact H4 invariant is nonpositive, so q_m <= 1
and rho_X <= 0. It is therefore not an ordinary additional
positive-energy radiation species. A modified-gravity interpretation
remains possible, but requires a covariant action and its field equations.

## 3. Time-dependent coefficient

If q becomes time-dependent while the reference photon bath remains
separately conserved, then

\[
\dot\rho_X+4H\rho_X=\dot q\,\rho_\gamma.
\]

A dynamical realization must account for this source through another
sector or through the geometric terms in the field equations. Total
covariant conservation must follow from the action and the Bianchi
identity, not from an independently chosen source function.

## 4. Conditions for a physical mechanism

The next model must provide:

1. A diffeomorphism-invariant action with a clearly defined set of fields.
2. Metric and matter equations whose homogeneous limit yields the proposed
   background correction.
3. A derivation of the conservation or energy-exchange identities.
4. A stability analysis: kinetic signs, gradient terms, and propagation
   speeds of perturbations.
5. A perturbation-level prediction before comparison with CMB spectra.

The spectral refinement index m remains a discrete mathematical label.
No identification of m with cosmic time or scale factor is assumed.

The present Pass-1 calculation remains a reduced background/acoustic
proxy. It is not a recombination solver or a full Einstein-Boltzmann
calculation.

## References

- Particle Data Group, 2025 Review of Particle Physics, Section 29,
  especially Sections 29.3.1 and 29.4:
  https://pdg.lbl.gov/2025/reviews/rpp2025-rev-cosmic-microwave-background.pdf
- D. J. Fixsen, The Temperature of the Cosmic Microwave Background,
  Astrophysical Journal 707 (2009), 916:
  https://doi.org/10.1088/0004-637X/707/2/916
