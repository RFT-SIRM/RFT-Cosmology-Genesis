# Effective radiation source and canonical scalar obstruction

**Date:** 2026-12-12

## 1. Background decomposition

Let q_m be constant in cosmological time for a fixed refinement level
m and angle theta. The Pass-1 photon contribution is

$$
q_m \rho_\gamma(a)=q_m\rho_{\gamma,0}a^{-4}.
$$

It can be decomposed algebraically as

$$
q_m\rho_\gamma=\rho_\gamma+\rho_X,
\qquad
\rho_X=(q_m-1)\rho_\gamma.
$$

Since the reference photon component has equation of state
p_gamma = rho_gamma/3, the corresponding effective residual has

$$
p_X=\frac13(q_m-1)\rho_\gamma=\frac13\rho_X.
$$

This is an effective background decomposition. It does not establish
that X is a new material species.

## 2. Conservation identity

For a standard separately conserved photon bath,

$$
\dot\rho_\gamma+4H\rho_\gamma=0.
$$

For constant q_m,

$$
\dot\rho_X+4H\rho_X=0.
$$

If q is time-dependent instead,

$$
\rho_X=(q-1)\rho_\gamma
$$

implies

$$
\dot\rho_X+4H\rho_X=\dot q\,\rho_\gamma.
$$

A covariant realization must account for this source through an
interaction with another sector or through the geometric terms in the
field equations. Total conservation must follow from the field
equations and the Bianchi identity.

## 3. Sign of the effective source

The exact H4 invariant is

$$
I_m(\theta)=
-16\frac{3^{m-1}+1}{3^{m+1}+3}
\sin^2\left(\frac{\theta}{2}\right).
$$

It obeys

$$
-\frac83\le I_m(\theta)\le0.
$$

With

$$
q_m=1+\epsilon I_m(\theta),
$$

one has q_m <= 1 for epsilon >= 0. For epsilon > 0 and
sin(theta/2) != 0, the effective residual is negative:

$$
\rho_X=(q_m-1)\rho_\gamma<0.
$$

The sharp lower endpoint of I_m is attained at m=1 and theta=pi.

This sign does not by itself prove a pathology in a modified-gravity
model. The effective tensor is a rearrangement of the background
equation, not necessarily the stress tensor of an independent fluid.

## 4. Canonical minimally coupled scalar test

Consider a homogeneous canonical scalar field with metric signature
(-+++):

$$
S_\phi=\int d^4x\sqrt{-g}
\left[-\frac12 g^{\mu\nu}
\partial_\mu\phi\partial_\nu\phi-V(\phi)\right].
$$

Define

$$
K=\frac12\dot\phi^2\ge0.
$$

Its homogeneous density and pressure are

$$
\rho_\phi=K+V,\qquad p_\phi=K-V.
$$

Requiring an exact radiation equation of state,

$$
p_\phi=\frac13\rho_\phi,
$$

gives

$$
K-V=\frac13(K+V),
\qquad V=\frac12K.
$$

Therefore

$$
\rho_\phi=\frac32K\ge0.
$$

Consequently, a single minimally coupled canonical scalar with
positive kinetic term cannot, by itself, reproduce a negative
radiation-like residual with exact equation of state w=1/3.

This is a restricted no-go result. It does not exclude nonminimal
couplings, modified gravity, multiple interacting fields, higher
derivative theories, or nonlocal effective descriptions.

## 5. Requirements for a genuine H4 mechanism

A physical mechanism must do more than insert q_m into a Friedmann
equation. It must provide:

1. A covariant action and an explicit definition of its dynamical fields.
2. A derivation of the H4-dependent coefficient from a physical
   observable or state of those fields.
3. Metric and matter field equations whose homogeneous limit produces
   the proposed background dynamics.
4. The associated conservation or energy-exchange identities.
5. A perturbative stability analysis, including kinetic signs and
   propagation speeds.
6. Predictions for recombination and CMB perturbations before
   comparison with observed TT, TE, and EE spectra.

The refinement index m remains a discrete mathematical label.
No identification of m with cosmic time or scale factor is made.

## 6. Scope

This note derives an exact background bookkeeping identity and a
restricted obstruction for a canonical scalar. It does not propose
or claim a completed covariant theory.

The existing Pass-1 code remains a reduced background/acoustic
calculation, not a full recombination or Einstein-Boltzmann solver.

## References

- Particle Data Group, 2025 Review of Particle Physics,
  Section 29, Cosmic Microwave Background:
  https://pdgaws.lbl.gov/2025/reviews/rpp2025-rev-cosmic-microwave-background.pdf
- D. J. Fixsen, The Temperature of the Cosmic Microwave Background,
  Astrophysical Journal 707 (2009), 916:
  https://doi.org/10.1088/0004-637X/707/2/916
