# RFT Cosmology — Physical Model Specification

**Version:** research specification 0.1
**Status:** derivation stage; not a frozen physical theory
**Date:** 2026-12-12

## 1. Research objective

Develop a cosmological theory from the mathematical structures recorded in
`MATHEMATICAL_REGISTRY.md`.

The theory is to be specified independently of a Planck likelihood fit.
Planck, ACT, SPT, BAO, supernovae, and other observations are external tests
of predictions after the theoretical equations and parameter-selection rules
have been fixed.

This document distinguishes the existing Pass-1 calculation from the
physical theory that remains to be derived.

## 2. Established mathematical input

The current exact input is the normalized SU(2) H⁴ invariant

\[
I_m(\theta)
=-16\frac{3^{m-1}+1}{3^{m+1}+3}\sin^2(\theta/2),
\qquad m\geq1,
\]

with

\[
I_\infty(\theta)=-\frac{16}{9}\sin^2(\theta/2)
\]

and exact remainder

\[
I_m-I_\infty
=-\frac{32}{9(3^m+1)}\sin^2(\theta/2).
\]

The refinement index \(m\) is a graph-refinement index. It is not cosmic time,
redshift, or the FLRW scale factor. A relation between \(m\) and a cosmological
variable has not been established.

The Phi-Genesis spectral limit is a separate mathematical result for a
different graph operator. It is retained as a separate input until an exact
operator-level bridge is proved.

## 3. Existing Pass-1 ansatz — reference only

The current implementation defines

\[
q_m(\theta,\epsilon)=1+\epsilon I_m(\theta).
\]

It uses the background expression

\[
E_m^2(z)=
\Omega_m(1+z)^3+
(\Omega_\nu+q_m\Omega_\gamma)(1+z)^4+
\Omega_{\Lambda,m},
\]

with the flatness closure

\[
\Omega_{\Lambda,m}
=1-\Omega_m-\Omega_\nu-q_m\Omega_\gamma.
\]

The baryon-photon ratio and sound speed are

\[
R_m(z)=
\frac{3\Omega_b}{4q_m\Omega_\gamma(1+z)},
\qquad
c_s(z)=\frac{c}{\sqrt{3(1+R_m(z))}}.
\]

For fixed \(m,\theta,\epsilon\), the current \(q_m\) is independent of redshift.
The implemented background therefore has a constant rescaling of the
effective photon-radiation term. It does not contain a derived
time-dependent coupling or an energy-exchange equation.

This is a phenomenological ansatz. No physical action, field equation, or
microscopic photon interaction has yet derived it.

### 3.1 Exact background reparameterization

For fixed \(m,\theta,\epsilon\), the current \(q_m\) is independent of
redshift. Define

\[
\Omega_{r,\mathrm{eff}}=\Omega_\nu+q_m\Omega_\gamma,
\qquad
\Omega_{\Lambda,\mathrm{eff}}
=1-\Omega_m-\Omega_{r,\mathrm{eff}}.
\]

The implemented background equation is then exactly

\[
E^2(z)=
\Omega_m(1+z)^3+
\Omega_{r,\mathrm{eff}}(1+z)^4+
\Omega_{\Lambda,\mathrm{eff}}.
\]

Thus the current Pass-1 background has the same functional form as a flat
matter-plus-radiation-plus-constant component model with a constant effective
radiation coefficient. This is an exact algebraic reparameterization of the
implemented background, not a new redshift-dependent expansion law.

The code also uses

\[
R(z)=\frac{3\Omega_b}
{4q_m\Omega_\gamma(1+z)}.
\]

This is the usual baryon-photon loading expression with the effective
coefficient \(\Omega_{\gamma,\mathrm{eff}}=q_m\Omega_\gamma\). The neutrino
term remains unscaled. The recombination redshift \(z_\star\) is currently a
fixed input, not a prediction obtained from modified recombination physics.

This equivalence is restricted to the implemented homogeneous background
and sound-speed proxy. It does not establish equivalence of complete
perturbation evolution, recombination, or CMB spectra.

#### Three distinct physical interpretations

The same background factor \(q_m\) can represent physically different
constructions. They must not be conflated.

**A. A modified physical photon distribution**

Suppose \(q_m\) multiplies the actual photon energy density:

\[
\rho_{\gamma,\mathrm{eff}}=q_m\rho_\gamma.
\]

If the distribution remains an exact blackbody, thermodynamics implies

\[
T_{\gamma,\mathrm{eff}}=q_m^{1/4}T_\gamma,
\qquad
n_{\gamma,\mathrm{eff}}=q_m^{3/4}n_\gamma.
\]

At fixed baryon number density, the baryon-to-photon number ratio changes
as

\[
\eta_{b\gamma,\mathrm{eff}}=q_m^{-3/4}\eta_{b\gamma}.
\]

The photon contribution to the baryon loading becomes
\(R_{\mathrm{eff}}=R/q_m\), which is the interpretation currently used
by the Pass-1 sound-speed expression.

This interpretation must account for the measured CMB monopole temperature
and blackbody spectrum. If the present temperature is held fixed at its
measured value, a non-unit \(q_m\) cannot simply be inserted into the
blackbody energy density without explaining the change in the spectrum or
in the photon degrees of freedom. A non-blackbody distribution would require
its full distribution function, not just a rescaled temperature.

For constant \(q_m\), a separately conserved radiation component still
redshifts as \(a^{-4}\); no energy-transfer term follows merely from a
constant rescaling. If a future theory derives \(q=q(a)\), then, for
\(\rho_{\gamma,\mathrm{eff}}=q(a)\rho_{\gamma,\mathrm{standard}}\),

\[
\dot\rho_{\gamma,\mathrm{eff}}+
4H\rho_{\gamma,\mathrm{eff}}
=
\frac{\dot q}{q}\rho_{\gamma,\mathrm{eff}}.
\]

Any nonzero source on the right must be balanced by a specified interacting
sector in the total conservation equations.

**B. A modified gravitational response to standard photons**

The physical photon distribution, temperature, number density, and
baryon-to-photon ratio remain standard, while the gravitational field
equations respond differently to the photon stress-energy tensor.

Under this interpretation, the photon density entering the baryon-photon
inertia ratio \(R\) is the physical, unscaled density. The current Pass-1
formula for \(R(z)\), which divides by \(q_m\Omega_\gamma\), is therefore
not the correct implementation of a gravity-only modification.

This alternative requires a covariant action or complete field equations,
including their conservation identities and perturbation equations. A
factor inserted into the homogeneous Friedmann equation alone does not
define such a theory.

**C. A separate relativistic sector**

Standard photons remain unchanged, while an additional component contributes
to the expansion. Its equation of state, conservation law, perturbations,
and possible anisotropic stress must be specified. The physical
baryon-photon ratio \(R\) continues to use the ordinary photon density.

One cannot automatically interpret the current correction as ordinary
positive dark radiation. For \(\epsilon\geq0\), the established inequality
\(I_m\leq0\) gives \(q_m\leq1\). The formal difference
\((q_m-1)\rho_\gamma\) is then nonpositive, not a conventional positive
additional radiation density. A separate-sector construction would need
its own positive-energy accounting and derivation.

#### What the existing code actually implements

The current Pass-1 code is closest to interpretation A at the level of its
background density and baryon loading: it multiplies the photon term in
\(H(z)\) and uses the same factor in \(R(z)\).

However, it does not recalculate the photon temperature, photon number
density, recombination history, or the full perturbation hierarchy.
It is therefore not yet a complete physical realization of interpretation A.

It is not an implementation of B, because its baryon-photon loading is
also rescaled. It is not an implementation of C, because no separate
relativistic component is defined.

**Decision rule:** none of these interpretations is selected by agreement
with Planck or another likelihood. The next theory step must derive one
from the mathematical structure and a consistent physical action or set
of field equations. If no such derivation is obtained, the corresponding
interpretation remains an unaccepted hypothesis.


## 4. Existing reference parameters

The current `src/cosmology.py` uses:

| Quantity | Current value or convention |
|---|---:|
| \(\Omega_b h^2\) | 0.02237 |
| \(\Omega_c h^2\) | 0.1200 |
| \(H_0\) | 67.36 |
| \(N_{\rm eff}\) | 3.046 |
| \(z_\star\) | 1089.92 |
| Photon density convention | \(2.469\times10^{-5}/h^2\) |
| Neutrino conversion | \(0.22710731766\,N_{\rm eff}\) times photon density |

These are reference inputs inherited from a standard cosmological parameter
choice. In particular, the present code includes a nonzero cold-dark-matter
density through \(\Omega_c h^2=0.1200\).

They are not derived RFT constants. They may be retained as comparison values,
but must not be represented as predictions of the new theory.

The current peak-position routine rescales supplied baseline peak positions.
It is not a calculation of the CMB temperature or polarization spectra.

## 5. Mathematical admissibility of the current ansatz

For every refinement level \(m\geq1\) and every real angle \(\theta\), the
normalized H4 invariant satisfies the sharp bounds

\[
-\frac{8}{3}\leq I_m(\theta)\leq0.
\]

The H4 multiplier is

\[
q_m(\theta,\epsilon)=1+\epsilon I_m(\theta).
\]

Its exact uniform positivity domain is

\[
\left(\forall m\geq1,\ \forall\theta\in\mathbb R:
q_m(\theta,\epsilon)>0\right)
\quad\Longleftrightarrow\quad
\epsilon<\frac{3}{8}.
\]

The endpoint is sharp: at \(m=1\) and \(\theta=\pi\),
\(I_1(\pi)=-8/3\). Negative \(\epsilon\) causes no positivity problem because
\(I_m(\theta)\leq0\), and therefore \(q_m\geq1\) for \(\epsilon\leq0\).

If the physical interpretation independently requires a nonnegative
suppressive parameter, the admissible interval is
\(0\leq\epsilon<3/8\).

For the fixed angle \(\theta=\pi/2\), the corresponding all-level condition is
\(\epsilon<3/4\), or \(0\leq\epsilon<3/4\) under the additional
nonnegative-sign restriction. The sharp endpoint at this angle is attained
at \(m=1\), where \(I_1(\pi/2)=-4/3\).

These are mathematical admissibility conditions for the stated phenomenological
ansatz. They are not observational constraints and do not derive
\(\epsilon\) from a physical theory.

## 6. Required physical derivation

The following obligations define the path from a mathematical invariant to a
physical cosmology.

### 6.1 Identify the physical degrees of freedom

Specify which physical field, operator, state, or geometric quantity carries
the spectral invariant. Define the physical meaning and domain of its
parameters. The graph-refinement index must not be identified with cosmic
time or the scale factor by convention alone.

### 6.2 Derive the coupling

Derive the photon-sector or gravitational coupling from a stated action or a
complete covariant system of field equations. Do not take
\(q_m=1+\epsilon I_m\) as a fundamental law merely because it is a useful
phenomenological parametrization.

If the derivation does not produce a photon-sector coupling, reject that
interpretation rather than forcing one.

### 6.3 Derive background dynamics and conservation

Obtain the expansion equations from the chosen physical theory. Check the
Bianchi identity and the associated energy-momentum conservation equations.

If the coupling is constant, establish the correct separately conserved
background components. If a future derivation produces \(q(a)\), derive the
corresponding energy transfer from the field equations. Do not append a
\(\dot q/q\) term without deriving it.

### 6.4 Establish the photon and recombination sector

Derive the evolution of photon energy density, photon temperature, photon
number, and the baryon-photon ratio. Check consistency with the definition of
the present photon density.

Recombination and the visibility function must follow from the derived
microphysics or a clearly stated closure. A fixed reference value of
\(z_\star\) is not a substitute for this calculation.

### 6.5 Establish perturbations and stability

Derive scalar, vector, and tensor perturbation equations where required.
Check stability, positivity, causality, and the well-posedness of the
initial-value problem.

A modified homogeneous \(H(z)\) alone is not a full cosmological prediction.

### 6.6 Produce predictions before observational fitting

Freeze the equations, parameter meanings, allowed parameter domain, numerical
implementation, and predicted observables before evaluating the target
likelihoods.

The data analysis must then compare those predictions with observations.
It must not choose the fundamental equations by optimizing agreement with one
dataset.

## 7. Explicit non-assumptions

Until separately proved, the project does not assume:

- \(m\) is a function of redshift or the scale factor;
- the SU(2) operator and the Phi-Genesis signed Laplacian are equivalent;
- H⁶, H⁸, H¹⁰, or H¹² have independent cosmological coupling constants;
- \(\lambda_\infty\) is a cosmological constant or a measured physical constant;
- the current \(\Omega_c\), \(H_0\), \(N_{\rm eff}\), or \(z_\star\) values are
  fundamental RFT predictions;
- the current Planck/CAMB diagnostic is a fit of \(\epsilon\).

## 8. Completion criteria

The physical theory is not ready to be called closed until it has:

1. A stated set of physical degrees of freedom and a derived coupling.
2. Covariant field equations and conservation laws.
3. A mathematically defined relation between the spectral construction and
   cosmological variables.
4. A complete background and perturbation prescription.
5. Reproducible numerical predictions with documented units and errors.
6. A prospective observational protocol and independently checked results.
7. A Lean proof of the mathematical claims that are presented as theorems,
   with computational certificates labelled separately.

Only after these criteria are addressed should the final cosmological
description be transferred into Evgeny's Theory of Everything.
