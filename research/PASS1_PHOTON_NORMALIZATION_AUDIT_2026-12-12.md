# Pass-1 photon-normalization and response audit

**Date:** 2026-12-12
**Status:** conditional consistency audit of the existing reduced model; not a new physical theory and not a likelihood fit.
**Code baseline:** `RFT-Cosmology-Genesis` base commit `74d6855bcbfe114739e8b4d7d21174687e274122`.
**Scope:** `src/model.py` and `src/cosmology.py`; no production code is modified by this audit.

## 1. Exact model identities

The implemented invariant and coupling are

\[
I_m(\theta)=-16\frac{3^{m-1}+1}{3^{m+1}+3}
\sin^2\!\left(\frac\theta2\right),\qquad
q_m=1+\epsilon I_m.
\]

Using the exact H\(^4\) decomposition,

\[
I_m(\theta)=-\frac{16}{9}\sin^2\!\left(\frac\theta2\right)
-\frac{32}{9(3^m+1)}\sin^2\!\left(\frac\theta2\right).
\]

For \(\epsilon\geq0\), \(q_m\leq1\). The uniform mathematical positivity condition already formalized in the current H\(^4\) work is \(\epsilon<3/8\). That condition guarantees positivity of the phenomenological multiplier; it does not guarantee consistency with the measured physical photon distribution.

For fixed \(q_m\), the current flatness closure is

\[
\Omega_{\Lambda}(q)=1-\Omega_m-\Omega_\nu-q\Omega_\gamma.
\]

Substituting this into the implemented expansion law gives the exact identity

\[
\boxed{E_q^2(z)-E_1^2(z)
=(q-1)\Omega_\gamma\big((1+z)^4-1\big).}
\]

Thus \(H(0)=H_0\) is fixed by construction. For \(q<1\), the model has a lower \(H(z)\) than the uncoupled reference at every \(z>0\), within this background ansatz.

The implemented baryon loading obeys

\[
R_q(z)=\frac{R_1(z)}q,
\]

and consequently

\[
\frac{c_s(q,z)}{c_s(1,z)}
=\sqrt{\frac{q(1+R_1(z))}{q+R_1(z)}}.
\]

The expansion-rate response and sound-speed response therefore compete in the sound-horizon integral.

## 2. Conditional blackbody-normalization test

NASA's COBE/FIRAS overview reports a nearly perfect blackbody CMB spectrum with \(T_0=2.725\pm0.002\,\mathrm K\):

- <https://lambda.gsfc.nasa.gov/product/cobe/firas_overview.html>

The Particle Data Group tabulates the photon radiation density with the usual \(T_0^4\) scaling:

- <https://pdg.lbl.gov/2019/download/db2018.pdf#page=9>

The code's `OMEGA_GAMMA` is a standard present-day photon-density reference. Suppose the factor \(q_m\), which is constant in redshift in the present implementation, is interpreted as multiplying the *actual physical energy density of an exact blackbody photon distribution*:

\[
\rho_{\gamma,\mathrm{eff},0}=q_m\rho_{\gamma,0}.
\]

Blackbody thermodynamics then requires

\[
T_{\mathrm{eff},0}=q_m^{1/4}T_0.
\]

At the central FIRAS temperature, this interpretation requires \(q_m=1\). Allowing the quoted \(\pm0.002\,\mathrm K\) interval gives the one-sided suppression-side condition

\[
q_m\geq\left(1-\frac{0.002}{2.725}\right)^4
=0.9970674507.
\]

At the most negative H\(^4\) invariant, \(m=1,\theta=\pi\), one has \(I_1(\pi)=-8/3\). For nonnegative \(\epsilon\), this gives the conditional interval-edge estimate

\[
\epsilon\leq\frac38\left[1-
\left(1-\frac{0.002}{2.725}\right)^4\right]
=1.0997060\times10^{-3}.
\]

If the sign of \(\epsilon\) is not fixed, the corresponding interval using both sides of the quoted temperature error is approximately

\[
-1.10213\times10^{-3}\leq\epsilon\leq1.09971\times10^{-3}
\]

for this worst-case \((m,\theta)=(1,\pi)\) choice.

This is **not** a general observational posterior or a Planck likelihood bound on the RFT parameter. It is conditional on all of the following: (i) \(q_m\) scales the real blackbody photon energy density, (ii) it is the same constant factor today as at recombination, and (iii) the reference CMB temperature is the standard measured monopole. Other physical interpretations must be evaluated on their own equations.

For scale, at \(m=1,\theta=\pi\):

- \(\epsilon=0.01\) gives \(q=0.9733333\) and \(T_{\mathrm{eff},0}=2.7066488\,\mathrm K\), a shift of \(-0.0183512\,\mathrm K\), about 9.18 times the quoted \(0.002\,\mathrm K\) interval;
- \(\epsilon=0.10\) gives \(q=0.7333333\) and \(T_{\mathrm{eff},0}=2.5216910\,\mathrm K\), a shift of \(-0.2033090\,\mathrm K\).

The associated blackbody photon-number scaling is \(n_\gamma\propto T^3\), so the baryon-to-photon ratio would scale as \(\eta_{b\gamma,\mathrm{eff}}/\eta_{b\gamma}=q^{-3/4}\) at fixed baryon number density. At \(\epsilon=0.10\) in this worst-case example, that factor is 1.2618971.

## 3. Numerical response of the implemented acoustic proxy

The calculation uses the repository's own fixed reference parameters and fixed \(z_\star=1089.92\). The baseline \(\epsilon=0\) values are:

| Quantity | Baseline |
|---|---:|
| \(r_s\) | 144.475248513 Mpc |
| \(\chi\) | 13894.151642739 Mpc |
| \(\theta_s=r_s/\chi\) | 0.010398277795404 rad |
| \(R(z_\star)\) | 0.622892718015 |

Worst-case H\(^4\) orientation, \(m=1,\theta=\pi\):

| \(\epsilon\) | \(q\) | \(r_s\) [Mpc] | \(\chi\) [Mpc] | \(\theta_s\) [rad] | shift in \(\theta_s\) | \(R(z_\star)\) | \(c_s/c_{s,0}\) at \(z_\star\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 0.9733333 | 144.675156703 | 13895.158083624 | 0.010411911533 | +0.131115% | 0.639958272 | 0.994783 |
| 0.10 | 0.7333333 | 145.793238587 | 13904.308822732 | 0.010485471838 | +0.838543% | 0.849399161 | 0.936762 |
| 0.20 | 0.4666667 | 143.914308862 | 13914.680068444 | 0.010342624347 | -0.535218% | 1.334770110 | 0.833725 |
| 0.30 | 0.2000000 | 129.863470659 | 13925.278815578 | 0.009325735763 | -10.314612% | 3.114463590 | 0.628041 |

Within this reduced implementation, \(\theta_s\) is nonmonotonic in \(\epsilon\): its numerical maximum occurs near \(\epsilon=0.106108\), with a +0.842381% shift, and it returns to the baseline value near \(\epsilon=0.182639349\). The numerical derivative at zero is approximately

\[
\left.\frac{d\theta_s}{d\epsilon}\right|_{0}
=1.4014241\times10^{-3},\qquad
\left.\frac{d\ln\theta_s}{d\epsilon}\right|_{0}
=0.13477464.
\]

The nonmonotonicity is consistent with the exact response identities above: reducing \(q\) lowers \(H(z>0)\), which increases distance integrals, but simultaneously raises \(R\) and lowers the sound speed in the current implementation.

**Interpretation limit:** these values are outputs of the repository's reduced background/acoustic proxy with fixed recombination redshift. They are not a full CMB prediction, not a recombination calculation, not TT/TE/EE spectra, and not an observational fit. They must not be presented as measured acoustic-scale shifts.

The accompanying script checks the exact background-response identity at \(z=0,10,z_\star\), checks the \(R\) and sound-speed identities, and independently evaluates both integrals after the change of variable \(a=(1+z)^{-1}\). It writes a CSV table to `research/data/pass1_photon_normalization_2026-12-12.csv`.

## 4. Physical interpretation gate

The audit does not select a physical mechanism.

- **A. Modified physical photon distribution:** the constant non-unit \(q_m\) changes today's blackbody temperature and photon number. Under the present code's redshift-independent \(q_m\), a nontrivial suppressive coupling is incompatible with the measured monopole beyond the conditional small interval above. A nontrivial time-dependent alternative would need a derived evolution with \(q(a=1)=1\), a physical mechanism, and consistent energy-transfer equations. No arbitrary identification of the graph level \(m\) with scale factor is allowed.
- **B. Modified gravitational response:** physical photon thermodynamics and the physical baryon-photon loading remain standard. The current code's \(R\propto q^{-1}\) is then not the correct implementation. A covariant action or complete field equations must derive the modified gravitational response and its perturbations.
- **C. Separate relativistic sector:** for \(\epsilon\geq0\), \(q_m-1\leq0\), so the current correction is not an ordinary positive extra-radiation component. A separate sector needs its own positive-energy accounting, equation of state, conservation law, and perturbations.

No Planck/CAMB likelihood is run or tuned in this audit. The previous Planck/CAMB checkpoint remains separate and is not a constraint on \(\epsilon\).

## 5. Next derivation obligations

1. Decide which physical degrees of freedom could carry the H\(^4\) invariant without identifying graph refinement with cosmic time by assumption.
2. Write a covariant action or a complete covariant field-equation system for that sector.
3. Derive the photon stress-energy, conservation identities, and any energy transfer from that system.
4. Check the present-day CMB monopole, photon-number evolution, baryon-to-photon ratio, and recombination consistently.
5. Derive perturbations and stability before building a Boltzmann implementation.
6. Freeze the physical equations before any new observational parameter scan.

This audit is deliberately separate from PR #10, whose scope is the formalized H\(^4\) state-count theorem.
## Addendum: updated CMB monopole normalization

The earlier calculation used T0 = 2.725 K and an interval of +/- 0.002 K.
For the updated conditional one-sigma consistency interval, use the
Particle Data Group 2025 monopole value T_gamma,0 = 2.7255 +/- 0.0006 K.
See COVARIANT_PHOTON_COUPLING_AUDIT_2026-12-12.md and
cmb_monopole_bound_2026-12-12.py. This supersedes the earlier epsilon
interval for the physical-blackbody interpretation only. The previously
computed background integrals and response identities are unchanged.
