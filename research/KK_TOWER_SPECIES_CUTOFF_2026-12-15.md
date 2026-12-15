# KK tower accessibility and species-cutoff audit

**Date:** 2026-12-15  
**Status:** derived kinematic and parametric species-scale diagnostic. It does not calculate the occupation numbers of KK modes, a brane-to-bulk transfer rate, or a self-consistent thermal history.

## Purpose

The BBN diagnostic in `RADION_KINETIC_RADIATION_REHEATING_2026-12-15.md` finds an extremely small radiation fraction in the conditional radion-kination zero-mode model. Its first Einstein-frame KK mass at the BBN reference slice is much smaller than \(T_{\rm BBN}=5.96\) MeV. The immediate question is whether this merely makes many KK levels kinematically accessible, or also places the calculation above the 4D species cutoff.

These are different questions. A level with \(m_n<T\) is kinematically accessible; it is not thereby populated or thermalized.

## 1. Dimensional reduction and the 5D Planck scale

The Einstein-frame metric and coordinate period are
\[
d\hat s^2=\Phi^{-1/3}g_{\mu\nu}dx^\mu dx^\nu+
\Phi^{2/3}(dy+A_\mu dx^\mu)^2,\qquad y\sim y+L.
\]
For the normalization used in the radion action,
\[
M_4^2=M_5^3L.
\]
With \(M_4=2.435\times10^{18}\) GeV and \(L=3.0\times10^{-17}\) GeV\(^{-1}\),
\[
M_5=\left(\frac{M_4^2}{L}\right)^{1/3}
=5.825\times10^{17}\ {\rm GeV}.
\]
This is the 5D Planck scale inferred from the chosen action normalization and coordinate period. It is not a separately measured parameter.

The Einstein-frame KK spectrum has
\[
m_n^2=\frac{(2\pi n+q\theta)^2}{\Phi L^2},
\]
so for the unshifted tower the first gap is
\[
m_{\rm KK,1}=\frac{2\pi}{L\sqrt{\Phi}}.
\]
The calculation consumes the BBN values of this same mass from the preceding diagnostic; it does not substitute the inverse proper circumference \(1/(L\Phi^{1/3})\).

## 2. Kinematic number of accessible levels

For one approximately evenly spaced positive-level tower, the number of levels below a thermal energy \(T\) is estimated by
\[
N_{\rm KK}(T)\simeq \frac{T}{m_{\rm KK,1}}.
\]
This is a count of kinematically accessible positive levels in one tower. It omits degeneracies, charge shifts, species multiplicities, and occupation probabilities. It must not be interpreted as the number of populated species.

At \(T_{\rm BBN}=5.96\) MeV, the previous BBN scan gives
\[
N_{\rm KK}(T_{\rm BBN})\sim 1.1\times10^{14}
\text{ to }1.1\times10^{17}.
\]
The large count is a consequence of the very small Einstein-frame KK gap along the chosen radion trajectory.

## 3. Parametric 4D species scale

For a single evenly spaced tower, a 4D energy cutoff \(\Lambda\) includes parametrically
\[
N(\Lambda)\sim\frac{\Lambda}{m_{\rm KK,1}}
\]
levels. The standard 4D species estimate is
\[
\Lambda_{\rm sp}\sim\frac{M_4}{\sqrt{N(\Lambda_{\rm sp})}}.
\]
Combining these relations gives
\[
\boxed{\Lambda_{\rm sp}^3\sim M_4^2m_{\rm KK,1}},
\qquad
\Lambda_{\rm sp}\sim(M_4^2m_{\rm KK,1})^{1/3}.
\]
This is an order-of-magnitude species estimate, not a sharp ultraviolet cutoff derived from a complete quantum-gravity compactification.

Using \(m_{\rm KK,1}=2\pi/(L\sqrt{\Phi})\) and \(M_4^2=M_5^3L\), the same scale can be written
\[
\Lambda_{\rm sp}^3\sim\frac{2\pi M_5^3}{\sqrt{\Phi}}.
\]
The script evaluates both expressions and asserts numerical agreement. This cross-check tests the Einstein-frame factors and dimensional-reduction normalization.

### Results

| \(H_i/m_{\rm KK,1,i}\) | \(N_{\rm KK}(T_{\rm BBN})\) | \(\Lambda_{\rm sp}\) (GeV) | \(T_{\rm BBN}/\Lambda_{\rm sp}\) |
|---:|---:|---:|---:|
| 0.10 | \(1.12\times10^{14}\) | \(6.81\times10^6\) | \(8.75\times10^{-10}\) |
| 0.20 | \(8.95\times10^{14}\) | \(3.41\times10^6\) | \(1.75\times10^{-9}\) |
| 0.30 | \(3.03\times10^{15}\) | \(2.27\times10^6\) | \(2.63\times10^{-9}\) |
| 0.35 | \(4.81\times10^{15}\) | \(1.94\times10^6\) | \(3.07\times10^{-9}\) |
| 0.50 | \(1.40\times10^{16}\) | \(1.36\times10^6\) | \(4.38\times10^{-9}\) |
| 0.75 | \(4.73\times10^{16}\) | \(9.07\times10^5\) | \(6.57\times10^{-9}\) |
| 1.00 | \(1.12\times10^{17}\) | \(6.81\times10^5\) | \(8.75\times10^{-9}\) |

Across this scan, the BBN temperature is roughly eight to nine orders of magnitude below the estimated species scale. The BBN Hubble rate is smaller still: \(H_{\rm BBN}/\Lambda_{\rm sp}\) is of order \(10^{-25}\). Therefore the *kinematic* fact that many KK levels lie below \(T_{\rm BBN}\) does not, by itself, imply that the BBN temperature or Hubble scale exceeds this parametric 4D species estimate.

This does not prove that the zero-mode truncation is dynamically valid. The tower can affect the thermal history if its modes are produced and populated; the species estimate is not a substitute for calculating that process.

## 4. What can and cannot be concluded

Established within the stated normalization:
- the first Einstein-frame KK gap is far below the BBN reference temperature;
- one positive KK tower has an enormous number of kinematically accessible levels;
- the parametric 4D species scale remains far above both \(T_{\rm BBN}\) and \(H_{\rm BBN}\);
- the 4D and dimensionally reduced 5D expressions for the species scale agree numerically.

Not established:
- that any of those KK levels are thermally populated;
- that visible-sector particles efficiently emit bulk KK modes;
- the KK occupation numbers, thermalization rate, branching fractions, or entropy transfer;
- the finite-temperature effective potential or the KK contribution to the radion force;
- the renormalized stress tensor and its backreaction;
- validity of the compactification over the full trans-Planckian radion excursion in the previous BBN scan.

The next physical calculation must specify where the Standard Model fields live (brane-localized or bulk), their couplings to the KK tower, and the initial state. Without that information, a numerical energy-transfer rate would be an invented model choice.

## 5. Reproduction

Run in order from the repository root:

    python research/radion_kinetic_radiation_reheating_2026-12-15.py
    python research/kk_tower_species_cutoff_2026-12-15.py

The second script writes:

    research/data/kk_tower_species_cutoff_2026-12-15.csv

The calculation checks seven input rows and the relative agreement of the 4D and reduced 5D species-scale expressions.
