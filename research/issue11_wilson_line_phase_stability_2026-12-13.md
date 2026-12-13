# Issue #11 — Wilson-line phase stability research

Date: 2026-12-13

## Scope

Numerical and analytical investigation of the effective two-field
Einstein-frame radion–Wilson-line model along the r = 0.005 FRW
background.

The radiation component remains externally prescribed. These results
are not a derivation of the radiation sector from the five-dimensional
theory and are not a complete cosmological solution.

## Effective field-space geometry

The field-space metric used in the two-field analysis is

\[
ds^2=d\chi^2+f_\theta(\chi)^2d\theta^2,
\]

with

\[
f_\theta=(g'_4L)^{-1}\exp(-\beta\chi/M_4),
\qquad
\beta=\sqrt{2/3}.
\]

Its scalar curvature is

\[
R_{\rm field}=-\frac{4}{3M_4^2}.
\]

The covariant homogeneous equations used are

\[
\ddot\chi+3H\dot\chi+
\frac{\beta}{M_4}f_\theta^2\dot\theta^2+V_\chi=0,
\]

\[
\ddot\theta+
\left(3H-\frac{2\beta}{M_4}\dot\chi\right)\dot\theta+
\frac{V_\theta}{f_\theta^2}=0.
\]

The zero-mode Einstein-frame reduction is derived from the canonical
five-dimensional Einstein-Hilbert and U(1) gauge kinetic terms in
`research/RADION_WILSON_LINE_STABILIZATION_AND_H4_2026-12-12.md`.
Higher KK fluctuations and loop corrections to the kinetic metric are
outside this reduction.

## Transverse perturbation diagnostic

The entropy-mass diagnostic along the radial trajectory is

\[
m_s^2=
\frac{V_{\theta\theta}}{f_\theta^2}
-\frac{\beta V_\chi}{M_4}
-\frac{\beta^2\dot\chi^2}{M_4^2}.
\]

This is a linear superhorizon diagnostic, not a complete coupled
perturbation or Boltzmann calculation.

## Nonlinear initial-condition scan

A scan of 120 trajectories was performed using three values of the
gauge coupling, eight initial phase offsets, and five initial angular
velocity ratios.

All 120 trajectories reached the end of the original finite FRW
integration interval. Reflection-paired trajectories agree with a
maximum residual of approximately 4.64e-13.

The final phase depends strongly on the initial phase and angular
velocity. This finite-time scan does not establish an asymptotic basin
of attraction for theta = pi.

## Late-time phase dynamics

The phase-dependent barrier becomes negligible. The corrected direct
charged-sector evaluation gives a final barrier fraction of order
3e-42.

The angular momentum

\[
J_\theta=a^3f_\theta^2\dot\theta
\]

is approximately conserved in the late regime.

The corrected free-rotor prediction

\[
Z_{\rm free}(N)=
Z_c e^{-3(N-N_c)}
\frac{f_c}{f}\frac{H_c}{H}
\]

reproduces the selected numerical trajectories with maximum phase
error no greater than approximately 6.1e-7 radians. The maximum
relative angular-velocity prediction error is below 3.4e-7.

The result supports a transition to effectively free angular motion
after suppression of the phase-dependent potential. It does not prove
that theta = pi is a nonlinear attractor.

## First zero of the potential

Twelve physical two-field trajectories were integrated using an
algebraic Friedmann reconstruction of H.

All twelve reached the first radial potential zero at

\[
x=454.818014077669.
\]

The crossing occurred with positive H:

\[
H\simeq 1.698\times10^{-13}\ {\rm GeV}.
\]

The maximum Friedmann closure residual was approximately 2.22e-16,
and the maximum Raychaudhuri residual was approximately 4.30e-16.

Therefore the first crossing of V = 0 is not itself an expansion
turnaround in these trajectories.

## Cosmic-time continuation: diagnostic only

The exploratory signed-H cosmic-time continuation integrates h as
a signed variable and does not impose the positive square-root branch.

However, its late-time Friedmann constraint residual becomes
comparable to the physical h^2 scale. In the recorded diagnostic,
the maximum absolute residual is approximately 1.93e-12, while
h^2 is approximately 1.91e-12 at the point of maximum relative
residual.

Consequently, this continuation is not accepted as a reliable
physical solution beyond that point. It does not establish either
the existence or absence of a later H = 0 turnaround.

The exploratory script is retained for reproducibility and
provenance, not as evidence for post-crossing cosmological behavior.


## Extended nonlinear basin scan to the first potential zero

The same 120 initial conditions used in the finite FRW scan were
continued with the algebraic-Friedmann physical integrator to the first
potential zero.

The grid contains three gauge couplings,
\(g'_4=10^{-8},\sqrt{10^{-15}},10^{-7}\), eight initial phase
offsets, and five initial angular-velocity ratios.

All 120 trajectories reached the first zero with positive H.

The circular resultant and corresponding circular spread are:

| \(g'_4\) | Resultant | Circular spread |
|---:|---:|---:|
| \(10^{-8}\) | 0.0375252 | 2.56232 rad |
| \(\sqrt{10^{-15}\!}\) | 0.139333 | 1.98539 rad |
| \(10^{-7}\) | 0.156707 | 1.92529 rad |

The endpoint phases do not concentrate at \(\theta=\pi\) over this
initial-condition grid. This is a finite-time statement up to the first
potential zero, not a theorem excluding every possible later attractor.

A separate reflection-symmetry audit found 63 paired/self-paired
initial conditions. Maximum residuals were:

- phase reflection: \(1.42\times10^{-12}\) rad;
- \(Z\)-reflection: \(2.35\times10^{-17}\);
- relative H mismatch: \(9.22\times10^{-15}\);
- x mismatch: \(3.98\times10^{-13}\).

The maximum Friedmann closure residual was
\(3.34\times10^{-16}\), and the maximum Raychaudhuri residual was
\(4.42\times10^{-16}\).

Reproduction:
- `research/radion_wilson_twofield_zero_crossing_basin_scan_2026-12-13.py`
- `research/data/radion_wilson_twofield_zero_crossing_basin_scan_2026-12-13.csv`
- `research/radion_wilson_zero_crossing_basin_audit_2026-12-13.py`
- `research/data/radion_wilson_zero_crossing_basin_audit_2026-12-13.csv`


## Dynamical significance of the phase-dependent contribution

For the selected \(r=0.005\) one-loop radion background, define the
positive-potential phase-barrier fraction

\[
F_\theta(x)=
\frac{\mathcal P(x,0)-\mathcal P(x,\pi)}
{U_r(x,\pi)}.
\]

This is the relative phase-dependent charged-sector contribution. It is
not the graph-theoretic normalized invariant \(I_m(\theta)\); the two
quantities are not identified.

The fraction starts at approximately \(4.6625\times10^{-2}\). It falls
below \(10^{-2}\), \(10^{-3}\), and \(10^{-10}\) at approximately

\[
(N,x)=(0.425,8.00),\quad
(0.872,10.84),\quad
(2.335,28.78),
\]

respectively. By the end of the positive-potential FRW interval,
\(N=4.26995\), it is approximately \(3.17\times10^{-42}\).

The sampled transverse profile also gives \(m_\theta/H<1\) from the
initial point for \(g'_4=10^{-12},10^{-10},10^{-8}\). For
\(g'_4=10^{-7}\) and \(10^{-6}\), the crossing occurs at approximately
\(N=1.179\) and \(N=1.736\), respectively. At the end of the interval,
\(m_\theta/H\) lies between approximately \(1.26\times10^{-23}\) and
\(1.26\times10^{-17}\) over the five tested couplings.

Thus the phase-dependent Wilson-line contribution can be non-negligible
at the beginning of this selected trajectory, but it does not remain
dynamically significant over its later positive-potential evolution.
The conclusion is restricted to the stated one-loop field content,
\(r=0.005\), and prescribed-radiation background.

The fraction \(F_\theta\) is defined only while \(U_r(x,\pi)>0\).
It is not extrapolated through the first potential zero, where its
denominator vanishes. The absolute phase-dependent harmonics are
exponentially suppressed with increasing \(x\).

Reproduction:
- `research/radion_wilson_h4_dynamical_significance_audit_2026-12-13.py`
- `research/data/radion_wilson_h4_dynamical_significance_audit_2026-12-13.csv`


## Cosmic-time continuation: convergence and constraint audit

Four cosmic-time integrations were performed for the same initial
condition, \(g'_4=10^{-8}\), zero initial phase displacement, and
zero initial angular speed. The independent-H formulation integrates
the Hubble variable rather than reconstructing it algebraically.

| Run | rtol | atol | max step | \(\tau(V=0)\) | Friedmann residual before \(V=0\) | Maximum residual |
|---|---:|---:|---:|---:|---:|---:|
| baseline | 2e-10 | 2e-12 | 1000 | 337484.729415 | 0.551485 | 1.01161 |
| tight_atol | 2e-10 | 2e-18 | 1000 | 334628.294793 | 0.51397 | 1.01287 |
| tight_rtol_atol | 2e-12 | 2e-18 | 1000 | 311679.427064 | 0.0107553 | 1.27384 |
| refined_step | 2e-12 | 2e-18 | 250 | 311679.427052 | 0.0107553 | 1.27384 |

No \(H=0\) event was detected in any run. The two tight-tolerance
integrations agree on the first-zero time to the displayed precision,
but the Friedmann residual still reaches approximately
\(1.27\) over the full integration and approximately
\(1.08\times10^{-2}\) before the first potential zero.

The relative residual of the differentiated Friedmann identity
remains below approximately \(8.1\times10^{-15}\). This local
identity check does not prevent accumulated drift of the Friedmann
constraint itself.

The tight-tolerance cosmic-time run gives
\(H(V=0)\approx1.70322\times10^{-13}\,\mathrm{GeV}\).
The algebraic-Friedmann integration gives approximately
\(1.69679\times10^{-13}\,\mathrm{GeV}\) for the same initial
condition. The difference is about \(0.38\%\).

**Conclusion:** the independent-H cosmic-time integration fails
the Friedmann-constraint convergence test. Its failure to detect
an \(H=0\) event is not evidence that a physical turnaround is absent.
No conclusion about post-zero expansion or contraction is drawn.

Reproduction:
- `research/radion_wilson_cosmic_time_convergence_audit_2026-12-13.py`
- `research/data/radion_wilson_cosmic_time_convergence_audit_2026-12-13.csv`


## Constraint-reduced cosmic-time continuation through turnaround

The independent-H cosmic-time formulation failed its Friedmann constraint
audit. A reduced formulation was therefore integrated using the signed
Hubble variable and reconstructing the radiation density algebraically
from the Friedmann constraint at every evaluation. The reconstructed
radiation was independently checked against its continuity equation.

For the baseline initial condition ($r=0.005$, $g'_4=10^{-8}$,
initial phase displacement zero, initial angular speed zero):

- The first potential zero occurs at $\\tau=311362.412960$,
  with $H=1.698790301e-13$ GeV and positive radiation.
- The first expansion-to-contraction crossing $H=0$ occurs at
  $\\tau=5396738.903744$,
  $N=7.839870435$ and
  $x=510.655081103$.
- At $H=0$, the potential is
  $V=-4.316374049e+09$ GeV$^4$,
  radiation remains positive at
  $1.988481089e-14$, and
  $\\dot h=-4.255285625e-14$.
- The run continues into contraction and terminates at the prescribed
  $h=-0.1$ boundary. No radiation-zero event occurs.
- Maximum algebraic Friedmann residual:
  $4.857e-17$.
- Maximum relative radiation-continuity residual:
  $5.514e-16$.

This establishes a constraint-controlled turnaround for this baseline
trajectory. It does not establish the same outcome for the full initial
condition grid or all gauge couplings. The radiation sector is still
externally specified; it has not been derived from the five-dimensional
theory.

Reproduction:
- `research/radion_wilson_cosmic_time_constraint_reduced_2026-12-13.py`
- `research/data/radion_wilson_cosmic_time_constraint_reduced_2026-12-13.csv`

## Current conclusions and open work

Established within the investigated effective model:

- Covariant homogeneous two-field equations are implemented.
- The transverse entropy-mass diagnostic is available.
- A reproducible nonlinear finite-time initial-condition scan exists.
- The late phase dynamics approaches a free-rotor regime as the
  phase-dependent barrier becomes negligible.
- The first potential zero is reached with positive H in the
  constraint-controlled physical runs.
- The constraint-reduced signed cosmic-time integration passes the
  Friedmann and radiation-continuity audits for the 120-point grid:
  all 120 tested trajectories reach H = 0 with positive radiation
  and continue into contraction to the prescribed h = -0.1 boundary.

Still open:

- Higher KK fluctuations and loop corrections to the zero-mode
  kinetic metric.
- Asymptotic basin-of-attraction analysis.
- Extending the turnaround analysis beyond the finite grid of
  three couplings, eight initial phase offsets, and five initial
  angular-velocity ratios. The scan does not establish a global
  basin of attraction or a universal turnaround.
- Full perturbation analysis and derivation of the radiation sector.
- Testing whether a different 5D field content or a separately
  derived radiation sector can sustain a significant phase contribution;
  the current conclusion is specific to the stated one-loop model.

All numerical findings in this report are computational diagnostics.
They are not Lean-proved theorems or observational detections.

## Constraint-reduced cosmic-time turnaround grid (120 trajectories)

The independent-H cosmic-time integration was not used for this result:
its Friedmann constraint drift became order one. The present scan instead
reconstructs radiation density algebraically from the Friedmann constraint
at every right-hand-side evaluation and evolves the signed Hubble variable
through zero.

The scan covers 120 trajectories: three values of the one-loop coupling
(\(g'_4=10^{-8},\sqrt{10^{-15}},10^{-7}\)), eight initial phase offsets
and five initial angular-velocity ratios.

All 120 trajectories reached \(H=0\) with positive radiation density.
All continued into the contracting branch until the \(h=-0.1\) cutoff.
There were zero exceptions and zero incomplete rows.

At the turnaround, the results by coupling were:

| \(g'_4\) | \(\tau(H=0)\) | \(N(H=0)\) | \(x(H=0)\) | \(V(H=0)\) [GeV⁴] |
|---|---:|---:|---:|---:|
| \(10^{-8}\) | 5396738.904–5396840.255 | 7.83987044–7.83989379 | 510.624413–510.655081 | \(-4.31637405\cdot10^9\) to \(-4.31566321\cdot10^9\) |
| \(\sqrt{10^{-15}}\) | 5396722.615–5396882.896 | 7.83986745–7.83990324 | 510.621702–510.655719 | \(-4.31638883\cdot10^9\) to \(-4.31560032\cdot10^9\) |
| \(10^{-7}\) | 5396732.428–5396860.613 | 7.83986941–7.83989805 | 510.623641–510.655081 | \(-4.31637405\cdot10^9\) to \(-4.31564529\cdot10^9\) |

The maximum algebraic Friedmann residual over the scan was
\(4.85722573273506\times10^{-17}\). The maximum relative radiation
continuity residual was \(7.127567028514687\times10^{-16}\).

Thus, within this finite 120-trajectory grid and the stated constraint-reduced
model, the expanding solution reaches a regular \(H=0\) turnaround with
positive radiation and proceeds into contraction. This is a numerical
parameter-grid result, not a proof of global stability, an asymptotic
attractor, or a complete cosmological model.
