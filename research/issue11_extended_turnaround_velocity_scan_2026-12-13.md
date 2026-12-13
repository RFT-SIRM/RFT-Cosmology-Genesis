# Extended Wilson-line turnaround scan at higher initial angular velocities

**Date:** 2026-12-13  
**Scope:** constraint-reduced homogeneous radion–Wilson-line model already defined in the Issue #11 research scripts.

## Result

The existing 120-trajectory turnaround grid used three couplings, eight initial phase offsets, and five canonical angular-speed ratios in the range `[-0.02,0.02]`. This calculation extends the speed range to six nonzero values:
\[
p_0\in\{-0.20,-0.10,-0.05,+0.05,+0.10,+0.20\}.
\]
The phase grid remains the eight equally spaced values
\[
\Delta\theta_0\in\{-\pi,-3\pi/4,-\pi/2,-\pi/4,0,\pi/4,\pi/2,3\pi/4\},
\]
and the three couplings remain
\[
g'_4\in\{10^{-8},\sqrt{10^{-15}},10^{-7}\}.
\]

This gives 144 trajectories. **All 144/144 reach an expanding-to-contracting \(H=0\) crossing with positive reconstructed radiation density, and all 144 continue to the prescribed \(h=-0.1\) cutoff.** There were no incomplete integrations or radiation-zero events.

## Per-coupling numerical ranges

| \(g'_4\) | Cases | \(N(H=0)\) | \(x(H=0)\) | \(V(H=0)\) [GeV\(^4\)] | Minimum \(\rho_r\) |
|---:|---:|---:|---:|---:|---:|
| \(10^{-8}\) | 48/48 | 7.83988006–7.83997692 | 510.611678–510.706101 | \(-4.31755417\cdot10^9\) to \(-4.31536771\cdot10^9\) | \(1.98771632\cdot10^{-14}\) |
| \(\sqrt{10^{-15}}\) | 48/48 | 7.83987375–7.83996586 | 510.620352–510.698146 | \(-4.31737038\cdot10^9\) to \(-4.31556901\cdot10^9\) | \(1.98780427\cdot10^{-14}\) |
| \(10^{-7}\) | 48/48 | 7.83988569–7.83996272 | 510.626367–510.696456 | \(-4.31733131\cdot10^9\) to \(-4.31570853\cdot10^9\) | \(1.98782920\cdot10^{-14}\) |

The cosmic-time turnaround interval is:

| \(g'_4\) | \(\tau(H=0)\) |
|---:|---:|
| \(10^{-8}\) | 5,396,557.435–5,397,037.660 |
| \(\sqrt{10^{-15}}\) | 5,396,607.329–5,396,990.637 |
| \(10^{-7}\) | 5,396,618.767–5,396,957.323 |

The minimum reconstructed radiation density over all sampled trajectories and their audited integration intervals is \(1.98771632\cdot10^{-14}\) in the dimensionless radiation variable used by the existing cosmic-time system.

## Constraint and symmetry checks

The reduced integration evolves the signed Hubble variable and reconstructs radiation algebraically from the Friedmann constraint at every right-hand-side evaluation. Radiation is not an independently integrated degree of freedom in this reduced formulation. Its continuity equation is therefore checked independently against the derivative implied by the constraint.

Across all 144 integrations:

- maximum absolute Friedmann-constraint residual: \(5.56\cdot10^{-17}\);
- maximum relative radiation-continuity residual: \(6.85\cdot10^{-16}\);
- minimum radiation density: \(1.98771632\cdot10^{-14}\);
- all final states reach \(h=-0.1\) after the \(H=0\) crossing.

The phase-reflection map \((\Delta\theta_0,p_0)\mapsto(-\Delta\theta_0,-p_0)\), with the phase wrapped modulo \(2\pi\), gives 72 independent pairs. The maximum relative mismatch over turnaround time, \(N\), \(x\), potential, radiation, \(\dot h\), and final integration time is \(8.82\cdot10^{-10}\).

## Numerical implementation and convergence

The reproducibility script uses the same effective potential and cosmic-time equations as the accepted Issue #11 calculation. To make the enlarged scan tractable, it uses a spline for the smooth neutral winding sum and retains the first four charged winding terms on the validated \(x\geq5.9961625\) interval. Before integration it compares the accelerated potential, radial derivative, and phase derivative with the repository's original full-series evaluator on an independent \((x,\theta)\) sample. The observed maximum absolute differences in \((U,U_x,U_\theta)\) are \(1.01\cdot10^{-14}\), \(4.74\cdot10^{-14}\), and \(5.02\cdot10^{-14}\), respectively. The neutral spline was also checked against direct winding sums.

For the most displaced phase and largest tested speed, \(\Delta\theta_0=-\pi,\ p_0=-0.20\), each coupling was repeated with tighter tolerances and a ten-times smaller maximum step. The largest relative discrepancies in the reported turnaround and endpoint quantities were:

| \(g'_4\) | Maximum relative coarse/refined discrepancy |
|---:|---:|
| \(10^{-8}\) | \(6.01\cdot10^{-11}\) |
| \(\sqrt{10^{-15}}\) | \(6.07\cdot10^{-11}\) |
| \(10^{-7}\) | \(9.61\cdot10^{-11}\) |

The script supports the same refinement pass through the `--refine` option.

## Reproduction artifacts

- `research/radion_wilson_turnaround_extended_velocity_grid_2026-12-13.py`
- `research/data/radion_wilson_turnaround_extended_velocity_grid_2026-12-13.csv`
- `research/data/radion_wilson_turnaround_extended_velocity_summary_2026-12-13.csv`

Run from the repository root:

```bash
python research/radion_wilson_turnaround_extended_velocity_grid_2026-12-13.py
```

For the additional high-accuracy refinement checks:

```bash
python research/radion_wilson_turnaround_extended_velocity_grid_2026-12-13.py --refine
```

## Interpretation and limits

This result extends the previously tested finite grid from initial canonical speed ratios \(|p_0|\leq0.02\) to \(|p_0|\leq0.20\), for the same three couplings and eight phase offsets. It shows that the constraint-controlled turnaround persists throughout this larger finite grid in the current effective model.

It does **not** prove a global basin of attraction, an asymptotic attractor, a universal turnaround for arbitrary initial data, or stability under every perturbation. The radiation sector remains externally prescribed; this calculation does not derive it from the five-dimensional action. Metric, adiabatic, and radiation perturbation couplings, higher-KK effects, and loop corrections to the zero-mode kinetic metric also remain outside this calculation. The result is a reproducible numerical diagnostic, not a Lean theorem or a complete cosmological model.
