# Issue #11 — closing report

**Date:** 17 December 2026
**Status:** closes the research tasks of Issue #11 as a finite, classical numerical study with a negative result for a radiation sector. It is not a complete cosmological solution and not a Lean theorem.

## 1. Main result

In the homogeneous radion / Wilson-line system without any external fluid, the tested initial data do not produce a radiation-like phase.

On the source-free grid of 180 trajectories (PR #25):

- **168** cross the potential-zero surface, reach $H=0$ and continue into contraction until the cutoff $H/H_{\mathrm{ref}}=-0.1$;
- **12**, exactly those with $\theta=\pi$ and $Z_0=0$, keep $H>0$ for the whole budget of 8 e-folds;
- the longest e-fold measure with $|w_\phi-1/3|\le 0.05$, read from the stored profiles, is below $0.003$.

| $g'_4$ | turning trajectories | $N$ at $H=0$ | $x$ at $H=0$ |
|---:|---:|---:|---:|
| $10^{-8}$ | 56 | 5.37–6.23 | 490–1562 |
| $\sqrt{10^{-15}}$ | 56 | 5.20–6.16 | 495–1306 |
| $10^{-7}$ | 56 | 5.08–6.18 | 473–1493 |

The potential at $H=0$ is negative in all 168 cases. The first potential zero is at $x\approx 454.818$.

## 2. The seven tasks

| # | Task | Status | Where |
|---:|---|---|---|
| 1 | Field-space metric from the 5D reduction | Used in the form $ds^2=d\chi^2+f_\theta^2 d\theta^2$; this report does not re-derive it. | `ISSUE11_SOURCE_FREE_RADION_WILSON_FRW_2026-12-16.md`, `issue11_wilson_line_phase_stability_2026-12-13.md` |
| 2 | Covariant homogeneous equations | Done, including the connection terms. | same |
| 3 | Transverse perturbations about $\theta=\pi$ | Done at linear order on the positive-potential interval. | `issue11_finite_k_transverse_results_2026-12-13.md`, `ISSUE11_SOURCE_FREE_COVARIANT_ENTROPY_2026-12-16.md` |
| 4 | Angular stability along $r=0.005$ | Done; the answer depends on the background (Section 3). | same, `radion_wilson_entropy_stability_2026-12-13.md` |
| 5 | When the angular restoring force becomes negligible | Done: the phase-dependent fraction of the potential falls below $10^{-2}$ by $N\approx0.42$ and below $10^{-6}$ by $N\approx1.68$. | `data/radion_wilson_h4_dynamical_significance_audit_2026-12-13.csv` |
| 6 | Sensitivity to the initial angle | Done on finite grids. No global basin is established. | PR #25, Section 1 |
| 7 | Whether the H4-dependent contribution stays physically significant | Not established. The phase barrier decays as in task 5, and no H4 amplitude is derived from the 5D field content. | `ISSUE11_SOURCE_FREE_RADION_WILSON_FRW_2026-12-16.md`, Section 6 |

## 3. Stability depends on the background

With a prescribed radiation fluid, no linear tachyonic entropy-mass interval was found on the $r=0.005$ interval for the sampled couplings. Without that fluid the system is kinetic-dominated, the covariant entropy mass is negative over a substantial part of the interval, and the total frequency is negative in 93 of 96 finite-$k$ integrations. The stability statement of the first background therefore does not carry over to the source-free one. Neither result shows attraction to $\theta=\pi$.

## 4. Numerical controls of the source-free grid

| Control | Maximum |
|---|---:|
| Friedmann constraint, relative | $7.0\times10^{-9}$ |
| Angular momentum / torque, relative | $3.8\times10^{-9}$ |
| Small-amplitude nonlinear against linear (12 cases) | $6.9\times10^{-9}$ |
| Step refinement, state (cases 23 and 176) | $1.3\times10^{-10}$ |

The reflection audit of 96 pairs uses the phase bound $\max(2\times10^{-6}\ \mathrm{rad},\,10^{-8}|\theta-\pi|)$. The unwrapped phase reaches about $10^6$ rad, so the absolute mirror mismatch can reach $10^{-3}$ rad. Final phase values of rapidly rotating trajectories should not be quoted to better than that.

## 5. Not established

- a radiation sector derived from the five-dimensional action, particle production or thermalization;
- backreaction of produced modes on the background;
- metric-coupled scalar, vector and tensor perturbations;
- behaviour beyond the cutoff $H/H_{\mathrm{ref}}=-0.1$, or any bounce;
- global or asymptotic stability, control of the trans-Planckian radion excursion, or a UV completion;
- any comparison of this sector with observations.

## 6. Data and reproduction

`data/issue11_nonlinear_turnaround_primary_summary_2026-12-17.csv` holds one row for each of the 180 trajectories, computed with the code merged in PR #25. One row is reproduced by

```bash
python research/run_issue11_source_free_nonlinear_case_2026-12-16.py --case-id 1 --max-step 0.0025 --cosmic-max-step 100
```

The headline counts of Section 1 are checked against the table by `tests/test_issue11_closing_report.py`.
