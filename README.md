<h1 align="center">RFT-Cosmology-Genesis</h1>
<p align="center">
  <sub>EXACT SPECTRAL INVARIANTS / REDUCED COSMOLOGY / HIGHER-DIMENSIONAL DYNAMICS</sub>
</p>

<p align="center">
  <a href="https://github.com/RFT-SIRM/Evgeny-Theorem/blob/main/THEOREM.md"><img src="badges/01-su2-foundation.svg" width="148" height="30" alt="SU(2) theorem, pinned upstream mathematical foundation"></a>&nbsp;&nbsp;  <a href="EXACT_INVARIANT_REMAINDER_THEOREM.md"><img src="badges/02-h4-invariant.svg" width="148" height="30" alt="Exact H4 scalar invariant, limit and finite-level remainder"></a>&nbsp;&nbsp;  <a href="SPECTRAL_MOMENT_DOSSIER.md"><img src="badges/03-higher-moments.svg" width="148" height="30" alt="Higher spectral moments H6 H8 H10 and H12 with stated proof boundaries"></a>&nbsp;&nbsp;  <a href="formalization/lean/CosmologyGenesis.lean"><img src="badges/04-lean-formalization.svg" width="148" height="30" alt="Lean formalization of the scalar invariant and normalized higher-moment limits"></a>&nbsp;&nbsp;  <a href="MODEL_SPEC.md"><img src="badges/05-pass1-cosmology.svg" width="148" height="30" alt="Pass-1 reduced phenomenological cosmology model"></a>
</p>
<p align="center">
  <a href="PHYSICAL_MODEL_SPEC.md"><img src="badges/06-physical-derivation.svg" width="148" height="30" alt="Physical derivation remains open; see physical model specification"></a>&nbsp;&nbsp;  <a href="research/ISSUE11_CLOSING_REPORT_2026-12-17.md"><img src="badges/07-radion-wilson-line.svg" width="148" height="30" alt="Source-free finite-grid radion and Wilson-line dynamics study"></a>&nbsp;&nbsp;  <a href="research/KK_TOWER_SPECIES_CUTOFF_2026-12-15.md"><img src="badges/08-kk-tower-audit.svg" width="148" height="30" alt="Kaluza-Klein tower accessibility and species-cutoff audit"></a>&nbsp;&nbsp;  <a href="research/PLANCK_CMB_CHECKPOINT_2026-11-13.md"><img src="badges/09-planck-camb.svg" width="148" height="30" alt="Separate exploratory standard-gravity Planck and CAMB diagnostics"></a>&nbsp;&nbsp;  <a href="RESEARCH_STATUS.md"><img src="badges/10-research-status.svg" width="148" height="30" alt="Research status, evidence boundaries and open questions"></a>
</p>
</div>

## The RFT-SIRM research programme

The mathematical and cosmological core of the RFT-SIRM research programme is represented across five closely related repositories.

| Repository | Subject | Established | Open |
|---|---|---|---|
| [Evgeny-Theorem](https://github.com/RFT-SIRM/Evgeny-Theorem) | SU(2)-connected operators on Sierpiński gaskets and simplices | Exact fourth-moment identity at every level, on the gasket and on simplices of every dimension d ≥ 2 (Lean) | Lean proofs of some finite certificates for higher moments |
| [Phi-Genesis](https://github.com/RFT-SIRM/Phi-Genesis) | Spectrum of signed and signless gasket Laplacians | Convergence of the least eigenvalue and the quadratic root-shift law (Lean) | Effective error bound, exceptional set, link to the external operator |
| [RFT-Cosmology-Genesis](https://github.com/RFT-SIRM/RFT-Cosmology-Genesis) (this repository) | A scalar spectral invariant and reduced cosmology models | Lean-checked exact limit of the scalar H⁴ invariant; no sustained radiation-like phase found on the tested source-free homogeneous radion / Wilson-line grid | Physical derivation of the coupling; a radiation sector |
| [Evgeny-s-Theory-of-Everything](https://github.com/RFT-SIRM/Evgeny-s-Theory-of-Everything) | Synthesis, dissertation and evidence ledger | Pinned source revisions and a claim-by-claim status record | A proved bridge between the operator families |
| [General-Field-Theory](https://github.com/RFT-SIRM/General-Field-Theory) | Charged two-component fields on the programme's graphs and their effective action | Written proofs and exact finite certificates for the trace defects of the effective action; not Lean-checked | See its OPEN_PROBLEMS.md |

The operators and models differ: a result in one repository does not carry over to another without a proof. The name “Theory of Everything” denotes the programme, not a completed physical theory.

**Dissertation:** [DISSERTATION.md](DISSERTATION.md) — the invariant, the phenomenological coupling and the radion / Wilson-line study.

## Contents

- [Project at a glance](#project-at-a-glance)
- [Mathematical foundation](#mathematical-foundation)
- [What is implemented](#what-is-implemented)
- [Planck/CAMB research update — 13–14 November 2026](#planckcamb-research-update--1314-november-2026)
- [Reproducibility](#reproducibility)
- [Repository map](#repository-map)
- [Mathematical lineage](#mathematical-lineage)
- [Citation and license](#citation-and-license)

## Project at a glance

**RFT-Cosmology-Genesis** investigates a narrowly defined connection between exact spectral invariants and a reduced phenomenological cosmology model. It also contains a separate, exploratory standard-gravity Planck/CAMB diagnostic study. These are two different research tracks; the Planck/CAMB calculations do **not** fit or constrain the RFT coupling introduced below.

| Track | What is in this repository | Current evidence |
|---|---|---|
| Exact H⁴ input | An SU(2) trace-defect theorem upstream and an independent scalar invariant formalization here | Exact formula and scalar finite-level remainder/convergence are Lean-checked in their respective projects |
| Higher moments | Lean-normalized SU(2) H⁶/H⁸/H¹⁰/H¹² trace-defect sequences | Exact normalized decompositions and limits are kernel-checked from levels 3, 3, 5, and 3; the H⁶/H⁸ level-2-to-3 bridges remain external exact certificates |
| RFT Pass-1 cosmology | A reduced background and acoustic-scale calculation using a phenomenological photon-sector ansatz | Software model and regression tests; no physical derivation of the coupling |
| Planck/CAMB diagnostics | A separate fixed-zero-CDM experiment with native Planck low-ℓ TT/EE, Plik-lite TTTEEE, and lensing | Conditional numerical scans and likelihood-domain diagnostics; no valid free six-parameter zero-CDM minimum |

> [!IMPORTANT]
> **Research status.** The RFT photon-sector ansatz has not been derived from a covariant action or field equations and is not implemented as a perturbation model in CAMB or CLASS. The zero-CDM Planck/CAMB work is exploratory and has not produced a validated optimized minimum or a statistically calibrated model comparison. No observational constraint on the RFT coupling ε is claimed. This repository does not establish that dark matter is disproved.

## Mathematical foundation

### Graph dimension and H⁴ trace defect

For the Sierpiński-gasket graph at refinement level m,

```math
|V_m|=(3^{m+1}+3)/2,\quad N_m=2|V_m|=3^{m+1}+3.
```
where Nₘ is the dimension of the two-component SU(2) operator.

The exact fourth-moment trace defect established in [Evgeny's Theorem](https://github.com/RFT-SIRM/Evgeny-Theorem/blob/main/THEOREM.md) is

```math
\Delta_m(H^4,\theta)=-16(3^{m-1}+1)\sin^2(\theta/2),\quad m\geq1.
```
After normalization by Nₘ, the scalar invariant used in this repository is

```math
I_m(\theta)=-16\frac{3^{m-1}+1}{3^{m+1}+3}\sin^2(\theta/2).
```
Its exact limit and finite-level remainder are

```math
I_\infty(\theta)=-\frac{16}{9}\sin^2(\theta/2).
```
```math
I_m(\theta)-I_\infty(\theta)=-\frac{32}{9(3^m+1)}\sin^2(\theta/2).
```
In particular, at θ = π/2,

```math
I_\infty=-\frac{8}{9}.
```
The H⁴ scalar formula, exact remainder, decomposition, and convergence are formalized in [CosmologyGenesis.lean](formalization/lean/CosmologyGenesis.lean). The Lean package also pins [Evgeny's Theorem](https://github.com/RFT-SIRM/Evgeny-Theorem) at commit `3d998040849946e256611524d5b4245c28235d3f` and imports its higher-moment recurrence proofs. The upstream graph/operator construction is reused rather than copied. The local H⁴ scalar proof remains separately stated; no new operator-to-scalar bridge is claimed here.

### Pass-1 phenomenological coupling

The model maps the finite-level invariant into a trial photon-sector factor

```math
q_m(\theta,\epsilon)=1+\epsilon I_m(\theta).
```
This is a **phenomenological ansatz**, not a derived interaction law. The parameter ε is not observationally constrained by the Planck/CAMB experiment documented here. See [MODEL_SPEC.md](MODEL_SPEC.md) and [LIMITATIONS.md](LIMITATIONS.md).

### Higher spectral moments

The Lean module [HigherMoments.lean](formalization/lean/CosmologyGenesis/HigherMoments.lean) imports the upstream SU(2) recurrences and proves exact normalized decompositions and limits for H⁶, H⁸, H¹⁰, and H¹². The local sequences start at levels 3, 3, 5, and 3 respectively. For H⁶/H⁸, the source recurrences begin at level 3; the exceptional `2 → 3` transitions remain exact symbolic certificates outside the Lean kernel. H¹⁰ uses the unconditional upstream recurrence (valid for `m ≥ 4`) and starts this local normalized sequence at level 5. H¹² includes the upstream finite `3 → 4` bridge. The H⁶/H⁸ finite-level implementations remain available in [src/spectral_moments.py](src/spectral_moments.py).

The H¹⁰ and H¹² correction coefficients retain their exact finite trace-expression form; no expanded trigonometric polynomial is asserted. Phi-Genesis studies a different signed-graph operator and is not interchangeable with the noncommutative SU(2) operator used here.

Full formulas, normalization conventions, and proof boundaries are collected in the [Spectral Moment Dossier](SPECTRAL_MOMENT_DOSSIER.md).

## What is implemented

| Component | Implementation | Scope |
|---|---|---|
| H⁴ invariant and Pass-1 coupling | [src/model.py](src/model.py) | Exact scalar invariant and phenomenological factor |
| Background cosmology | [src/cosmology.py](src/cosmology.py) | Expansion history, sound horizon, comoving distance, acoustic scale, and a scaled peak-position proxy |
| H⁶/H⁸ diagnostics | [src/spectral_moments.py](src/spectral_moments.py) | Normalized finite-level formulas, limits, and remainders |
| Lean spectral formalization | [CosmologyGenesis.lean](formalization/lean/CosmologyGenesis.lean), [HigherMoments.lean](formalization/lean/CosmologyGenesis/HigherMoments.lean), [SpectralScaling.lean](formalization/lean/CosmologyGenesis/SpectralScaling.lean) | H⁴ scalar invariant; normalized H⁶/H⁸/H¹⁰/H¹² limits |
| Python regression suite | [tests/](tests/) | Invariant, spectral-moment, and reduced-background checks |

### Radion / Wilson-line research status — 17 December 2026

The latest source-free homogeneous study is recorded in the [Issue #11 closing report](research/ISSUE11_CLOSING_REPORT_2026-12-17.md). On the tested grid, 168 of 180 trajectories reach H = 0 and enter contraction; the 12 exactly symmetric trajectories remain expanding for the full eight-e-fold integration budget. The longest sampled interval within the report's radiation-like equation-of-state tolerance is below 0.003 e-folds. These are finite-time classical numerical results: they do not establish a radiation bath, a bounce, global stability, or a complete cosmological solution.

The background calculator is not a full Boltzmann solver. It does not calculate recombination perturbations, diffusion damping, or the full TT/TE/EE spectra.

## Planck/CAMB research update — 13–14 November 2026

This is a **separate standard-gravity diagnostic track**. The tested external configuration fixed ω<sub>c</sub>h² = 0, used `lens_potential_accuracy = 0`, and evaluated:

- Planck 2018 native low-ℓ TT;
- Planck 2018 native low-ℓ EE;
- native Plik-lite TTTEEE (not the full Planck Plik likelihood);
- native Planck lensing.

The external environment was Python 3.14.2, CAMB 2.0.5, Cobaya 3.6.2, iminuit 2.33.0, NumPy 2.5.4, and SciPy 1.18.1. These external likelihood calculations are not run by the repository's ordinary `pytest` suite.

### 1. Best observed conditional zero-CDM grid point

A refined 3 × 3 × 3 conditional grid produced a best observed point with all four likelihood components finite:

| Parameter | Value |
|---|---:|
| H<sub>0</sub> | 100.0 (upper prior boundary) |
| ω<sub>b</sub>h² | 0.01885 |
| ω<sub>c</sub>h² | 0 (fixed) |
| A<sub>s</sub> | 0.990 × 10⁻⁹ |
| n<sub>s</sub> | 1.026 |
| τ | 0.24195 |
| A<sub>planck</sub> | 1.0008 |

```math
-\log P=71202.82490850563,\quad \chi^2_{\rm CMB}=142454.95099736075.
```
| Likelihood contribution | χ² |
|---|---:|
| Planck low-ℓ TT | 175.662245228572 |
| Planck low-ℓ EE | 435.067184170785 |
| Native Plik-lite TTTEEE | 132375.342744373309 |
| Native Planck lensing | 9468.878823588093 |
| **Total** | **142454.950997360750** |

The same point was independently re-evaluated in two fresh Cobaya model instances, with identical displayed values. It is still only the **best observed point in a conditional grid**, not a jointly optimized fit or a global minimum. H<sub>0</sub> lies at the upper prior boundary, and the large Plik-lite contribution dominates the total.

### 2. MIGRAD failure diagnosis

Raw evaluations with make_finite = False and cached = False showed that the two replayed maximum-float objective points were rejected by the native low-ℓ TT spline-domain check. The prior, CAMB theory, low-ℓ EE, Plik-lite TTTEEE, and lensing evaluations were finite.

| Trial | Native TT domain result | Diagnosis |
|---|---|---|
| FCN24 | 18 of 28 multipoles below lower spline bounds | Rejected by native low-ℓ TT |
| FCN25 | Only ℓ = 15 below its lower bound | Rejected by native low-ℓ TT |
| FCN26 control | All 28 multipoles inside bounds | Finite control point |

At FCN25, the calibrated theory value at ℓ = 15 was 372.5417141618 against a lower spline bound of 386.8925568207 (margin −14.3508426589). At FCN26, the closest margin was +4.285950904695.

This identifies the likelihood component responsible for those two raw rejections. It does **not** establish why Minuit later generated non-finite internal coordinates; that separate optimizer failure remains unresolved.

### 3. One-dimensional native TT boundary

With the other parameters fixed at the FCN26 control point, a bisection scan found the conditional support boundary

```math
n_s^\ast=1.02374434007214.
```
at ω<sub>b</sub>h² = 0.01999994830543, H<sub>0</sub> = 99.99, and ω<sub>c</sub>h² = 0. The transition is controlled by the lower native TT spline bound at ℓ = 15. A change of 10⁻⁷ to either side changes the raw native TT result from finite to −∞.

This is a conditional boundary for one fixed-parameter slice, not a universal upper limit on n<sub>s</sub>, a prior bound, or a physical exclusion.

### 4. Completed two-dimensional conditional boundary map

The subsequent scan varied only n<sub>s</sub> and ω<sub>b</sub>h², holding the other parameters fixed at FCN26. It produced 47 refined inside/outside brackets, with 10⁻⁹ stopping tolerance in n<sub>s</sub>:

| CAMB-success branch | ω<sub>b</sub>h² interval | Samples | n<sub>s</sub>* at branch endpoints |
|---|---:|---:|---:|
| Lower | 0.01865–0.02082 | 39 | 1.0263391817 → 1.0224061117 |
| Upper | 0.02114–0.02150 | 8 | 1.0219192147 → 1.0213708216 |

**All 47 transitions are controlled by the lower native TT spline bound at ℓ = 15.** At every accepted inside point, all four likelihood components (low-ℓ TT, low-ℓ EE, Plik-lite TTTEEE, and lensing) were finite. The complete inside/outside brackets are available in the [47-row CSV dataset](research/data/conditional_lowell_tt_boundary_2026-11-14.csv).

[![Conditional native low-ℓ TT support boundary](research/figures/conditional_lowell_tt_boundary_2026-11-14.png)](research/figures/conditional_lowell_tt_boundary_2026-11-14.png)

For compact description only, let x = ω<sub>b</sub>h² − 0.02. Separate empirical regressions on the two disconnected branches are

```math
n_s^\ast\approx122.0075971x^2-1.746349867x+1.02375269.
```
```math
n_s^\ast\approx-1.532107716x+1.023667508.
```
The RMS residuals are 6.30817 × 10⁻⁶ and 2.31827 × 10⁻⁶, respectively. These are descriptive interpolants over the sampled intervals, **not physical laws or global parameter constraints**; no polynomial was fitted across the CAMB-failure gap.

### 5. CAMB recombination-domain gap

On this same fixed-parameter slice, CAMB had a low-ω<sub>b</sub>h² failure below the observed success boundary near 0.018632091697280515. It succeeded through 0.020837989546081976, then failed in a central interval whose sampled edges were approximately 0.020837989546081979 to 0.021125541386001472, and succeeded again from approximately 0.021125541386001475 (tested through 0.0215).

This is a **CAMB recombination-calculation failure region for the tested slice**. It was not interpolated across and is not a Planck likelihood rejection or a physical exclusion.

### 6. Scientific interpretation

The 13–14 November work establishes a reproducible conditional grid point, identifies the native TT spline-domain rejection in two MIGRAD trial evaluations, and completes the 47-point two-dimensional conditional boundary map.

It does **not** establish:

- a valid free six-parameter zero-CDM minimum;
- a statistically calibrated comparison or exclusion of zero CDM;
- a global upper bound on n<sub>s</sub>;
- an observational constraint on the RFT coupling ε;
- a full Planck Plik analysis (the tested high-ℓ likelihood was native Plik-lite).

The conditional boundary-mapping stage is complete. Repeating that same scan is not the next research step. The full methods, raw point table, limitations, and dated experiment log are in the [Planck/CAMB research checkpoint](research/PLANCK_CMB_CHECKPOINT_2026-11-13.md).

## Reproducibility

### Repository tests

From the repository root:

    python3 -m venv .venv
    source .venv/bin/activate
    pip install -r requirements.txt
    python -m pytest -q

The [GitHub Actions CI workflow](https://github.com/RFT-SIRM/RFT-Cosmology-Genesis/actions/workflows/ci.yml) runs the Python regression suite. The separate [Lean formalization workflow](https://github.com/RFT-SIRM/RFT-Cosmology-Genesis/actions/workflows/lean-formalization.yml) builds the full `CosmologyGenesis` library, including the higher-moment modules, on pull requests that change Lean sources and on pushes to `main`.

### Scope of the external Planck/CAMB experiment

The Planck data package, likelihood configuration files, external virtual environment, and raw Cobaya logs are kept outside this repository. They are not silently presented as part of the test suite. The committed checkpoint records the tested versions, likelihood definitions, conditional values, failure diagnostics, and interpretation limits; the refined boundary table and plot are committed alongside it.

## Repository map

| File | Purpose |
|---|---|
| [EXACT_INVARIANT_REMAINDER_THEOREM.md](EXACT_INVARIANT_REMAINDER_THEOREM.md) | H⁴ scalar invariant, exact remainder, and Lean proof boundary |
| [SPECTRAL_MOMENT_DOSSIER.md](SPECTRAL_MOMENT_DOSSIER.md) | H⁶/H⁸/H¹⁰ formulas, normalization, and cross-project proof boundaries |
| [MODEL_SPEC.md](MODEL_SPEC.md) | Pass-1 assumptions and phenomenological definitions |
| [PHYSICAL_MODEL_SPEC.md](PHYSICAL_MODEL_SPEC.md) | Physical derivation requirements and limits of the current Pass-1 ansatz |
| [research/ISSUE11_CLOSING_REPORT_2026-12-17.md](research/ISSUE11_CLOSING_REPORT_2026-12-17.md) | Latest source-free radion/Wilson-line numerical result and its validity limits |
| [RESULTS.md](RESULTS.md) | Reproducible software results and acoustic-scale baseline |
| [RESEARCH_STATUS.md](RESEARCH_STATUS.md) | Established results, open questions, and evidence status |
| [LIMITATIONS.md](LIMITATIONS.md) | Physical, numerical, and inferential limitations |
| [research/PLANCK_CMB_CHECKPOINT_2026-11-13.md](research/PLANCK_CMB_CHECKPOINT_2026-11-13.md) | Full dated Planck/CAMB diagnostic record |
| [research/data/conditional_lowell_tt_boundary_2026-11-14.csv](research/data/conditional_lowell_tt_boundary_2026-11-14.csv) | All 47 conditional boundary brackets |
| [research/figures/conditional_lowell_tt_boundary_2026-11-14.png](research/figures/conditional_lowell_tt_boundary_2026-11-14.png) | Boundary-map figure |

## Mathematical lineage

Only the following two repositories are directly relevant to the mathematical lineage described here:

- **[Evgeny's Theorem](https://github.com/RFT-SIRM/Evgeny-Theorem)** — upstream noncommutative SU(2) trace-defect theorems, including the exact H⁴ input and higher-moment recurrences.
- **[Phi-Genesis](https://github.com/RFT-SIRM/Phi-Genesis)** — a separate Sierpiński-graph spectral project, including a scalar signed Z₂ H¹⁰ programme. Its operator and proof status must not be conflated with the SU(2) moments or with this cosmology model.

Evgeny's Theorem is a pinned Lean dependency of the formalization package. Phi-Genesis remains a separate signed-graph research line and is not a dependency or mathematical input to this SU(2) formalization. The QPU architecture and invariant-battery projects are not dependencies or mathematical inputs to this cosmology codebase and are intentionally not listed as related repositories.

## Authorship and correspondence

**Evgeny Zaprudnov**  
*Research author · RFT-SIRM*

For research correspondence, use [evgeniyzaprudnov@gmail.com](mailto:evgeniyzaprudnov@gmail.com?subject=RFT-Cosmology-Genesis%20research%20enquiry). For machine-readable author and citation metadata, see [CITATION.cff](CITATION.cff).

---

## Citation and license

- Citation metadata: [CITATION.cff](CITATION.cff).
- License: [Apache License 2.0](LICENSE).

For corrections, reproducibility reports, or research questions, please use the repository's [Issues](https://github.com/RFT-SIRM/RFT-Cosmology-Genesis/issues) and [Pull Requests](https://github.com/RFT-SIRM/RFT-Cosmology-Genesis/pulls).
