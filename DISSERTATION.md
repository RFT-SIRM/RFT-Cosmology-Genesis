# A Spectral Invariant and Reduced Cosmology Models: Exact Results and a Finite-Grid Study of the Source-Free Radion/Wilson-Line Sector

## Research dissertation

**Author:** Evgeny Zaprudnov  
**Research group:** RFT-SIRM  
**Version:** 1.0  
**Date:** 17 December 2026

---

## Abstract

This dissertation collects what the repository establishes about a scalar spectral invariant, its use in a reduced phenomenological cosmology, and a numerical study of a homogeneous radion and Wilson-line system. The invariant is the fourth-moment trace defect of the SU(2)-connected operators of the Sierpiński gasket, divided by the dimension of the Hilbert space. Its exact finite-level remainder, its limit and its sharp bounds are proved in Lean 4. A coupling of this invariant to the photon sector is defined as an ansatz; the exact condition for its positivity is proved, but its physical origin is not derived. A separate classical computation of 180 trajectories finds no sustained radiation-like phase within the tested finite grid and integration window of the source-free homogeneous radion/Wilson-line system. This is a finite-grid result, not a no-go theorem for radiation production or for other sectors. No observational claim is made.

**Keywords:** spectral invariant; Sierpiński gasket; phenomenological coupling; acoustic scale; radion; Wilson line; Lean 4.

---

## 1. Scope and status of the results

| Statement | Status |
|---|---|
| Exact value, limit and remainder of the normalized H⁴ invariant | Lean theorem |
| Sharp bounds of the invariant | Lean theorem |
| Normalized H⁶, H⁸, H¹⁰, H¹² sequences and their limits | Lean theorems with the starting levels and boundaries of Section 3 |
| The coupling factor is positive at every level and angle exactly when ε < 3/8 | Lean theorem |
| Zero-coupling acoustic-scale control | Reproducible numerics |
| No sustained radiation-like phase in the tested source-free homogeneous radion / Wilson-line grid | Numerical, finite grid and integration window |
| Physical origin of ε, any link between the refinement index and cosmic time | Not established |
| Agreement with observations | Not established, not claimed |

## 2. The invariant

For the non-commuting SU(2) operator H and its commuting control H_C on the level-m gasket graph, the source theorem gives the fourth-moment trace defect for every m ≥ 1 and every real θ. The Hilbert-space dimension is N_m = 3^(m+1) + 3. The invariant is the defect divided by N_m:

```math
I_m(\theta) = -16\,\frac{3^{m-1}+1}{3^{m+1}+3}\,\sin^2\left(\frac{\theta}{2}\right).
```

**Theorem 2.1 (exact remainder).** With

```math
I_\infty(\theta) = -\frac{16}{9}\sin^2\left(\frac{\theta}{2}\right)
```

one has for every m ≥ 1 and every real θ

```math
\boxed{
I_m(\theta)-I_\infty(\theta)
=-\frac{32}{9\,(3^m+1)}\sin^2\left(\frac{\theta}{2}\right),
}
```

and I_m(θ) tends to I_∞(θ). At θ = π/2 this gives I_∞ = −8/9 and I_m + 8/9 = −16/(9(3^m + 1)).

*Proof.* Since 3^(m−1) + 1 = (3^m + 3)/3 and 3^(m+1) + 3 = 3(3^m + 1), the invariant equals −(16/9)(1 + 2/(3^m + 1)) sin²(θ/2). ∎

**Theorem 2.2 (bounds).** For every m ≥ 1 and real θ

```math
-\frac{8}{3}\;\le\; I_m(\theta)\;\le\; 0 ,
```

and the lower bound is attained at m = 1, θ = π.

Lean declarations: **rftInvariant_remainder**, **rftInvariant_exact_decomposition**, **rftInvariant_tendsto**, **rftInvariant_nonpos**, **rftInvariant_lowerBound**, in **formalization/lean/CosmologyGenesis.lean**. The operator-level H⁴ trace-defect theorem is proved in the upstream Evgeny's Theorem repository. This repository separately defines the scalar invariant from the corresponding closed-form expression and proves its finite-level remainder, bounds, and convergence. Evgeny's Theorem is pinned as a dependency for the imported higher-moment recurrences; this repository does not claim a Lean-checked bridge from the upstream matrix trace theorem to the local scalar definition.

## 3. Higher moments

The normalized sequences for the sixth, eighth, tenth and twelfth moments are defined from the recurrences proved in Evgeny-Theorem. Lean proves for each of them an exact normalized decomposition and a limit (**normalizedH6_exact**, **normalizedH6_tendsto**, and the analogues for H⁸, H¹⁰, H¹²).

| Moment | Starting level of the Lean sequence | Boundary |
|---|---|---|
| H⁶, H⁸ | 3 | The finite 2 → 3 transition is an exact symbolic certificate outside the Lean kernel |
| H¹⁰ | 5 | The correction coefficient remains an exact finite trace expression |
| H¹² | 3 | The 3 → 4 recurrence bridge is Lean-proved upstream; explicit polynomial identities for the two finite base quantities are exact certificates outside the Lean kernel |

These sequences are spectral diagnostics. None of them is coupled to a cosmological quantity. The signed-flux H¹⁰ computation of Phi-Genesis concerns a different operator and is not used here.

## 4. The phenomenological coupling

The reduced model multiplies the photon sector by

```math
q_m(\theta) = 1+\varepsilon\, I_m(\theta),
```

with a free parameter ε. Its limit is q_∞ = 1 − (16ε/9) sin²(θ/2), and q_m − q_∞ = −(32ε/(9(3^m + 1))) sin²(θ/2). This is an ansatz: it is not derived from an action or from field equations, and the refinement index m is not identified with time, redshift or the scale factor.

**Theorem 4.1.** The factor q_m(θ) is positive for every m ≥ 1 and every real θ if and only if ε < 3/8.

*Proof.* By Theorem 2.2, q_m ≥ 1 − 8ε/3 when ε ≥ 0, with equality at m = 1, θ = π. For ε < 0 the factor is at least 1. ∎

Lean declarations: **rftH4CouplingFactor_positive_iff**, **rftH4CouplingFactor_nonpos_at_boundary**.

## 5. The reduced acoustic calculation

The code in **src/cosmology.py** computes a background expansion, a sound horizon, a comoving distance and the acoustic scale θ_s = r_s/χ, with the baryon-to-photon ratio scaled by 1/q_m. It is not a Boltzmann solver. With ε = 0 the result does not depend on m or θ, and the committed constants give

```math
r_s = 144.47524851266485,\qquad
\chi = 13894.151642738916,\qquad
\theta_s = 0.010398277795403768 .
```

An older archival value of θ_s is not reproduced; it differs by about 28 ppm, and its provenance is not recorded. It is kept only as an unverified historical reference. No likelihood for ε and no posterior are computed.

## 6. The radion and Wilson-line study

The study of Issue #11 integrates the homogeneous two-field system (radion and Wilson-line phase) with a hybrid e-fold and cosmic-time solver, without any external fluid. The full report is **research/ISSUE11_CLOSING_REPORT_2026-12-17.md**, and the table of the 180 trajectories is in **research/data/**.

**Result.** Of 180 trajectories, 168 cross the surface V = 0, reach H = 0 and continue into contraction until H/H_ref = −0.1. The 12 trajectories with θ = π and Z₀ = 0 expand for the whole budget of 8 e-folds. The longest interval with |w − 1/3| ≤ 0.05 is below 0.003 e-folds. The potential at H = 0 is negative in all 168 cases.

**Numerical controls.**

| Control | Maximum |
|---|---:|
| Friedmann constraint, relative | 7.0·10⁻⁹ |
| Angular momentum, relative | 3.8·10⁻⁹ |
| Nonlinear against linear, small amplitude | 6.9·10⁻⁹ |
| Step refinement | 1.3·10⁻¹⁰ |

The equations of motion are tested to be invariant under θ → 2π − θ at the level of the right-hand side. The mirrored trajectories agree within max(2·10⁻⁶ rad, 10⁻⁸|θ − π|), because the unwrapped phase reaches about 10⁶ rad.

**Dependence on the background.** With a prescribed radiation fluid the linear entropy-mass analysis found no tachyonic interval on the sampled interval. Without it the covariant entropy mass is negative over a substantial part of the interval, and the total frequency is negative in 93 of 96 finite-k integrations. The first statement does not carry over to the second background.

**The phase barrier.** The phase-dependent fraction of the potential falls below 10⁻² by N ≈ 0.42 and below 10⁻⁶ by N ≈ 1.68, so the angular restoring force becomes negligible early. A significant H⁴-dependent contribution is not established: no H⁴ amplitude is derived from the five-dimensional field content.

## 7. What is not established

- a physical derivation of ε or of the ansatz q_m = 1 + εI_m;
- a relation between the refinement index and a cosmological variable;
- a radiation sector derived from the five-dimensional action, particle production, thermalization, or backreaction;
- metric-coupled perturbations, behaviour beyond the contraction cutoff, any bounce;
- a full Boltzmann treatment, a TT/TE/EE likelihood, a Bayesian posterior for ε;
- any comparison with observations, or any statement about dark matter.

## 8. Formalization and reproducibility

The Lean project is in **formalization/lean/** and pins the repository Evgeny-Theorem for the operator-level recurrences. It contains no `sorry`, `admit`, `native_decide` or project-specific `axiom`.

```bash
python -m pytest -q
cd formalization/lean && lake build
```

One trajectory of Section 6 is reproduced by

```bash
python research/run_issue11_source_free_nonlinear_case_2026-12-16.py --case-id 1 --max-step 0.0025 --cosmic-max-step 100
```

## 9. Open questions

1. Derive ε, or reject the coupling, from a cosmological action.
2. Establish or exclude a relation between the refinement index and a cosmological variable.
3. Derive a radiation sector from the five-dimensional action ([Issue #27](https://github.com/RFT-SIRM/RFT-Cosmology-Genesis/issues/27)).
4. Validate the reduced background against a documented baseline, then implement a Boltzmann treatment and a likelihood.

## 10. Conclusion

The mathematical layer is exact within its stated definitions and proof boundaries: the scalar invariant, its remainder, its bounds, and the positivity condition of the coupling are Lean theorems. The physical layer remains open. The coupling is an ansatz without a physical derivation, no observational statement is made, and the finite-grid radion/Wilson-line calculation finds no sustained radiation-like phase in the tested source-free homogeneous zero-mode sector. This is not a no-go theorem for radiation production or for a broader radiation sector.

## Relation to the other parts of the programme

The invariant comes from Evgeny-Theorem. The operators of Phi-Genesis are different objects, and no result there is used here.

