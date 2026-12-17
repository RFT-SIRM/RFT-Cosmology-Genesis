# Research Status

**Status:** a Lean-checked spectral mathematics layer, reproducible computational diagnostics, and a reduced phenomenological cosmology model. The physical interpretation remains exploratory.

The project separates source theorems, normalized spectral diagnostics, numerical implementation, and physical assumptions. A result in one layer is not evidence for a claim in another.

## Established mathematical input

- Evgeny's Theorem proves the SU(2) H⁴ trace defect for every refinement level $m\geq1$ and real angle.
- Dividing by the SU(2) Hilbert-space dimension $N_m=3^{m+1}+3$ gives the H⁴ invariant used here.
- This repository machine-checks the scalar finite-level remainder, exact decomposition, and convergence theorem in formalization/lean/CosmologyGenesis.lean.
- The Lean package pins Evgeny's Theorem at commit `3d998040849946e256611524d5b4245c28235d3f` and imports its operator-level SU(2) recurrences.
- This repository proves exact normalized decompositions and limits for H⁶/H⁸ from level 3, H¹⁰ from level 5, and H¹² from level 3. The H⁶/H⁸ exceptional `2 → 3` transitions remain exact symbolic certificates outside the Lean kernel.
- The H¹⁰ source recurrence is unconditional for $m\geq4$; the local normalized sequence is anchored at level 5. Its correction remains an exact finite trace expression. The H¹² source proof includes the finite `3 → 4` bridge.

## Implemented computational layer

- H⁴ invariant and phenomenological coupling in src/model.py;
- reduced background expansion, sound horizon, comoving distance, acoustic scale, and scaled peak-position proxy in src/cosmology.py;
- normalized H⁶/H⁸ diagnostics and their exact algebraic finite-level remainders in src/spectral_moments.py;
- Lean-checked normalized H⁶/H⁸/H¹⁰/H¹² sequences and limits in formalization/lean/CosmologyGenesis/HigherMoments.lean;
- regression tests for invariant, higher-moment reference values, background normalization, sound-speed behavior, and the zero-coupling acoustic-scale control.

The Lean project pins and imports Evgeny-Theorem for the higher-moment recurrences. The local H⁴ scalar definition and its remainder/convergence proofs remain explicit in this repository; the upstream graph/operator development is reused through the dependency and is not duplicated.

## Radion / Wilson-line sector

The source-free homogeneous study of Issue #11 is summarised in [research/ISSUE11_CLOSING_REPORT_2026-12-17.md](research/ISSUE11_CLOSING_REPORT_2026-12-17.md). No sustained radiation-like phase was found on the tested grid: 168 of 180 trajectories reach H = 0 and enter contraction, while the 12 exactly symmetric cases remain expanding for the full eight-e-fold integration budget. The longest sampled interval within the report's radiation-like equation-of-state tolerance is below 0.003 e-folds. These are finite-grid classical numerics; they do not establish a radiation bath, a bounce, global stability, or a complete cosmological solution.

## Not established

- a physical derivation of the photon-sector parameter $\epsilon$;
- a derivation of the ansatz $q_m=1+\epsilon I_m$ from a cosmological action or field equations;
- a full Boltzmann treatment of recombination, diffusion damping, and perturbation evolution;
- a TT/TE/EE likelihood or Bayesian posterior for $\epsilon$;
- observational evidence that the proposed coupling exists or explains the CMB;
- a justified physical coupling of H⁶, H⁸, H¹⁰, or H¹² to any cosmological sector.

## Required next scientific steps

1. Preserve the source-valid starting levels and external-certificate boundary for H⁶/H⁸; keep the SU(2) and signed-Z₂ operators distinct.
2. Derive or reject a physical mechanism for the H⁴ photon-sector ansatz; do not add higher-moment coupling coefficients without such a derivation.
3. Validate the reduced background calculations against a documented baseline.
4. Only then proceed to a full Boltzmann implementation and observational likelihood analysis.
