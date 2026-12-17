# RFT Cosmology — Mathematical Registry

**Audit date:** 2026-12-12
**Purpose:** source-controlled register of mathematical statements, proof
methods, dependencies, and unresolved bridges relevant to RFT cosmology.

This file records mathematical evidence. It does not promote a graph theorem
to a physical law without a separate physical derivation.

## 1. Source snapshots

The audit uses these repository states:

| Project | Audited main revision |
|---|---|
| RFT-Cosmology-Genesis | `74d6855bcbfe114739e8b4d7d21174687e274122` |
| Evgeny-Theorem | `9e1dac3061f1c02b7b3e5c91db2f026247fa6c96` |
| Phi-Genesis | `4f4226e9eb967bf6e95381c049f10ce1f65d0a7d` |

This is a historical source audit frozen at the revisions listed above. The Python package has no runtime dependency on either upstream repository. Since this snapshot, the current Lean Lake project has pinned Evgeny-Theorem at commit `3d998040849946e256611524d5b4245c28235d3f` for higher-moment recurrence proofs. The local H⁴ scalar proof remains separate from the upstream H⁴ operator theorem, and Phi-Genesis remains a reference-only project rather than a package dependency.

## 2. SU(2) H⁴ trace-defect theorem

For the specified non-commuting SU(2) operator and its commuting control on
the Sierpiński-gasket graph, Evgeny-Theorem establishes

$$
\Delta_m^{(4)}(\theta)
=-16(3^{m-1}+1)\sin^2(\theta/2),
\qquad m\geq1.
$$

The two-component operator dimension is

$$
N_m=3^{m+1}+3.
$$

The normalized scalar invariant used by Cosmology is

$$
I_m(\theta)=\frac{\Delta_m^{(4)}(\theta)}{N_m}
=-16\frac{3^{m-1}+1}{3^{m+1}+3}\sin^2(\theta/2).
$$

Its exact limit and finite-level remainder are

$$
I_\infty(\theta)=-\frac{16}{9}\sin^2(\theta/2),
$$

$$
I_m(\theta)-I_\infty(\theta)
=-\frac{32}{9(3^m+1)}\sin^2(\theta/2).
$$

At $\theta=\pi/2$, $I_\infty=-8/9$.

**Evidence boundary**

- The upstream matrix trace-defect theorem is Lean-checked in Evgeny-Theorem.
- Cosmology independently formalizes the normalized scalar formula, exact
  remainder, decomposition, and convergence in
  `formalization/lean/CosmologyGenesis.lean`.
- The local H⁴ scalar proof does not import the upstream H⁴ operator theorem;
  its relationship to the source result is the stated normalization.
- Separately, the current `HigherMoments.lean` module imports upstream SU(2)
  recurrence theorems from the pinned Evgeny-Theorem dependency.

Sources:
- [Evgeny-Theorem: theorem statement](https://github.com/RFT-SIRM/Evgeny-Theorem/blob/9e1dac3061f1c02b7b3e5c91db2f026247fa6c96/THEOREM.md)
- [Cosmology: scalar formalization](https://github.com/RFT-SIRM/RFT-Cosmology-Genesis/blob/74d6855bcbfe114739e8b4d7d21174687e274122/formalization/lean/CosmologyGenesis.lean)

## 3. Higher SU(2) moments

The moments are separate mathematical results. Their proof boundaries must
remain visible.

**Current status (17 December 2026).** The H¹² finite `3 → 4` bridge is now an
upstream Lean theorem in the pinned dependency and is imported by the current
`HigherMoments.lean` module. The H⁶/H⁸ finite `2 → 3` transitions remain exact
symbolic certificates outside the Lean kernel. The table below records the
12 December audit snapshot and should not be read as the current H¹² status.

| Moment | Established statement | Remaining boundary |
|---|---|---|
| H⁶ | Lean recurrence for $m\geq3$; combined formula for $m\geq2$ | The exceptional $m=2\to3$ transition is an exact Gaussian-integer polynomial certificate, not yet a Lean-kernel theorem |
| H⁸ | Lean recurrence for $m\geq3$; combined formula for $m\geq2$ | The exceptional $m=2\to3$ transition is an exact sparse-polynomial certificate, not yet a Lean-kernel theorem |
| H¹⁰ | Unconditional Lean affine recurrence for $m\geq4$, affine form for $m\geq5$ | The level-five correction is an exact finite trace expression, not yet an expanded trigonometric polynomial |
| H¹² | Lean recurrence and affine form for $m\geq3$ | The explicit polynomial identities for the finite initial term and recurrence constant are exact symbolic certificates, not yet Lean-kernel theorems |

The H⁶/H⁸ normalized formulas and remainders are implemented in
`src/spectral_moments.py`. The current Cosmology model does not assign
independent physical coupling constants to H⁶, H⁸, H¹⁰, or H¹².

Source:
- [Evgeny-Theorem: higher-moment proof status](https://github.com/RFT-SIRM/Evgeny-Theorem/blob/9e1dac3061f1c02b7b3e5c91db2f026247fa6c96/docs/HIGHER_MOMENTS.md)

## 4. Phi-Genesis spectral results

Phi-Genesis studies a different graph-operator family: the signless Sierpiński
graph Laplacian and its diagonally gauge-conjugate signed matrix.

For the specified graph matrices, the Lean development establishes:

1. Signed/signless gauge equivalence.
2. A separate all-level lower bound $\lambda_{\min}\geq1$.
3. Identification of the selected $A_1$ Schur root with the least eigenvalue
   for levels $N=6+n$.
4. Convergence of those least eigenvalues to a limit $\lambda_\infty$.

The exact rational enclosure is

$$
L\leq\lambda_\infty\leq U,
$$

where

$$
L=\frac{1309128920280813421888623088170810187}{10^{36}},
\qquad
U=\frac{1309128920280813421888623088170810189}{10^{36}},
$$

and $U-L=2\cdot10^{-36}$.

For the selected root sequence, with
$\delta_n=\lambda_{n+1}-\lambda_n$, Lean also proves

$$
\lim_{n\to\infty}\frac{\delta_{n+1}}{\delta_n^2}
=-\frac{A_\infty}{2\lambda_\infty}.
$$

**Open boundaries**

- No closed form for $\lambda_\infty$ is established.
- An effective finite-index error bound for the quadratic ratio remains open.
- Identification with the external $\theta=2\pi$ operator remains open.
- The all-level convergence theorem starts at $N=6$; lower levels have separate
  finite-level certificates.
- The full spectral-decimation exceptional set remains open.

**Critical distinction**

The Phi-Genesis signed/signless Laplacian is not the non-commuting SU(2)
operator of Evgeny-Theorem. Sharing the Sierpiński graph geometry does not
prove operator equivalence. No physical identification of
$\lambda_\infty$ as a cosmological constant or measured physical constant is
currently established.

Sources:
- [Phi-Genesis: Lean proof map](https://github.com/RFT-SIRM/Phi-Genesis/blob/4f4226e9eb967bf6e95381c049f10ce1f65d0a7d/computational/spectral_gap_theta_2pi/PROOF_MAP.md)
- [Phi-Genesis: spectral limit](https://github.com/RFT-SIRM/Phi-Genesis/blob/4f4226e9eb967bf6e95381c049f10ce1f65d0a7d/docs/spectral-limit.md)
- [Phi-Genesis: open problems](https://github.com/RFT-SIRM/Phi-Genesis/blob/4f4226e9eb967bf6e95381c049f10ce1f65d0a7d/docs/open-problems.md)

## 5. Formalized H⁴ refinement and state-count law

The local Lean development now connects the abstract affine recurrence
directly to the SU(2) H⁴ trace defect.

The raw trace defect is

$$
D_m^{(4)}(\theta)
=-16(3^{m-1}+1)\sin^2(\theta/2),
$$

and Lean proves the recurrence

$$
D_{m+1}^{(4)}=3D_m^{(4)}+32\sin^2(\theta/2).
$$

The general affine-refinement theorem and its normalized state-count
specialization are proved in
`formalization/lean/CosmologyGenesis/SpectralScaling.lean`.

For $N_m=3^{m+1}+3$, the normalized invariant has the exact decomposition

$$
I_m(\theta)=
-\frac{16}{9}\sin^2(\theta/2)
-\frac{32}{3N_m}\sin^2(\theta/2).
$$

The H⁴ multiplier therefore satisfies

$$
q_m(\theta,\epsilon)=
1-\frac{16\epsilon}{9}\sin^2(\theta/2)
-\frac{32\epsilon}{3N_m}\sin^2(\theta/2).
$$

The following results are machine-checked in
`formalization/lean/CosmologyGenesis.lean`:

- `rftInvariant_stateCount_explicit`: exact remainder in terms of $N_m$;
- `rftH4CouplingFactor_stateCount_decomposition`: exact state-count
  decomposition of the multiplier;
- `rftInvariant_nonpos` and `rftInvariant_lowerBound`:
  $-8/3\leq I_m(\theta)\leq0$;
- `rftH4CouplingFactor_positive_iff`: strict positivity at every level and
  every real angle holds exactly when $\epsilon<3/8$;
- `rftH4CouplingFactor_nonpos_at_boundary`: sharpness at $m=1,\theta=\pi$.

The positivity theorem concerns the stated phenomenological multiplier. It
does not derive the parameter from physical dynamics or observations.

**Verification:** local `lake build CosmologyGenesis` completed successfully
with Lean 4.33.1 on 2026-12-12 (8708 jobs). Two non-fatal
`unnecessarySeqFocus` style warnings remain in `SpectralScaling.lean`.

This closes the formal H⁴ state-count and positivity stage. It does not close
the physical interpretation of $N_m$ or establish a relation between graph
refinement and cosmic time or scale factor.

## 6. Mathematical conclusions available to Cosmology

The established inputs support the following mathematical programme:

- exact finite-level H⁴ invariant, state-count correction, and sharp
  positivity domain for the Pass-1 multiplier;
- separately established H⁶/H⁸/H¹⁰/H¹² recurrence results with their stated
  proof boundaries;
- a separate signed-graph spectral limit and a quadratic root-shift theorem;
- a general normalization theorem for affine refinement recurrences.

They do **not** yet establish:

- an equivalence between the SU(2) and signed-Z₂ operators;
- a map from graph refinement level $m$ to cosmic time or scale factor;
- a physical interaction that couples the invariant to photons or gravity;
- a new Friedmann equation;
- an observational detection or a new physical law.

A cosmological interpretation must be derived separately and must not be
inserted as an unstated mathematical premise.
