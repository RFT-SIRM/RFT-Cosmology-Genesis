import Mathlib
import CosmologyGenesis.SpectralScaling
import CosmologyGenesis.HigherMoments

open Filter
open CosmologyGenesis

/-!
# Cosmology-Genesis: exact invariant remainder

This file formalizes an algebraic identity for the invariant defined in the
Python model. It does not formalize a physical interaction or observational
claim. The index is assumed positive because the source formula uses m - 1.
-/

noncomputable def rftInvariant (m : ℕ) (θ : ℝ) : ℝ :=
  -16 * (((3 : ℝ) ^ (m - 1) + 1) / ((3 : ℝ) ^ (m + 1) + 3)) *
    Real.sin (θ / 2) ^ 2

theorem rftInvariant_remainder
    (m : ℕ) (hm : 1 ≤ m) (θ : ℝ) :
    rftInvariant m θ + (16 / 9) * Real.sin (θ / 2) ^ 2 =
      -(32 / (9 * ((3 : ℝ) ^ m + 1))) * Real.sin (θ / 2) ^ 2 := by
  have hm0 : m - 1 + 1 = m := by omega
  have hpow : (3 : ℝ) ^ (m - 1) * 3 = (3 : ℝ) ^ m := by
    rw [← pow_succ, hm0]
  have hden : (3 : ℝ) ^ (m + 1) + 3 =
      3 * ((3 : ℝ) ^ m + 1) := by
    rw [pow_succ]
    ring
  have hnum : (3 : ℝ) ^ (m - 1) + 1 =
      ((3 : ℝ) ^ m + 3) / 3 := by
    rw [← hpow]
    ring
  have hnonzero : (3 : ℝ) ^ m + 1 ≠ 0 := by
    positivity
  unfold rftInvariant
  rw [hnum, hden]
  field_simp [hnonzero]
  ring


/-- The exact H4 remainder written directly in terms of the full
    two-component SU(2) state count N_m = 3^(m+1) + 3. -/
theorem rftInvariant_stateCount_explicit
    (m : ℕ) (hm : 1 ≤ m) (θ : ℝ) :
    rftInvariant m θ =
      -(16 / 9) * Real.sin (θ / 2) ^ 2
        - (32 / (3 * ((3 : ℝ) ^ (m + 1) + 3))) *
            Real.sin (θ / 2) ^ 2 := by
  have hcount :
      (3 : ℝ) * ((3 : ℝ) ^ (m + 1) + 3) =
        9 * ((3 : ℝ) ^ m + 1) := by
    rw [pow_succ]
    ring
  have h := rftInvariant_remainder m hm θ
  rw [← hcount] at h
  linarith

theorem rftInvariant_exact_decomposition
    (m : ℕ) (hm : 1 ≤ m) (θ : ℝ) :
    rftInvariant m θ =
      -(16 / 9) * Real.sin (θ / 2) ^ 2
        - (32 / (9 * ((3 : ℝ) ^ m + 1))) * Real.sin (θ / 2) ^ 2 := by
  have h := rftInvariant_remainder m hm θ
  linarith

set_option maxHeartbeats 1000000

/-- The finite-level invariant converges to its exact algebraic limit.
We index levels by m + 1 so every term uses a positive level without
natural-number subtraction. This is a mathematical limit of the defined
formula, not a physical or observational claim. -/
theorem rftInvariant_tendsto (θ : ℝ) :
    Tendsto (fun m : ℕ => rftInvariant (m + 1) θ) atTop
      (nhds (-(16 / 9) * Real.sin (θ / 2) ^ 2)) := by
  have hpow : Tendsto (fun m : ℕ => (3 : ℝ) ^ m) atTop atTop :=
    tendsto_pow_atTop_atTop_of_one_lt (by norm_num : (1 : ℝ) < 3)
  have hpowShift : Tendsto (fun m : ℕ => (3 : ℝ) ^ (m + 1)) atTop atTop := by
    simpa only [pow_succ, mul_comm] using
      hpow.const_mul_atTop (by norm_num : (0 : ℝ) < 3)
  have hdenAdd : Tendsto (fun m : ℕ => (3 : ℝ) ^ (m + 1) + 1) atTop atTop :=
    tendsto_atTop_add_const_right _ 1 hpowShift
  have hden : Tendsto (fun m : ℕ => 9 * ((3 : ℝ) ^ (m + 1) + 1)) atTop atTop :=
    hdenAdd.const_mul_atTop (by norm_num : (0 : ℝ) < 9)
  have hcoef : Tendsto
      (fun m : ℕ => -(32 : ℝ) / (9 * ((3 : ℝ) ^ (m + 1) + 1)))
      atTop (nhds 0) := by
    simpa [div_eq_mul_inv, mul_comm] using
      (tendsto_const_nhds (x := (-32 : ℝ))).mul
        (tendsto_inv_atTop_zero.comp hden)
  let s : ℝ := Real.sin (θ / 2) ^ 2
  have hrem : Tendsto
      (fun m : ℕ => (-(32 : ℝ) / (9 * ((3 : ℝ) ^ (m + 1) + 1))) * s)
      atTop (nhds 0) := by
    simpa using hcoef.mul (tendsto_const_nhds (x := s))
  have hdecomp : (fun m : ℕ => rftInvariant (m + 1) θ) =
      fun m => (-(16 / 9) * s) +
        (-(32 : ℝ) / (9 * ((3 : ℝ) ^ (m + 1) + 1))) * s := by
    funext m
    rw [rftInvariant_exact_decomposition (m + 1) (by omega) θ]
    dsimp [s]
    ring
  rw [hdecomp]
  simpa [s] using (tendsto_const_nhds (x := -(16 / 9) * s)).add hrem

set_option maxHeartbeats 200000


/-- The existing normalized H4 invariant is the specialization of the
    general affine state-count theorem to the SU(2) H4 trace defect. -/
theorem rftInvariant_affineStateCount (θ : ℝ) :
    ∀ n : ℕ,
      rftInvariant (1 + n) θ =
        affineNormalizedLimit 1 (h4TraceDefect 1 θ)
            (32 * Real.sin (θ / 2) ^ 2) +
          affineNormalizedCorrection 1 (h4TraceDefect 1 θ)
            (32 * Real.sin (θ / 2) ^ 2) /
            ((3 : ℝ) ^ (1 + n + 1) + 3) := by
  intro n
  have hnorm :
      rftInvariant (1 + n) θ =
        h4TraceDefect (1 + n) θ /
          ((3 : ℝ) ^ (1 + n + 1) + 3) := by
    unfold rftInvariant h4TraceDefect
    have hidx : 1 + n - 1 = n := by omega
    rw [hidx]
    have hden : (3 : ℝ) ^ (1 + n + 1) + 3 ≠ 0 := by
      positivity
    field_simp [hden]
  rw [hnorm]
  exact h4_normalizedTraceDefect_affine θ n


/-- The general affine state-count theorem reproduces the exact H4
    invariant and its finite-level remainder. -/
theorem rftInvariant_affineStateCount_explicit (θ : ℝ) :
    ∀ n : ℕ,
      rftInvariant (1 + n) θ =
        -(16 / 9) * Real.sin (θ / 2) ^ 2
          - (32 / (9 * ((3 : ℝ) ^ (1 + n) + 1))) *
              Real.sin (θ / 2) ^ 2 := by
  intro n
  rw [rftInvariant_affineStateCount θ n,
      h4_affineNormalizedLimit_eq θ,
      h4_affineNormalizedCorrection_eq θ]
  have hden :
      (3 : ℝ) ^ (1 + n + 1) + 3 =
        3 * ((3 : ℝ) ^ (1 + n) + 1) := by
    rw [pow_succ]
    ring
  rw [hden]
  have hnonzero : (3 : ℝ) ^ (1 + n) + 1 ≠ 0 := by
    positivity
  field_simp [hnonzero]
  ring


/-- The normalized H4 invariant is nonpositive at every positive level. -/
theorem rftInvariant_nonpos
    (m : ℕ) (hm : 1 ≤ m) (θ : ℝ) :
    rftInvariant m θ ≤ 0 := by
  rw [rftInvariant_exact_decomposition m hm θ]
  have hs : 0 ≤ Real.sin (θ / 2) ^ 2 := sq_nonneg _
  have h1 : 0 ≤ (16 : ℝ) / 9 := by norm_num
  have h2 : 0 ≤ (32 : ℝ) / (9 * ((3 : ℝ) ^ m + 1)) := by
    positivity
  nlinarith [mul_nonneg h1 hs, mul_nonneg h2 hs]

/-- The sharp uniform lower bound for the normalized H4 invariant. -/
theorem rftInvariant_lowerBound
    (m : ℕ) (hm : 1 ≤ m) (θ : ℝ) :
    -(8 : ℝ) / 3 ≤ rftInvariant m θ := by
  rw [rftInvariant_exact_decomposition m hm θ]
  have hs0 : 0 ≤ Real.sin (θ / 2) ^ 2 := sq_nonneg _
  have hs1 : Real.sin (θ / 2) ^ 2 ≤ 1 := by
    nlinarith [Real.sin_le_one (θ / 2),
      Real.neg_one_le_sin (θ / 2)]
  have hpow : (3 : ℝ) ≤ (3 : ℝ) ^ m := by
    calc
      (3 : ℝ) = (3 : ℝ) ^ 1 := by norm_num
      _ ≤ (3 : ℝ) ^ m := by
        gcongr
        norm_num
  have hdenLower : (4 : ℝ) ≤ (3 : ℝ) ^ m + 1 := by
    linarith
  have hdenPos : 0 < 9 * ((3 : ℝ) ^ m + 1) := by
    positivity
  have hfrac :
      (32 : ℝ) / (9 * ((3 : ℝ) ^ m + 1)) ≤ 8 / 9 := by
    apply (div_le_iff₀ hdenPos).2
    nlinarith
  have hcPos :
      0 < (16 : ℝ) / 9 +
        32 / (9 * ((3 : ℝ) ^ m + 1)) := by
    positivity
  have hcBound :
      (16 : ℝ) / 9 +
        32 / (9 * ((3 : ℝ) ^ m + 1)) ≤ 8 / 3 := by
    linarith
  have hprod :
      ((16 : ℝ) / 9 +
        32 / (9 * ((3 : ℝ) ^ m + 1))) *
          Real.sin (θ / 2) ^ 2 ≤ 8 / 3 := by
    calc
      _ ≤ ((16 : ℝ) / 9 +
          32 / (9 * ((3 : ℝ) ^ m + 1))) := by
        simpa using
          mul_le_mul_of_nonneg_left hs1 (le_of_lt hcPos)
      _ ≤ (8 : ℝ) / 3 := hcBound
  nlinarith

/-- The H4 phenomenological multiplier used in the Pass-1 model. -/
noncomputable def rftH4CouplingFactor
    (m : ℕ) (θ ε : ℝ) : ℝ :=
  1 + ε * rftInvariant m θ

/-- The current H4 multiplier splits into its infinite-state limit
    and an exact finite-state correction. -/
theorem rftH4CouplingFactor_stateCount_decomposition
    (m : ℕ) (hm : 1 ≤ m) (θ ε : ℝ) :
    rftH4CouplingFactor m θ ε =
      (1 - ε * (16 / 9) * Real.sin (θ / 2) ^ 2)
        - (ε * 32 / (3 * ((3 : ℝ) ^ (m + 1) + 3))) *
            Real.sin (θ / 2) ^ 2 := by
  unfold rftH4CouplingFactor
  rw [rftInvariant_stateCount_explicit m hm θ]
  ring

/-- A nonnegative epsilon below 3/8 makes the H4 multiplier
    strictly positive at every refinement level and every angle. -/
theorem rftH4CouplingFactor_pos
    (m : ℕ) (hm : 1 ≤ m) (θ ε : ℝ)
    (hε0 : 0 ≤ ε) (hε : ε < 3 / 8) :
    0 < rftH4CouplingFactor m θ ε := by
  unfold rftH4CouplingFactor
  have hmul :
      ε * (-(8 : ℝ) / 3) ≤ ε * rftInvariant m θ :=
    mul_le_mul_of_nonneg_left
      (rftInvariant_lowerBound m hm θ) hε0
  nlinarith


/-- Negative epsilon increases the multiplier. Therefore the exact
    positivity domain does not require a lower bound on epsilon. -/
theorem rftH4CouplingFactor_pos_of_lt
    (m : ℕ) (hm : 1 ≤ m) (θ ε : ℝ)
    (hε : ε < 3 / 8) :
    0 < rftH4CouplingFactor m θ ε := by
  by_cases hε0 : 0 ≤ ε
  · exact rftH4CouplingFactor_pos m hm θ ε hε0 hε
  · have hεneg : ε ≤ 0 := le_of_not_ge hε0
    have hI : rftInvariant m θ ≤ 0 :=
      rftInvariant_nonpos m hm θ
    have hprod :
        0 ≤ ε * rftInvariant m θ :=
      mul_nonneg_of_nonpos_of_nonpos hεneg hI
    unfold rftH4CouplingFactor
    linarith

/-- The bound 3/8 is sharp: at level one and angle pi,
    the H4 multiplier is nonpositive for every epsilon >= 3/8. -/
theorem rftH4CouplingFactor_nonpos_at_boundary
    (ε : ℝ) (hε : 3 / 8 ≤ ε) :
    rftH4CouplingFactor 1 Real.pi ε ≤ 0 := by
  have hbase : rftInvariant 1 Real.pi = -(8 : ℝ) / 3 := by
    norm_num [rftInvariant]
  rw [rftH4CouplingFactor, hbase]
  nlinarith


/-- Exact uniform admissibility criterion: the H4 multiplier is positive
    at every level and every angle if and only if epsilon is below 3/8. -/
theorem rftH4CouplingFactor_positive_iff (ε : ℝ) :
    (∀ m, 1 ≤ m → ∀ θ,
      0 < rftH4CouplingFactor m θ ε) ↔ ε < 3 / 8 := by
  constructor
  · intro h
    by_contra hnot
    have hge : 3 / 8 ≤ ε := le_of_not_gt hnot
    have hbad :=
      rftH4CouplingFactor_nonpos_at_boundary ε hge
    have hgood := h 1 (by norm_num) Real.pi
    linarith
  · intro hε m hm θ
    exact rftH4CouplingFactor_pos_of_lt m hm θ ε hε
