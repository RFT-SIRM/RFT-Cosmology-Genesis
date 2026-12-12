import Mathlib

namespace CosmologyGenesis

/-- A sequence with an affine refinement recurrence has an exact affine form. -/
theorem affineRecurrence_closedForm
    {K : Type*} [Field K] [CharZero K]
    (D : ℕ → K) (m₀ : ℕ) (C : K)
    (hD : ∀ m, m₀ ≤ m → D (m + 1) = 3 * D m + C) :
    ∀ n : ℕ,
      D (m₀ + n) = (3 : K) ^ n * (D m₀ + C / 2) - C / 2 := by
  intro n
  induction n with
  | zero => simp
  | succ n ih =>
      have hm : m₀ ≤ m₀ + n := by omega
      have hindex : m₀ + (n + 1) = (m₀ + n) + 1 := by omega
      rw [hindex, hD (m₀ + n) hm, ih]
      ring_nf

/-- The asymptotic coefficient of the normalized affine sequence. -/
def affineNormalizedLimit
    {K : Type*} [Field K] (m₀ : ℕ) (D₀ C : K) : K :=
  (D₀ + C / 2) / (3 : K) ^ (m₀ + 1)

/-- The exact inverse-state-count correction coefficient. -/
def affineNormalizedCorrection
    {K : Type*} [Field K] (m₀ : ℕ) (D₀ C : K) : K :=
  -(D₀ + ((3 : K) ^ m₀ + 1) * C / 2) / (3 : K) ^ m₀

/-- Division by the gasket state count N_m = 3^(m+1)+3
    gives an exact limit plus an inverse-state-count correction. -/
theorem affineRecurrence_normalizedStateCount
    {K : Type*} [Field K] [CharZero K]
    (D : ℕ → K) (m₀ : ℕ) (C : K)
    (hD : ∀ m, m₀ ≤ m → D (m + 1) = 3 * D m + C) :
    ∀ n : ℕ,
      D (m₀ + n) / ((3 : K) ^ (m₀ + n + 1) + 3) =
        affineNormalizedLimit m₀ (D m₀) C +
          affineNormalizedCorrection m₀ (D m₀) C /
            ((3 : K) ^ (m₀ + n + 1) + 3) := by
  intro n
  have hclosed := affineRecurrence_closedForm D m₀ C hD n
  have hpow : (3 : K) ^ (m₀ + n + 1) =
      (3 : K) ^ n * (3 : K) ^ (m₀ + 1) := by
    rw [show m₀ + n + 1 = (m₀ + 1) + n by omega, pow_add]
    ring
  have hdenNat : (0 : ℕ) < 3 ^ (m₀ + n + 1) + 3 := by
    positivity
  have hden : (3 : K) ^ (m₀ + n + 1) + 3 ≠ 0 := by
    exact_mod_cast (ne_of_gt hdenNat)
  have hden' : (3 : K) ^ n * (3 : K) ^ (m₀ + 1) + 3 ≠ 0 := by
    rw [← hpow]
    exact hden
  have hbase : (3 : K) ^ (m₀ + 1) ≠ 0 := by
    exact pow_ne_zero _ (by norm_num)
  have hscale : (3 : K) ^ m₀ ≠ 0 := by
    exact pow_ne_zero _ (by norm_num)
  rw [hclosed, hpow, affineNormalizedLimit, affineNormalizedCorrection]
  field_simp [hden', hbase, hscale]
  ring


/-- Raw SU(2) fourth-moment trace defect before normalization. -/
noncomputable def h4TraceDefect (m : ℕ) (θ : ℝ) : ℝ :=
  -16 * ((3 : ℝ) ^ (m - 1) + 1) * Real.sin (θ / 2) ^ 2

/-- The raw H4 trace defect satisfies an affine refinement recurrence. -/
theorem h4TraceDefect_succ
    (m : ℕ) (hm : 1 ≤ m) (θ : ℝ) :
    h4TraceDefect (m + 1) θ =
      3 * h4TraceDefect m θ + 32 * Real.sin (θ / 2) ^ 2 := by
  have hm0 : m - 1 + 1 = m := by omega
  have hpow : (3 : ℝ) ^ (m - 1) * 3 = (3 : ℝ) ^ m := by
    rw [← pow_succ, hm0]
  unfold h4TraceDefect
  rw [show m + 1 - 1 = m by omega]
  rw [← hpow]
  ring

/-- Normalizing the raw H4 trace defect by the SU(2) state count
    is an instance of the general affine-refinement theorem. -/
theorem h4_normalizedTraceDefect_affine
    (θ : ℝ) :
    ∀ n : ℕ,
      h4TraceDefect (1 + n) θ /
          ((3 : ℝ) ^ (1 + n + 1) + 3) =
        affineNormalizedLimit 1 (h4TraceDefect 1 θ)
            (32 * Real.sin (θ / 2) ^ 2) +
          affineNormalizedCorrection 1 (h4TraceDefect 1 θ)
            (32 * Real.sin (θ / 2) ^ 2) /
            ((3 : ℝ) ^ (1 + n + 1) + 3) := by
  intro n
  exact affineRecurrence_normalizedStateCount
    (fun m : ℕ => h4TraceDefect m θ)
    1
    (32 * Real.sin (θ / 2) ^ 2)
    (by
      intro m hm
      exact h4TraceDefect_succ m (by omega) θ)
    n


/-- The H4 affine limit coefficient is exactly the known normalized limit. -/
theorem h4_affineNormalizedLimit_eq (θ : ℝ) :
    affineNormalizedLimit 1 (h4TraceDefect 1 θ)
        (32 * Real.sin (θ / 2) ^ 2) =
      -(16 / 9) * Real.sin (θ / 2) ^ 2 := by
  simp [affineNormalizedLimit, h4TraceDefect]
  <;> ring

/-- The H4 affine correction coefficient is exact. -/
theorem h4_affineNormalizedCorrection_eq (θ : ℝ) :
    affineNormalizedCorrection 1 (h4TraceDefect 1 θ)
        (32 * Real.sin (θ / 2) ^ 2) =
      -(32 / 3) * Real.sin (θ / 2) ^ 2 := by
  simp [affineNormalizedCorrection, h4TraceDefect]
  <;> ring

end CosmologyGenesis
