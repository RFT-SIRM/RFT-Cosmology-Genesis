import CosmologyGenesis.SpectralScaling
import EvgenyTheorem.FinalTilde
import EvgenyTheorem.FinalClosed10
import EvgenyTheorem.FinalClosed12

namespace CosmologyGenesis

open EvgenyTheorem
open Filter

/-!
# Higher normalized SU(2) spectral moments

This file imports the upstream operator-level Lean recurrences at a fixed
commit. It does not duplicate the graph, operator, or gluing construction.
All trace defects below use the upstream standard numbering orientation
oNum and compare faceAxis with the fixed-Z control.

The starting levels are deliberately different:
* H6: level 3 (the source recurrence begins at m >= 3);
* H8: level 3 (the source recurrence begins at m >= 3);
* H10: level 5 (the source affine form begins at level 5);
* H12: level 3 (the finite 3 -> 4 bridge is proved upstream).

The exact H6/H8 transitions 2 -> 3 are not assumed or claimed here.
-/

noncomputable def h6TraceDefect (m : ℕ) (θ : ℝ) : ℝ :=
  (defectO6 m θ faceAxis (fun _ => 2) (oNum m)).re

noncomputable def h6Correction (θ : ℝ) : ℝ :=
  (defectO6_num_residual_constant θ).re

theorem h6_raw_recurrence (m : ℕ) (hm : 3 ≤ m) (θ : ℝ) :
    h6TraceDefect (m + 1) θ =
      3 * h6TraceDefect m θ + h6Correction θ := by
  have h := defectO6_num_growth_recurrence m hm θ
  simpa [h6TraceDefect, h6Correction, Complex.add_re, Complex.mul_re]
    using congrArg Complex.re h

noncomputable def normalizedH6 (n : ℕ) (θ : ℝ) : ℝ :=
  h6TraceDefect (3 + n) θ / ((3 : ℝ) ^ (3 + n + 1) + 3)

noncomputable def normalizedH6Limit (θ : ℝ) : ℝ :=
  affineNormalizedLimit 3 (h6TraceDefect 3 θ) (h6Correction θ)

noncomputable def normalizedH6Correction (θ : ℝ) : ℝ :=
  affineNormalizedCorrection 3 (h6TraceDefect 3 θ) (h6Correction θ)

theorem normalizedH6_exact (n : ℕ) (θ : ℝ) :
    normalizedH6 n θ =
      normalizedH6Limit θ +
        normalizedH6Correction θ / ((3 : ℝ) ^ (3 + n + 1) + 3) := by
  have hrec : ∀ m, 3 ≤ m →
      h6TraceDefect (m + 1) θ = 3 * h6TraceDefect m θ + h6Correction θ := by
    intro m hm
    exact h6_raw_recurrence m hm θ
  simpa [normalizedH6, normalizedH6Limit, normalizedH6Correction] using
    affineRecurrence_normalizedStateCount
      (fun m => h6TraceDefect m θ) 3 (h6Correction θ) hrec n

theorem normalizedH6_tendsto (θ : ℝ) :
    Tendsto (fun n : ℕ => normalizedH6 n θ) atTop
      (nhds (normalizedH6Limit θ)) := by
  have hrec : ∀ m, 3 ≤ m →
      h6TraceDefect (m + 1) θ = 3 * h6TraceDefect m θ + h6Correction θ := by
    intro m hm
    exact h6_raw_recurrence m hm θ
  simpa [normalizedH6, normalizedH6Limit] using
    affineRecurrence_normalizedStateCount_tendsto
      (fun m => h6TraceDefect m θ) 3 (h6Correction θ) hrec

/-! H8 inherits its level-three affine recurrence from the upstream glue
transport. The exact correction remains the upstream finite trace expression. -/

noncomputable def h8TraceDefect (m : ℕ) (θ : ℝ) : ℝ :=
  (defectO8 m θ faceAxis (fun _ => 2) (oNum m)).re

noncomputable def h8Correction (θ : ℝ) : ℝ :=
  (defectO8_num_residual_constant θ).re

theorem h8_raw_recurrence (m : ℕ) (hm : 3 ≤ m) (θ : ℝ) :
    h8TraceDefect (m + 1) θ =
      3 * h8TraceDefect m θ + h8Correction θ := by
  have h := defectO8_succ_num_level4_constant_boundary m hm θ
  simpa [h8TraceDefect, h8Correction, Complex.add_re, Complex.mul_re]
    using congrArg Complex.re h

noncomputable def normalizedH8 (n : ℕ) (θ : ℝ) : ℝ :=
  h8TraceDefect (3 + n) θ / ((3 : ℝ) ^ (3 + n + 1) + 3)

noncomputable def normalizedH8Limit (θ : ℝ) : ℝ :=
  affineNormalizedLimit 3 (h8TraceDefect 3 θ) (h8Correction θ)

noncomputable def normalizedH8Correction (θ : ℝ) : ℝ :=
  affineNormalizedCorrection 3 (h8TraceDefect 3 θ) (h8Correction θ)

theorem normalizedH8_exact (n : ℕ) (θ : ℝ) :
    normalizedH8 n θ =
      normalizedH8Limit θ +
        normalizedH8Correction θ / ((3 : ℝ) ^ (3 + n + 1) + 3) := by
  have hrec : ∀ m, 3 ≤ m →
      h8TraceDefect (m + 1) θ = 3 * h8TraceDefect m θ + h8Correction θ := by
    intro m hm
    exact h8_raw_recurrence m hm θ
  simpa [normalizedH8, normalizedH8Limit, normalizedH8Correction] using
    affineRecurrence_normalizedStateCount
      (fun m => h8TraceDefect m θ) 3 (h8Correction θ) hrec n

theorem normalizedH8_tendsto (θ : ℝ) :
    Tendsto (fun n : ℕ => normalizedH8 n θ) atTop
      (nhds (normalizedH8Limit θ)) := by
  have hrec : ∀ m, 3 ≤ m →
      h8TraceDefect (m + 1) θ = 3 * h8TraceDefect m θ + h8Correction θ := by
    intro m hm
    exact h8_raw_recurrence m hm θ
  simpa [normalizedH8, normalizedH8Limit] using
    affineRecurrence_normalizedStateCount_tendsto
      (fun m => h8TraceDefect m θ) 3 (h8Correction θ) hrec

/-! H10 starts at level five. The upstream radius-four transport gives the
unconditional affine form from that level onward. -/

noncomputable def h10TraceDefect (m : ℕ) (θ : ℝ) : ℝ :=
  (defectO10 m θ faceAxis (fun _ => 2) (oNum m)).re

noncomputable def h10Correction (θ : ℝ) : ℝ :=
  (defectO10_num_residual_constant θ).re

theorem h10_raw_recurrence (m : ℕ) (hm : 5 ≤ m) (θ : ℝ) :
    h10TraceDefect (m + 1) θ =
      3 * h10TraceDefect m θ + h10Correction θ := by
  have h := defectO10_succ_num_level5_constant_boundary_unconditional θ m (by omega)
  simpa [h10TraceDefect, h10Correction, Complex.add_re, Complex.mul_re]
    using congrArg Complex.re h

noncomputable def normalizedH10 (n : ℕ) (θ : ℝ) : ℝ :=
  h10TraceDefect (5 + n) θ / ((3 : ℝ) ^ (5 + n + 1) + 3)

noncomputable def normalizedH10Limit (θ : ℝ) : ℝ :=
  affineNormalizedLimit 5 (h10TraceDefect 5 θ) (h10Correction θ)

noncomputable def normalizedH10Correction (θ : ℝ) : ℝ :=
  affineNormalizedCorrection 5 (h10TraceDefect 5 θ) (h10Correction θ)

theorem normalizedH10_exact (n : ℕ) (θ : ℝ) :
    normalizedH10 n θ =
      normalizedH10Limit θ +
        normalizedH10Correction θ / ((3 : ℝ) ^ (5 + n + 1) + 3) := by
  have hrec : ∀ m, 5 ≤ m →
      h10TraceDefect (m + 1) θ = 3 * h10TraceDefect m θ + h10Correction θ := by
    intro m hm
    exact h10_raw_recurrence m hm θ
  simpa [normalizedH10, normalizedH10Limit, normalizedH10Correction] using
    affineRecurrence_normalizedStateCount
      (fun m => h10TraceDefect m θ) 5 (h10Correction θ) hrec n

theorem normalizedH10_tendsto (θ : ℝ) :
    Tendsto (fun n : ℕ => normalizedH10 n θ) atTop
      (nhds (normalizedH10Limit θ)) := by
  have hrec : ∀ m, 5 ≤ m →
      h10TraceDefect (m + 1) θ = 3 * h10TraceDefect m θ + h10Correction θ := by
    intro m hm
    exact h10_raw_recurrence m hm θ
  simpa [normalizedH10, normalizedH10Limit] using
    affineRecurrence_normalizedStateCount_tendsto
      (fun m => h10TraceDefect m θ) 5 (h10Correction θ) hrec

/-! H12 includes its finite level-three-to-four bridge in upstream Lean. -/

noncomputable def h12TraceDefect (m : ℕ) (θ : ℝ) : ℝ :=
  (defectO12 m θ faceAxis (fun _ => 2) (oNum m)).re

noncomputable def h12Correction (θ : ℝ) : ℝ :=
  (defectO12_num_residual_constant θ).re

theorem h12_raw_recurrence (m : ℕ) (hm : 3 ≤ m) (θ : ℝ) :
    h12TraceDefect (m + 1) θ =
      3 * h12TraceDefect m θ + h12Correction θ := by
  have h := defectO12_succ_num_level3_constant_boundary θ m hm
  simpa [h12TraceDefect, h12Correction, Complex.add_re, Complex.mul_re]
    using congrArg Complex.re h

noncomputable def normalizedH12 (n : ℕ) (θ : ℝ) : ℝ :=
  h12TraceDefect (3 + n) θ / ((3 : ℝ) ^ (3 + n + 1) + 3)

noncomputable def normalizedH12Limit (θ : ℝ) : ℝ :=
  affineNormalizedLimit 3 (h12TraceDefect 3 θ) (h12Correction θ)

noncomputable def normalizedH12Correction (θ : ℝ) : ℝ :=
  affineNormalizedCorrection 3 (h12TraceDefect 3 θ) (h12Correction θ)

theorem normalizedH12_exact (n : ℕ) (θ : ℝ) :
    normalizedH12 n θ =
      normalizedH12Limit θ +
        normalizedH12Correction θ / ((3 : ℝ) ^ (3 + n + 1) + 3) := by
  have hrec : ∀ m, 3 ≤ m →
      h12TraceDefect (m + 1) θ = 3 * h12TraceDefect m θ + h12Correction θ := by
    intro m hm
    exact h12_raw_recurrence m hm θ
  simpa [normalizedH12, normalizedH12Limit, normalizedH12Correction] using
    affineRecurrence_normalizedStateCount
      (fun m => h12TraceDefect m θ) 3 (h12Correction θ) hrec n

theorem normalizedH12_tendsto (θ : ℝ) :
    Tendsto (fun n : ℕ => normalizedH12 n θ) atTop
      (nhds (normalizedH12Limit θ)) := by
  have hrec : ∀ m, 3 ≤ m →
      h12TraceDefect (m + 1) θ = 3 * h12TraceDefect m θ + h12Correction θ := by
    intro m hm
    exact h12_raw_recurrence m hm θ
  simpa [normalizedH12, normalizedH12Limit] using
    affineRecurrence_normalizedStateCount_tendsto
      (fun m => h12TraceDefect m θ) 3 (h12Correction θ) hrec

end CosmologyGenesis
