module

public import NRConjecture.KernelBound

@[expose] public section

/-!
# `KernelPos n v` for `2 ≤ n ≤ 8`

Order 3, linear majorants `(1 - T k)/2`, tangent point `ξ = 1/5`.  Everything is linear in the numbers
`T k = cos kθ` and follows from the Fejér inequalities.
-/

open Finset ComplexConjugate

namespace NR.Finite

/-- speeds for `n ≤ 8` -/
noncomputable def vs (n : ℕ) (k : ℕ) : ℝ := (n : ℝ) - 1 - k + 1 / 100

theorem vs_nonneg {n k : ℕ} (hk : k ∈ Ico 1 n) : 0 ≤ vs n k := by
  have : (k : ℝ) + 1 ≤ n := by exact_mod_cast (mem_Ico.1 hk).2
  unfold vs; linarith

theorem vs_le {n k : ℕ} (hk : k ∈ Ico 1 n) : vs n k ≤ (n : ℝ) - 1 := by
  have : (1 : ℝ) ≤ k := by exact_mod_cast (mem_Ico.1 hk).1
  unfold vs; linarith

/-- The three linear inequalities. -/
theorem kernelPos_lin {n : ℕ} (hn : 2 ≤ n)
    (h : ∀ T : ℕ → ℝ, (∀ N : ℕ, 0 ≤ (N : ℝ) + 2 * ∑ k ∈ Ico 1 N, ((N : ℝ) - k) * T k) →
      0 ≤ ((n : ℝ) - 1) ^ 6 - S n (fun k => vs n k ^ 6 * (1 - T k)) ∧
      0 ≤ (((n : ℝ) - 1) ^ 4 - S n (fun k => vs n k ^ 4 * (1 - T k))) / 24
        + 2 / 5 * ((((n : ℝ) - 1) ^ 6 - S n (fun k => vs n k ^ 6 * (1 - T k))) / 720) ∧
      0 < (((n : ℝ) - 1) ^ 2 + 2 * S n fun k => vs n k ^ 2 * T k) / 2
        - 1 / 25 * ((((n : ℝ) - 1) ^ 6 - S n (fun k => vs n k ^ 6 * (1 - T k))) / 720)) :
    KernelPos n (vs n) := by
  refine kernelPos_of hn (fun k hk => vs_nonneg hk) (fun k hk => vs_le hk) fun T _ _ hT hF => ?_
  obtain ⟨h3, h2, h1⟩ := h T hF
  have e : ∀ i : ℕ, P n (vs n) (fun k => (1 - T k) / 2) i =
      ((n : ℝ) - 1) ^ (2 * i) - S n (fun k => vs n k ^ (2 * i) * (1 - T k)) := by
    intro i
    unfold P S
    rw [mul_sum]
    congr 1
    refine sum_congr rfl fun k _ => ?_
    ring
  refine ⟨3, fun k => (1 - T k) / 2, by norm_num, fun k _ => ?_, by rw [e]; exact h3, fun x hx => ?_⟩
  · have := abs_le.1 (hT k)
    constructor <;> linarith [this.1, this.2]
  · have h4 := cubic_pos (ξ := 1 / 5) (A1 := (((n : ℝ) - 1) ^ 2 + 2 * S n fun k => vs n k ^ 2 * T k) / 2)
      (A2 := (((n : ℝ) - 1) ^ 4 - S n (fun k => vs n k ^ 4 * (1 - T k))) / 24)
      (A3 := (((n : ℝ) - 1) ^ 6 - S n (fun k => vs n k ^ 6 * (1 - T k))) / 720)
      (by positivity) (by linarith) (by linarith) x hx
    refine lt_of_lt_of_eq h4 ?_
    simp only [sum_Ico_succ_top, Nat.reduceLeDiff, le_refl, Ico_self, sum_empty, e, Nat.factorial]
    norm_num
    ring

/-- The finite check for `n ≤ 8` is linear arithmetic. -/
macro "finite_check" : tactic => `(tactic| (
  simp only [S, vs, sum_Ico_succ_top, Nat.reduceLeDiff, le_refl, Ico_self, sum_empty] at *
  norm_num at *
  refine ⟨?_, ?_, ?_⟩ <;> linarith))

theorem kernelPos_two : KernelPos 2 (vs 2) := by
  refine kernelPos_lin (by norm_num) fun T hF => ?_
  have f1 := hF 1; have f2 := hF 2
  clear hF
  finite_check

theorem kernelPos_three : KernelPos 3 (vs 3) := by
  refine kernelPos_lin (by norm_num) fun T hF => ?_
  have f1 := hF 1; have f2 := hF 2; have f3 := hF 3
  clear hF
  finite_check

theorem kernelPos_four : KernelPos 4 (vs 4) := by
  refine kernelPos_lin (by norm_num) fun T hF => ?_
  have f1 := hF 1; have f2 := hF 2; have f3 := hF 3; have f4 := hF 4
  clear hF
  finite_check

theorem kernelPos_five : KernelPos 5 (vs 5) := by
  refine kernelPos_lin (by norm_num) fun T hF => ?_
  have f1 := hF 1; have f2 := hF 2; have f3 := hF 3; have f4 := hF 4; have f5 := hF 5
  clear hF
  finite_check

theorem kernelPos_six : KernelPos 6 (vs 6) := by
  refine kernelPos_lin (by norm_num) fun T hF => ?_
  have f1 := hF 1; have f2 := hF 2; have f3 := hF 3; have f4 := hF 4; have f5 := hF 5; have f6 := hF 6
  clear hF
  finite_check

theorem kernelPos_seven : KernelPos 7 (vs 7) := by
  refine kernelPos_lin (by norm_num) fun T hF => ?_
  have f1 := hF 1; have f2 := hF 2; have f3 := hF 3; have f4 := hF 4; have f5 := hF 5; have f6 := hF 6
  have f7 := hF 7
  clear hF
  finite_check

theorem kernelPos_eight : KernelPos 8 (vs 8) := by
  refine kernelPos_lin (by norm_num) fun T hF => ?_
  have f1 := hF 1; have f2 := hF 2; have f3 := hF 3; have f4 := hF 4; have f5 := hF 5; have f6 := hF 6
  have f7 := hF 7; have f8 := hF 8
  clear hF
  finite_check

end NR.Finite
