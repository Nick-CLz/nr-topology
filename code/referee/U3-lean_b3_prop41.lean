import NRConjecture
open Finset NR

namespace U3

/-- `∏_{i<j} ((m-i)^2 - k^2) = j!^2 C(m-k, j) C(m+k, j)` for `k ≤ m` -/
theorem nodeProd_desc (m k : ℕ) (hk : k ≤ m) : ∀ j : ℕ,
    nodeProd m j k = ((m - k).descFactorial j : ℝ) * ((m + k).descFactorial j : ℝ) := by
  intro j
  induction j with
  | zero => simp [nodeProd_zero]
  | succ j ih =>
    rw [nodeProd_succ, ih, Nat.descFactorial_succ, Nat.descFactorial_succ]
    push_cast
    rcases Nat.lt_or_ge (m - k) j with h | h
    · rw [Nat.descFactorial_eq_zero_iff_lt.2 h]; simp
    · have h1 : ((m - k - j : ℕ) : ℝ) = (m:ℝ) - k - j := by
        rw [Nat.cast_sub h, Nat.cast_sub hk]
      have h2 : ((m + k - j : ℕ) : ℝ) = (m:ℝ) + k - j := by
        rw [Nat.cast_sub (by omega)]; push_cast; ring
      rw [h1, h2]; ring

theorem nodeProd_choose (m k j : ℕ) (hk : k ≤ m) :
    nodeProd m j k = (j.factorial : ℝ) ^ 2 * ((m - k).choose j : ℝ) * ((m + k).choose j : ℝ) := by
  rw [nodeProd_desc m k hk j, Nat.descFactorial_eq_factorial_mul_choose, Nat.descFactorial_eq_factorial_mul_choose]
  push_cast; ring

/-- The polynomials `Q_j` of the paper, formula (11), with `m = n - 1` -/
noncomputable def Q (n j : ℕ) (θ : ℝ) : ℂ :=
  ∑ k ∈ Finset.Icc (-((n - 1 - j : ℕ) : ℤ)) ((n - 1 - j : ℕ) : ℤ),
    ((((n : ℝ) - |(k : ℝ)|) * ((n - 1 - k.natAbs).choose j : ℝ) * ((n - 1 + k.natAbs).choose j : ℝ) : ℝ) : ℂ)
      * Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I)

/-- Proposition 4.1 of the paper: `Q_j(θ) ≥ 0` for `n ≥ 2`, `0 ≤ j ≤ m`, `θ` real -/
theorem prop41 (n j : ℕ) (hn : 2 ≤ n) (hj : j ≤ n - 1) (θ : ℝ) : ∃ q : ℝ, 0 ≤ q ∧ Q n j θ = (q : ℂ) := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have hjm : j ≤ m := by omega
  have hf : (0 : ℝ) < (j.factorial : ℝ) ^ 2 := by positivity
  refine ⟨cosPoly (kerCoeff m j) m θ / (j.factorial : ℝ) ^ 2,
    div_nonneg (cosPoly_kerCoeff_nonneg m j hjm θ) hf.le, ?_⟩
  set φ : ℝ → ℝ := fun x => ∏ i ∈ range j, (((m : ℝ) - i) ^ 2 - x) with hφ
  have e1 := cosine_sum_eq_exp m φ θ
  have e2 : cosPoly (kerCoeff m j) m θ = _ := cosine_sum_eq m φ θ
  have hm : ((m : ℝ) + 1) ≠ 0 := by positivity
  rw [e2, div_eq_mul_inv, mul_comm, ← mul_assoc, Complex.ofReal_mul, ← e1, Finset.mul_sum, Q]
  -- the additional terms vanish
  refine Finset.sum_subset_zero_on_sdiff ?_ ?_ ?_
  · intro k hk
    rw [Finset.mem_Icc] at hk; rw [Finset.mem_Ioo]
    push_cast at hk ⊢
    omega
  · intro k hk
    rw [Finset.mem_sdiff, Finset.mem_Ioo, Finset.mem_Icc] at hk
    have hk1 : k.natAbs ≤ m := by push_cast at hk; omega
    have hk2 : m - k.natAbs < j := by push_cast at hk; omega
    have hsq : (k : ℝ) ^ 2 = ((k.natAbs : ℕ) : ℝ) ^ 2 := by
      rw [Nat.cast_natAbs, Int.cast_abs, sq_abs]
    have h0 : φ ((k : ℝ) ^ 2) = 0 := by
      have h := nodeProd_choose m k.natAbs j hk1
      rw [Nat.choose_eq_zero_of_lt hk2] at h
      rw [hsq]; simpa [nodeProd, hφ] using h
    rw [h0]; simp
  · intro k hk
    rw [Finset.mem_Icc] at hk
    have hk1 : k.natAbs ≤ m := by push_cast at hk; omega
    have hsq : (k : ℝ) ^ 2 = ((k.natAbs : ℕ) : ℝ) ^ 2 := by
      rw [Nat.cast_natAbs, Int.cast_abs, sq_abs]
    have h0 : φ ((k : ℝ) ^ 2) = (j.factorial : ℝ) ^ 2 * ((m - k.natAbs).choose j : ℝ) * ((m + k.natAbs).choose j : ℝ) := by
      rw [hsq, ← nodeProd_choose m k.natAbs j hk1]; rfl
    rw [h0, ← mul_assoc, ← Complex.ofReal_mul]
    congr 2
    simp only [Nat.add_sub_cancel]
    push_cast
    field_simp

end U3

#print axioms U3.prop41
