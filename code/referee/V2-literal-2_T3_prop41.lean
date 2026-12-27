import NRConjecture.Literal

/-! V2, test 3: Proposition 4.1 -/

open Finset

/-- the paper's `Q_j(θ) = ∑_{|k| ≤ m-j} (n-|k|) C(m-|k|, j) C(m+|k|, j) e^{ikθ}`, summed over all integers `k` with `-n < k < n`
and `|k| ≤ m - j` as an inequality between INTEGERS (no truncated subtraction outside the binomial coefficients) -/
noncomputable def Q (n m j : ℕ) (θ : ℝ) : ℂ :=
  ∑ k ∈ (Ioo (-(n : ℤ)) n).filter (fun k => |k| ≤ (m : ℤ) - j),
    (((n : ℤ) - |k| : ℤ) : ℂ) * (Nat.choose ((m : ℤ) - |k|).toNat j : ℂ) * (Nat.choose ((m : ℤ) + |k|).toNat j : ℂ) *
      Complex.exp (Complex.I * k * θ)

/-- Proposition 4.1: `Q_j(θ) ≥ 0`, that is, `Q_j(θ)` is real and nonnegative -/
theorem paper_4_1 {n m j : ℕ} (hn : 2 ≤ n) (hm : m = n - 1) (hj : j ≤ m) (θ : ℝ) : 0 ≤ (Q n m j θ).re ∧ (Q n m j θ).im = 0 := by
  obtain ⟨q, hq, h⟩ := NR.Literal.proposition_4_1 hn hm hj θ
  have e : Q n m j θ = (q : ℂ) := by
    rw [← h]
    unfold Q
    have hs : (Ioo (-(n : ℤ)) n).filter (fun k => |k| ≤ (m : ℤ) - j) = Icc (-((m - j : ℕ) : ℤ)) ((m - j : ℕ) : ℤ) := by
      ext k
      simp only [mem_filter, mem_Ioo, mem_Icc, abs_le]
      omega
    rw [hs]
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [mem_Icc] at hk
    have h1 : ((m : ℤ) - |k|).toNat = m - k.natAbs := by rw [Int.abs_eq_natAbs]; omega
    have h2 : ((m : ℤ) + |k|).toNat = m + k.natAbs := by rw [Int.abs_eq_natAbs]; omega
    rw [h1, h2]
    have h3 : Complex.exp (Complex.I * k * θ) = Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I) := by
      congr 1; push_cast; ring
    have h4 : ((|(k : ℝ)| : ℝ) : ℂ) = ((|k| : ℤ) : ℂ) := by rw [← Int.cast_abs, Complex.ofReal_intCast]
    rw [h3]
    push_cast [h4]
    rfl
  rw [e]
  exact ⟨by simpa using hq, by simp⟩

/-- the smallest cases of the sum in `proposition_4_1`: `n = 3`, `m = 2`, `j = 1`: `Q_1(θ) = 12 + 12 cos θ` -/
example (θ : ℝ) : ∑ k ∈ Icc (-((2 - 1 : ℕ) : ℤ)) ((2 - 1 : ℕ) : ℤ),
      (((((3 : ℕ) : ℝ) - |(k : ℝ)|) * ((2 - k.natAbs).choose 1 : ℝ) * ((2 + k.natAbs).choose 1 : ℝ) : ℝ) : ℂ) *
        Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I) = ((12 + 12 * Real.cos θ : ℝ) : ℂ) := by
  have : Icc (-((2 - 1 : ℕ) : ℤ)) ((2 - 1 : ℕ) : ℤ) = {-1, 0, 1} := by decide
  rw [this]
  simp [Complex.ofReal_cos, Complex.cos]
  norm_num
  ring

/-- `Q_m = n` -/
example (n m : ℕ) (θ : ℝ) : ∑ k ∈ Icc (-((m - m : ℕ) : ℤ)) ((m - m : ℕ) : ℤ),
      ((((n : ℝ) - |(k : ℝ)|) * ((m - k.natAbs).choose m : ℝ) * ((m + k.natAbs).choose m : ℝ) : ℝ) : ℂ) *
        Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I) = (n : ℂ) := by
  simp

#print axioms paper_4_1
