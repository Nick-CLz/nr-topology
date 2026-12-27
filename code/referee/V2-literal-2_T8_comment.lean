import NRConjecture.Literal

/-! V2, test 8: the comments above `proposition_8_5_i` and `theorem_7_4` leave out hypotheses.  Without "nonnegative coefficients"
Proposition 8.5(i) is false for `n = 3` (`g_1 = 1 - y`, `g_2 = 1`, `x = (1, ζ, ζ²)` with `ζ = e^{πi/3}`), and for `x = 0` the
coefficients in Theorem 7.4 vanish although `x` is not a regular polygon. -/

open Finset

abbrev Reg {n : ℕ} (x : Fin n → ℂ) : Prop := ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
  x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)

theorem nonneg_coefficients_needed : ∃ (g : ℕ → Polynomial ℝ) (x : Fin 3 → ℂ),
    (∀ k, 1 ≤ k → k ≤ 3 - 1 → g k ≠ 0) ∧ (∀ k, 1 ≤ k → k ≤ 3 - 1 → (g k).natDegree ≤ 3 - 1 - k) ∧ x ≠ 0 ∧
    (∀ k, 1 ≤ k → k ≤ 3 - 1 → ∑ j, x j ^ k * (((g k).eval (‖x j‖ ^ 2) : ℝ) : ℂ) = 0) ∧ ¬ Reg x := by
  obtain ⟨ζ, h1, h2⟩ : ∃ ζ : ℂ, ζ ^ 2 = ζ - 1 ∧ ‖ζ‖ = 1 := by
    refine ⟨Complex.exp ((Real.pi / 3 : ℝ) * Complex.I), ?_, Complex.norm_exp_ofReal_mul_I _⟩
    have h3 : (√3 : ℝ) ^ 2 = 3 := Real.sq_sqrt (by norm_num)
    rw [Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin, Real.cos_pi_div_three, Real.sin_pi_div_three]
    apply Complex.ext
    · simp [pow_two]; nlinarith
    · simp [pow_two]; ring
  have hz : ζ ≠ 0 := by rintro rfl; simp at h2
  have key : ¬ Reg ![1, ζ, ζ ^ 2] := by
    intro h
    have h5 := (NR.Literal.proposition_8_5_i (n := 3) (by norm_num) (by norm_num) (fun _ => 1) (fun _ _ _ => one_ne_zero)
      (fun _ _ _ i => by rw [Polynomial.coeff_one]; split_ifs <;> norm_num) (fun _ _ _ => by simp)
      (x := ![1, ζ, ζ ^ 2]) (fun h0 => by simpa using congrFun h0 0)).2 h 1 (by norm_num) (by norm_num)
    simp [Fin.sum_univ_three] at h5
    rw [h1] at h5
    have : 2 * ζ = 0 := by linear_combination h5
    exact hz (by simpa using this)
  refine ⟨fun k => if k = 1 then 1 - Polynomial.X else 1, ![1, ζ, ζ ^ 2], ?_, ?_, fun h0 => by simpa using congrFun h0 0, ?_, key⟩
  · intro k hk hk'
    beta_reduce
    split_ifs
    · intro h0
      have := congrArg (Polynomial.eval (0 : ℝ)) h0
      simp at this
    · exact one_ne_zero
  · intro k hk hk'
    beta_reduce
    split_ifs with h
    · subst h
      refine (Polynomial.natDegree_sub_le _ _).trans ?_
      simp
    · simp
  · intro k hk hk'
    obtain rfl | rfl : k = 1 ∨ k = 2 := by omega
    · simp [Fin.sum_univ_three, h2]
    · simp [Fin.sum_univ_three]
      linear_combination (ζ ^ 2 + ζ + 1) * h1

theorem x_ne_zero_needed : (∀ k : ℕ, 1 ≤ k → k ≤ 3 - 1 → ∫ t in (0 : ℝ)..(2 * Real.pi),
      ((∑ j : Fin 3, ((0 : ℝ) + ‖Complex.exp (t * Complex.I) - (0 : Fin 3 → ℂ) j‖ ^ 2) ^ (2 : ℝ) : ℝ) : ℂ) *
        Complex.exp (-(k * t) * Complex.I) = 0) ∧ ¬ Reg (0 : Fin 3 → ℂ) := by
  constructor
  · intro k hk _
    have e : ∀ t : ℝ, ((∑ j : Fin 3, ((0 : ℝ) + ‖Complex.exp (t * Complex.I) - (0 : Fin 3 → ℂ) j‖ ^ 2) ^ (2 : ℝ) : ℝ) : ℂ) *
        Complex.exp (-(k * t) * Complex.I) = 3 * Complex.exp (((-(k : ℤ) : ℤ) : ℂ) * Complex.I * t) := by
      intro t
      have e1 : ((-(k : ℤ) : ℤ) : ℂ) * Complex.I * t = -(k * t) * Complex.I := by push_cast; ring
      rw [e1]
      simp only [Pi.zero_apply, sub_zero, Complex.norm_exp_ofReal_mul_I]
      norm_num
    simp only [e]
    rw [intervalIntegral.integral_const_mul, NR.Literal.integral_exp, ite_eq_right (by omega), mul_zero]
  · rintro ⟨r, t, σ, hr, h⟩
    have h0 := h 0
    simp only [Pi.zero_apply] at h0
    rcases mul_eq_zero.1 h0.symm with h1 | h1
    · exact hr.ne' (by exact_mod_cast h1)
    · exact Complex.exp_ne_zero _ h1

#print axioms nonneg_coefficients_needed
#print axioms x_ne_zero_needed
