import NRConjecture.Literal

/-! V2, test 5: Theorem 7.4 -/

open Finset ComplexConjugate

/-- "x is a regular n-gon" -/
def Reg {n : ℕ} (x : Fin n → ℂ) : Prop := ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
  x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)

/-- the Fourier coefficient of order `k ∈ ℤ` of a `2π`-periodic function, `(1/2π) ∫_0^{2π} F(ϑ) e^{-ikϑ} dϑ` -/
noncomputable def coeff (F : ℝ → ℂ) (k : ℤ) : ℂ :=
  (1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi), F t * Complex.exp (-((k : ℂ) * t * Complex.I))

/-- the convention is the usual one: the coefficient of order `k` of `e^{iqϑ}` is `1` for `k = q` and `0` otherwise -/
theorem coeff_exp (q k : ℤ) : coeff (fun t => Complex.exp ((q : ℂ) * t * Complex.I)) k = if q = k then 1 else 0 := by
  unfold coeff
  have h : ∀ t : ℝ, Complex.exp ((q : ℂ) * t * Complex.I) * Complex.exp (-((k : ℂ) * t * Complex.I)) =
      Complex.exp ((((q - k : ℤ) : ℂ) * Complex.I) * t) := by
    intro t
    rw [← Complex.exp_add]; congr 1; push_cast; ring
  simp only [h]
  rw [NR.Literal.integral_exp]
  have hpi : (Real.pi : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 Real.pi_ne_zero
  by_cases hqk : q = k
  · rw [ite_eq_left (by omega), ite_eq_left hqk]; field_simp
  · rw [ite_eq_right (by omega), ite_eq_right hqk, mul_zero]

/-- the function of Theorem 7.4 -/
noncomputable def F {n : ℕ} (p H : ℝ) (x : Fin n → ℂ) (t : ℝ) : ℂ :=
  ((∑ j, (H + ‖Complex.exp (Complex.I * t) - x j‖ ^ 2) ^ p : ℝ) : ℂ)

/-- Theorem 7.4 as in the paper -/
theorem paper_7_4 {n : ℕ} (hn : 2 ≤ n) (p : ℝ) (hp : p ≥ n - 1) (H : ℝ) (hH : H > -1) (x : Fin n → ℂ) (hx : x ≠ 0)
    (hadm : ∀ z : ℂ, ‖z‖ = 1 → ∀ j, H + ‖z - x j‖ ^ 2 ≥ 0) :
    (∀ k : ℤ, 1 ≤ k → k ≤ n - 1 → coeff (F p H x) k = 0) ↔ Reg x := by
  unfold Reg
  rw [← NR.Literal.theorem_7_4 hn hp hH hx (fun j z hz => hadm z hz j)]
  have hpi : (1 / (2 * Real.pi) : ℂ) ≠ 0 := by
    have : (Real.pi : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 Real.pi_ne_zero
    simp [this]
  have e : ∀ k : ℕ, coeff (F p H x) k = (1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi),
      ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ p : ℝ) : ℂ) * Complex.exp (-(k * t) * Complex.I) := by
    intro k
    have h2 : ∀ t : ℝ, F p H x t * Complex.exp (-((((k : ℕ) : ℤ) : ℂ) * t * Complex.I)) =
        ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ p : ℝ) : ℂ) * Complex.exp (-(k * t) * Complex.I) := by
      intro t
      have h3 : Complex.I * (t : ℂ) = t * Complex.I := mul_comm _ _
      have h4 : -((((k : ℕ) : ℤ) : ℂ) * t * Complex.I) = -(k * t) * Complex.I := by rw [Int.cast_natCast]; ring
      unfold F
      rw [h3, h4]
    unfold coeff
    rw [intervalIntegral.integral_congr fun t _ => h2 t]
  constructor
  · intro h k h1 h2
    have := h k (by exact_mod_cast h1) (by omega)
    rw [e k] at this
    exact (mul_eq_zero.1 this).resolve_left hpi
  · intro h k h1 h2
    obtain ⟨l, rfl⟩ := Int.eq_ofNat_of_zero_le (by omega : 0 ≤ k)
    have := h l (by exact_mod_cast h1) (by omega)
    rw [e l, this, mul_zero]

/-- the sign in the exponential does not matter, because the function is real: orders `k` and `-k` -/
theorem coeff_neg {n : ℕ} (p H : ℝ) (x : Fin n → ℂ) (k : ℤ) : coeff (F p H x) (-k) = conj (coeff (F p H x) k) := by
  have h2 : ∀ t : ℝ, F p H x t * Complex.exp (-(((-k : ℤ) : ℂ) * t * Complex.I)) =
      conj (F p H x t * Complex.exp (-((k : ℂ) * t * Complex.I))) := by
    intro t
    have h3 : conj (F p H x t) = F p H x t := by unfold F; exact Complex.conj_ofReal _
    have h4 : conj (-((k : ℂ) * t * Complex.I)) = -(((-k : ℤ) : ℂ) * t * Complex.I) := by
      rw [map_neg, map_mul, map_mul, Complex.conj_I, Complex.conj_ofReal, map_intCast, Int.cast_neg]; ring
    rw [map_mul, h3, ← Complex.exp_conj, h4]
  have h5 : (1 / (2 * Real.pi) : ℂ) = ((1 / (2 * Real.pi) : ℝ) : ℂ) := by push_cast; rfl
  have h0 : (0 : ℝ) ≤ 2 * Real.pi := by positivity
  unfold coeff
  rw [intervalIntegral.integral_congr fun t _ => h2 t, map_mul, h5, Complex.conj_ofReal, intervalIntegral.integral_of_le h0,
    intervalIntegral.integral_of_le h0, integral_conj]

/-- under the hypotheses the integrand is continuous; so no integral in the theorem is a default value -/
theorem integrand_continuous {n : ℕ} (hn : 2 ≤ n) (p : ℝ) (hp : (n : ℝ) - 1 ≤ p) (H : ℝ) (x : Fin n → ℂ) (k : ℕ) :
    Continuous fun t : ℝ => ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ p : ℝ) : ℂ) * Complex.exp (-(k * t) * Complex.I) := by
  have hn' : (2 : ℝ) ≤ n := by exact_mod_cast hn
  have hp0 : 0 ≤ p := by linarith
  refine Continuous.mul (Complex.continuous_ofReal.comp (continuous_finsetSum _ fun j _ => ?_)) (by fun_prop)
  exact Continuous.rpow_const (by fun_prop) fun t => Or.inr hp0

/-- for `H ≥ 0` the condition on `x` is void -/
example {n : ℕ} (H : ℝ) (hH : 0 ≤ H) (x : Fin n → ℂ) : ∀ j, ∀ z : ℂ, ‖z‖ = 1 → 0 ≤ H + ‖z - x j‖ ^ 2 :=
  fun _ _ _ => by positivity

/-- and for `H = -1/4` it is satisfied by the regular `n`-gon of radius `1/2`; so the hypotheses can be satisfied for negative shifts,
also with one summand equal to `0` at some points of the circle -/
theorem satisfiable {n : ℕ} (hn : 2 ≤ n) : ∃ x : Fin n → ℂ, x ≠ 0 ∧ Reg x ∧ (∀ j, ∀ z : ℂ, ‖z‖ = 1 → 0 ≤ (-1/4 : ℝ) + ‖z - x j‖ ^ 2) ∧
    ∀ k : ℕ, 1 ≤ k → k ≤ n - 1 → ∫ t in (0 : ℝ)..(2 * Real.pi),
      ((∑ j, ((-1/4 : ℝ) + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ ((n : ℝ) - 1/2) : ℝ) : ℂ) * Complex.exp (-(k * t) * Complex.I) = 0 := by
  let x : Fin n → ℂ := fun j => ((1/2 : ℝ) : ℂ) * Complex.exp (((0 + 2 * Real.pi * (((Equiv.refl (Fin n)) j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)
  have hnorm : ∀ j, ‖x j‖ = 1/2 := by
    intro j
    simp only [x]
    rw [norm_mul, Complex.norm_exp_ofReal_mul_I, Complex.norm_real]
    norm_num
  have hx : x ≠ 0 := by
    intro h
    have := hnorm ⟨0, by omega⟩
    rw [h] at this
    norm_num at this
  have hreg : Reg x := ⟨1/2, 0, Equiv.refl _, by norm_num, fun j => rfl⟩
  have hadm : ∀ j, ∀ z : ℂ, ‖z‖ = 1 → 0 ≤ (-1/4 : ℝ) + ‖z - x j‖ ^ 2 := by
    intro j z hz
    have h1 := norm_sub_norm_le z (x j)
    rw [hz, hnorm j] at h1
    nlinarith [norm_nonneg (z - x j)]
  exact ⟨x, hx, hreg, hadm, (NR.Literal.theorem_7_4 hn (by linarith) (by norm_num) hx hadm).2 hreg⟩

#print axioms coeff_exp
#print axioms paper_7_4
#print axioms coeff_neg
#print axioms integrand_continuous
#print axioms satisfiable
