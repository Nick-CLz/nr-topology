import NRConjecture.Literal

/-! V2, test 4: Lemma 2.1 (second half) and Lemma 2.3 -/

open Finset MeasureTheory

/-- the function `h_k` of the paper, formula (5) -/
noncomputable def h (p : ℝ) (k : ℕ) (y : ℝ) : ℝ :=
  (-1) ^ k / (2 * Real.pi) * ∫ ψ in (0 : ℝ)..(2 * Real.pi), (2 * Real.cosh y - 2 * Real.cos ψ) ^ p * Real.cos (k * ψ)

theorem base_nonneg (y ψ : ℝ) : 0 ≤ 2 * Real.cosh y - 2 * Real.cos ψ := by
  linarith [NR.AsStated.two_le_two_cosh y, Real.cos_le_one ψ]

/-- the integrand is continuous for `p > 0`; so the integral is not a default value -/
theorem integrand_cont (p : ℝ) (hp : 0 < p) (k : ℕ) (y : ℝ) :
    Continuous fun ψ : ℝ => (2 * Real.cosh y - 2 * Real.cos ψ) ^ p * Real.cos (k * ψ) := by
  refine Continuous.mul (Continuous.rpow_const (by fun_prop) fun ψ => Or.inr hp.le) (by fun_prop)

/-- what `lemma_2_1_positive` gives: the case `p ≥ 1` of the second sentence of Lemma 2.1 -/
theorem from_literal (p : ℝ) (hp : 1 ≤ p) (k : ℕ) (hk : (k : ℝ) ≤ p) :
    ContinuousOn (h p k) (Set.Ici 0) ∧ ∀ y, 0 ≤ y → 0 < h p k y := by
  obtain ⟨h1, h2⟩ := NR.Literal.lemma_2_1_positive hp hk (h := h p k) fun y => rfl
  exact ⟨h1.continuousOn, fun y _ => h2 y⟩

/-- the case `0 < p < 1` of the paper, in which only `k = 0` occurs; it is NOT contained in `lemma_2_1_positive`, but short -/
theorem missing_case (p : ℝ) (hp : 0 < p) (hp1 : p < 1) (k : ℕ) (hk : (k : ℝ) ≤ p) :
    Continuous (h p k) ∧ ∀ y, 0 < h p k y := by
  have hk0 : k = 0 := by
    have : (k : ℝ) < 1 := by linarith
    exact_mod_cast Nat.lt_one_iff.1 (by exact_mod_cast this)
  subst hk0
  constructor
  · unfold h
    refine continuous_const.mul ?_
    refine intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' ?_ _ _
    refine Continuous.mul (Continuous.rpow_const (by fun_prop) fun ψ => Or.inr hp.le) (by fun_prop)
  · intro y
    unfold h
    have h2pi : (0 : ℝ) < 2 * Real.pi := by positivity
    refine mul_pos (by simp; positivity) ?_
    refine intervalIntegral.intervalIntegral_pos_of_pos_on ((integrand_cont p hp 0 y).intervalIntegrable _ _) (fun ψ hψ => ?_) h2pi
    simp only [Nat.cast_zero, zero_mul, Real.cos_zero, mul_one]
    refine Real.rpow_pos_of_pos ?_ p
    have hc : Real.cos ψ ≠ 1 := fun hc => hψ.1.ne' ((Real.cos_eq_one_iff_of_lt_of_lt (by linarith [hψ.1]) hψ.2).1 hc)
    linarith [NR.AsStated.two_le_two_cosh y, lt_of_le_of_ne (Real.cos_le_one ψ) hc]

/-- so the second sentence of Lemma 2.1 for all real `p > 0`, as in the paper -/
theorem paper_2_1_second (p : ℝ) (hp : 0 < p) (k : ℕ) (hk : (k : ℝ) ≤ p) :
    ContinuousOn (h p k) (Set.Ici 0) ∧ ∀ y, 0 ≤ y → 0 < h p k y := by
  rcases le_or_gt 1 p with h1 | h1
  · exact from_literal p h1 k hk
  · exact ⟨(missing_case p hp h1 k hk).1.continuousOn, fun y _ => (missing_case p hp h1 k hk).2 y⟩

/-! Lemma 2.3 -/

/-- the set `𝒜` of the admissible `r > 0` -/
def Adm (H : ℝ) : Set ℝ := {r | 0 < r ∧ 0 ≤ H + (1 - r) ^ 2}

/-- `f_0` as a function on `𝒜` only: any function whose values on `𝒜` are given by the integral (8) -/
theorem paper_2_3 (p H : ℝ) (hp : 1 ≤ p) (hH : -1 < H) (f₀ : ℝ → ℝ)
    (hf : ∀ r ∈ Adm H, f₀ r = 1 / (2 * Real.pi) * ∫ ψ in (0 : ℝ)..(2 * Real.pi), (H + 1 + r ^ 2 - 2 * r * Real.cos ψ) ^ p)
    (r s : ℝ) (hr : r ∈ Adm H) (hs : s ∈ Adm H) (hrs : r > s) :
    f₀ r > f₀ s ∧ r ^ (-2 * p) * f₀ r < s ^ (-2 * p) * f₀ s := by
  obtain ⟨h1, h2⟩ := NR.Literal.lemma_2_3 hp hH
    (f₀ := fun r => 1 / (2 * Real.pi) * ∫ ψ in (0 : ℝ)..(2 * Real.pi), (H + 1 + r ^ 2 - 2 * r * Real.cos ψ) ^ p) (fun _ => rfl)
    hs.1 hrs hr.2 hs.2
  rw [hf r hr, hf s hs]
  exact ⟨h1, h2⟩

/-- the same with the first definition of the paper, `f_0(r) = r^p h_0(Y(r))`, where `Y(r) ≥ 0` and `cosh Y(r) = (H+1+r²)/(2r)` -/
theorem paper_2_3' (p H : ℝ) (hp : 1 ≤ p) (hH : -1 < H) (Y : ℝ → ℝ)
    (hY : ∀ r ∈ Adm H, 0 ≤ Y r ∧ Real.cosh (Y r) = (H + 1 + r ^ 2) / (2 * r))
    (r s : ℝ) (hr : r ∈ Adm H) (hs : s ∈ Adm H) (hrs : r > s) :
    r ^ p * h p 0 (Y r) > s ^ p * h p 0 (Y s) ∧
      r ^ (-2 * p) * (r ^ p * h p 0 (Y r)) < s ^ (-2 * p) * (s ^ p * h p 0 (Y s)) := by
  have e : ∀ r ∈ Adm H, r ^ p * h p 0 (Y r) =
      1 / (2 * Real.pi) * ∫ ψ in (0 : ℝ)..(2 * Real.pi), (H + 1 + r ^ 2 - 2 * r * Real.cos ψ) ^ p := by
    intro r hr
    unfold h
    rw [(hY r hr).2]
    have h1 : ∀ ψ : ℝ, (H + 1 + r ^ 2 - 2 * r * Real.cos ψ) ^ p =
        r ^ p * ((2 * ((H + 1 + r ^ 2) / (2 * r)) - 2 * Real.cos ψ) ^ p * Real.cos ((0 : ℕ) * ψ)) := by
      intro ψ
      have hb := base_nonneg (Y r) ψ
      rw [(hY r hr).2] at hb
      rw [Nat.cast_zero, zero_mul, Real.cos_zero, mul_one, ← Real.mul_rpow hr.1.le hb]
      congr 1
      have := hr.1.ne'
      field_simp
    simp only [h1]
    rw [intervalIntegral.integral_const_mul]
    ring
  exact paper_2_3 p H hp hH (fun r => r ^ p * h p 0 (Y r)) e r s hr hs hrs

/-- `Y` exists: the number `(H+1+r²)/(2r)` is at least `1` for admissible `r` -/
example (H r : ℝ) (hr : r ∈ Adm H) : 1 ≤ (H + 1 + r ^ 2) / (2 * r) := by
  rw [le_div_iff₀ (by linarith [hr.1])]
  nlinarith [hr.2]

/-- admissible = the summand is nonnegative on the unit circle (sentence before (7)) -/
example (H : ℝ) (x : ℂ) : (0 ≤ H + (1 - ‖x‖) ^ 2) ↔ ∀ z : ℂ, ‖z‖ = 1 → 0 ≤ H + ‖z - x‖ ^ 2 := by
  constructor
  · intro h z hz
    have h1 : |‖z‖ - ‖x‖| ≤ ‖z - x‖ := abs_norm_sub_norm_le z x
    rw [hz] at h1
    have h2 : (1 - ‖x‖) ^ 2 ≤ ‖z - x‖ ^ 2 := by
      rw [← sq_abs (1 - ‖x‖)]
      exact pow_le_pow_left₀ (abs_nonneg _) h1 2
    linarith
  · intro h
    by_cases hx : x = 0
    · have := h 1 (by simp)
      subst hx
      simpa using this
    · have hx' : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 hx
      have h1 := h (x / (‖x‖ : ℂ)) (by rw [norm_div, Complex.norm_real, norm_norm, div_self hx'])
      have h2 : ‖x / (‖x‖ : ℂ) - x‖ ^ 2 = (1 - ‖x‖) ^ 2 := by
        have : x / (‖x‖ : ℂ) - x = (((1 - ‖x‖) / ‖x‖ : ℝ) : ℂ) * x := by
          have : (‖x‖ : ℂ) ≠ 0 := by exact_mod_cast hx'
          push_cast
          field_simp
        rw [this, norm_mul, Complex.norm_real, mul_pow, Real.norm_eq_abs, sq_abs, div_pow]
        field_simp
      rwa [h2] at h1

#print axioms from_literal
#print axioms missing_case
#print axioms paper_2_1_second
#print axioms paper_2_3
#print axioms paper_2_3'
