module

public import NRConjecture.Criterion

@[expose] public section

/-!
# Two estimates with hyperbolic cosines

These are the elementary parts of the proof of `kernel_pos` (`KernelNeg.lean`).

* `slack_sum`: if `0 ≤ K_k ≤ K_0` and `|L_k - K_k| ≤ E` for `k ≤ m`, `E > 0` and `L_m = K_m`, then
  `cosh K_0 + 2 ∑_{k=1}^m c_k |cosh L_k - cosh K_k| < cosh (K_0 + m E)`, where `c_k = 1 - k/(m+1)`.  This uses only that `cosh` is even and
  convex, and `2 ∑ c_k = m`.
* `domination`: if `m ≥ 8`, `τ ≥ log 2`, `0 ≤ L_k ≤ (m - k) τ` and `L_k ≤ m τ + m log (774/1000)`, then `2 ∑_{k=1}^m c_k cosh L_k < cosh (m τ)`.
-/

open Finset

namespace NR

/-! ### The weights -/

/-- The weights `1 - k/(m+1)` are nonnegative for `k ≤ m`. -/
theorem slack_weight_nonneg {m k : ℕ} (hk : k ≤ m) : 0 ≤ 1 - (k : ℝ) / ((m : ℝ) + 1) := by
  have h1 : (k : ℝ) ≤ m := Nat.cast_le.2 hk
  have h2 : (0 : ℝ) < (m : ℝ) + 1 := by positivity
  rw [sub_nonneg, div_le_one h2]
  linarith

/-- `∑_{k=1}^m (1 - k/μ) = m - m (m+1)/(2μ)`. -/
theorem slack_sum_weight_aux (μ : ℝ) (m : ℕ) :
    ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / μ) = m - m * ((m : ℝ) + 1) / 2 / μ := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [Finset.sum_Icc_succ_top (by omega), ih]
    push_cast
    ring

/-- `∑_{k=1}^m (1 - k/(m+1)) = m/2`. -/
theorem slack_sum_weight (m : ℕ) : ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) = m / 2 := by
  have h : (m : ℝ) + 1 ≠ 0 := by positivity
  rw [slack_sum_weight_aux]
  field_simp
  ring

/-! ### Hyperbolic cosines -/

/-- `sinh` is nondecreasing. -/
theorem slack_sinh_le {x y : ℝ} (h : x ≤ y) : Real.sinh x ≤ Real.sinh y := by
  have h1 := Real.exp_le_exp.2 h
  have h2 := Real.exp_le_exp.2 (neg_le_neg h)
  rw [Real.sinh_eq, Real.sinh_eq]
  linarith

/-- `sinh x ≥ 0` for `x ≥ 0`. -/
theorem slack_sinh_nonneg {x : ℝ} (h : 0 ≤ x) : 0 ≤ Real.sinh x := by
  have h1 := slack_sinh_le h
  rwa [Real.sinh_zero] at h1

/-- `cosh (x + y) - cosh (x - y) = 2 sinh x sinh y`. -/
theorem slack_cosh_sub (x y : ℝ) : Real.cosh (x + y) - Real.cosh (x - y) = 2 * Real.sinh x * Real.sinh y := by
  rw [Real.cosh_add, Real.cosh_sub]
  ring

/-- `cosh` is nondecreasing on `[0, ∞)`. -/
theorem slack_cosh_le {x y : ℝ} (hx : 0 ≤ x) (h : x ≤ y) : Real.cosh x ≤ Real.cosh y := by
  have h1 := slack_cosh_sub ((y + x) / 2) ((y - x) / 2)
  rw [show (y + x) / 2 + (y - x) / 2 = y by ring, show (y + x) / 2 - (y - x) / 2 = x by ring] at h1
  have h2 := mul_nonneg (mul_nonneg zero_le_two (slack_sinh_nonneg (by linarith : 0 ≤ (y + x) / 2)))
    (slack_sinh_nonneg (by linarith : 0 ≤ (y - x) / 2))
  linarith

/-- `cosh x ≤ cosh y` if `|x| ≤ y`. -/
theorem slack_cosh_le_of_abs {x y : ℝ} (h : |x| ≤ y) : Real.cosh x ≤ Real.cosh y := by
  rw [← Real.cosh_abs x]
  exact slack_cosh_le (abs_nonneg x) h

/-- `1 < cosh x` for `x > 0`. -/
theorem slack_one_lt_cosh {x : ℝ} (hx : 0 < x) : 1 < Real.cosh x := by
  have h1 := Real.add_one_le_exp x
  have h2 := Real.exp_pos x
  have h3 : Real.exp x * Real.exp (-x) = 1 := by rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
  have h4 : 0 < (Real.exp x - 1) ^ 2 := by
    have : 0 < Real.exp x - 1 := by linarith
    positivity
  have h5 : 0 < Real.exp x * (Real.cosh x - 1) := by
    rw [Real.cosh_eq]
    linarith
  have h6 := (mul_pos_iff_of_pos_left h2).1 h5
  linarith

/-- For `E ≥ 0` the increment `cosh (a + E) - cosh a` is nondecreasing in `a`. -/
theorem slack_cosh_incr {a b E : ℝ} (hab : a ≤ b) (hE : 0 ≤ E) :
    Real.cosh (a + E) - Real.cosh a ≤ Real.cosh (b + E) - Real.cosh b := by
  have h : ∀ x : ℝ, Real.cosh (x + E) - Real.cosh x = 2 * Real.sinh (x + E / 2) * Real.sinh (E / 2) := by
    intro x
    have h1 := slack_cosh_sub (x + E / 2) (E / 2)
    rwa [show x + E / 2 + E / 2 = x + E by ring, show x + E / 2 - E / 2 = x by ring] at h1
  rw [h a, h b]
  exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (slack_sinh_le (by linarith)) zero_le_two)
    (slack_sinh_nonneg (by linarith))

/-- If `|L - K| ≤ E` and `0 ≤ K ≤ K₀`, then `|cosh L - cosh K| ≤ cosh (K₀ + E) - cosh K₀`. -/
theorem slack_abs_cosh_sub {K K₀ L E : ℝ} (hK : 0 ≤ K) (hK0 : K ≤ K₀) (h : |L - K| ≤ E) :
    |Real.cosh L - Real.cosh K| ≤ Real.cosh (K₀ + E) - Real.cosh K₀ := by
  have hE : 0 ≤ E := (abs_nonneg _).trans h
  refine le_trans ?_ (slack_cosh_incr hK0 hE)
  obtain ⟨h1, h2⟩ := abs_le.1 h
  rw [abs_le]
  constructor
  · -- `cosh K - cosh L ≤ cosh (K + E) - cosh K` by convexity
    have h3 : 2 * Real.cosh K ≤ Real.cosh (K + E) + Real.cosh L := by
      rcases le_total K E with h4 | h4
      · -- here `cosh (K + E) ≥ cosh (2 K) ≥ 2 cosh K - 1`
        have h5 := slack_cosh_incr (a := 0) hK hK
        have h6 := slack_cosh_le (x := K + K) (y := K + E) (by linarith) (by linarith)
        have h7 := slack_cosh_le_of_abs (x := 0) (y := |L|) (by rw [abs_zero]; exact abs_nonneg L)
        rw [Real.cosh_abs, Real.cosh_zero] at h7
        rw [zero_add, Real.cosh_zero] at h5
        linarith
      · have h5 := slack_cosh_incr (a := K - E) (b := K) (by linarith) hE
        have h6 := slack_cosh_le (x := K - E) (y := L) (by linarith) (by linarith)
        rw [sub_add_cancel] at h5
        linarith
    linarith
  · have h3 := slack_cosh_le_of_abs (x := L) (y := K + E) (abs_le.2 ⟨by linarith, by linarith⟩)
    linarith

/-- `m (cosh (K + E) - cosh K) ≤ cosh (K + m E) - cosh K` for `E ≥ 0`. -/
theorem slack_cosh_mul (m : ℕ) {K E : ℝ} (hE : 0 ≤ E) :
    m * (Real.cosh (K + E) - Real.cosh K) ≤ Real.cosh (K + m * E) - Real.cosh K := by
  induction m with
  | zero => simp
  | succ m ih =>
    have h := slack_cosh_incr (a := K) (b := K + m * E) (by
      have := mul_nonneg m.cast_nonneg hE
      linarith) hE
    push_cast
    rw [show K + ((m : ℝ) + 1) * E = K + m * E + E by ring]
    linarith

/-- **The errors are smaller than the gain in the first term.** -/
theorem slack_sum {m : ℕ} (hm : 1 ≤ m) {K L : ℕ → ℝ} {E : ℝ} (hE : 0 < E) (hK : ∀ k ≤ m, 0 ≤ K k) (hK0 : ∀ k ≤ m, K k ≤ K 0)
    (hLK : ∀ k ≤ m, |L k - K k| ≤ E) (hLm : L m = K m) :
    Real.cosh (K 0) + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * |Real.cosh (L k) - Real.cosh (K k)| <
      Real.cosh (K 0 + m * E) := by
  have h0 := hK 0 (Nat.zero_le m)
  have h1 : 0 < Real.cosh (K 0 + E) - Real.cosh (K 0) := by
    have h2 := slack_cosh_incr h0 hE.le
    have h3 := slack_one_lt_cosh hE
    rw [zero_add, Real.cosh_zero] at h2
    linarith
  have h2 : ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * |Real.cosh (L k) - Real.cosh (K k)| <
      ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * (Real.cosh (K 0 + E) - Real.cosh (K 0)) := by
    refine Finset.sum_lt_sum (fun k hk => ?_) ⟨m, Finset.mem_Icc.2 ⟨hm, le_rfl⟩, ?_⟩
    · have hk' := (Finset.mem_Icc.1 hk).2
      exact mul_le_mul_of_nonneg_left (slack_abs_cosh_sub (hK k hk') (hK0 k hk') (hLK k hk')) (slack_weight_nonneg hk')
    · rw [hLm, sub_self, abs_zero, mul_zero]
      refine mul_pos ?_ h1
      have h3 : (0 : ℝ) < (m : ℝ) + 1 := by positivity
      rw [sub_pos, div_lt_one h3]
      linarith
  rw [← Finset.sum_mul, slack_sum_weight] at h2
  have h3 := slack_cosh_mul m (K := K 0) hE.le
  linarith

/-! ### Domination by the first term -/

/-- `(14/13) log (3/2) ≤ log 2 + log (774/1000)`, that is `(3/2)^14 ≤ (2 · 774/1000)^13`. -/
theorem slack_log_bound : 14 / 13 * Real.log (3 / 2) ≤ Real.log 2 + Real.log (774 / 1000) := by
  have h : Real.log ((3 / 2) ^ 14) ≤ Real.log ((2 * (774 / 1000)) ^ 13) := Real.log_le_log (by norm_num) (by norm_num)
  rw [Real.log_pow, Real.log_pow, Real.log_mul (by norm_num) (by norm_num)] at h
  push_cast at h
  linarith

/-- `m (774/1000)^m ≤ 104/100` for `m ≥ 8`. -/
theorem slack_pow_bound {m : ℕ} (hm : 8 ≤ m) : (m : ℝ) * (774 / 1000) ^ m ≤ 104 / 100 := by
  induction m, hm using Nat.le_induction with
  | base => norm_num
  | succ m hm ih =>
    have h1 : (8 : ℝ) ≤ m := by exact_mod_cast hm
    have h2 : 0 ≤ ((m : ℝ) - 8) * (774 / 1000) ^ m := mul_nonneg (by linarith) (by positivity)
    have h3 : (0 : ℝ) < (774 / 1000) ^ m := by positivity
    rw [pow_succ]
    push_cast
    linarith

/-- `32 m ≤ 2^m` for `m ≥ 8`. -/
theorem slack_two_pow {m : ℕ} (hm : 8 ≤ m) : 32 * m ≤ 2 ^ m := by
  induction m, hm using Nat.le_induction with
  | base => norm_num
  | succ m hm ih =>
    rw [pow_succ]
    omega

/-- `∑_{j<p} 2^{-(j+3)} ≤ 1/4`. -/
theorem slack_geom (p : ℕ) : ∑ j ∈ range p, (1 / 2 : ℝ) ^ (j + 3) = 1 / 4 - (1 / 2) ^ (p + 2) := by
  induction p with
  | zero => norm_num
  | succ p ih =>
    rw [Finset.sum_range_succ, ih]
    ring

/-- **Domination by the first term.** -/
theorem domination {m : ℕ} (hm : 8 ≤ m) {τ : ℝ} (hτ : Real.log 2 ≤ τ) {L : ℕ → ℝ} (hL0 : ∀ k ∈ Icc 1 m, 0 ≤ L k)
    (hL1 : ∀ k ∈ Icc 1 m, L k ≤ (m - k) * τ) (hL2 : ∀ k ∈ Icc 1 m, L k ≤ m * τ + m * Real.log (774 / 1000)) :
    2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * Real.cosh (L k) < Real.cosh (m * τ) := by
  have hm' : (8 : ℝ) ≤ m := by exact_mod_cast hm
  have hm1 : (0 : ℝ) < (m : ℝ) + 1 := by linarith
  obtain ⟨T, hT⟩ : ∃ T, T = Real.exp (m * τ) := ⟨_, rfl⟩
  have hT0 : 0 < T := by rw [hT]; exact Real.exp_pos _
  obtain ⟨P, hP⟩ : ∃ P : ℝ, P = (774 / 1000) ^ m := ⟨_, rfl⟩
  have hP0 : 0 ≤ P := by rw [hP]; positivity
  -- the two bounds for the exponentials
  have h1 : ∀ k ∈ Icc 1 m, Real.exp (L k) ≤ T * (1 / 2) ^ k := by
    intro k hk
    have h2 : Real.exp (-τ) ≤ 1 / 2 := by
      rw [Real.exp_neg, one_div]
      exact inv_anti₀ two_pos ((Real.log_le_iff_le_exp two_pos).1 hτ)
    calc Real.exp (L k) ≤ Real.exp (m * τ + k * -τ) := Real.exp_le_exp.2 (by linarith [hL1 k hk])
      _ = T * Real.exp (-τ) ^ k := by rw [Real.exp_add, Real.exp_natCast_mul k (-τ), hT]
      _ ≤ T * (1 / 2) ^ k := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (Real.exp_pos _).le h2 k) hT0.le
  have h2 : ∀ k ∈ Icc 1 m, Real.exp (L k) ≤ T * P := by
    intro k hk
    calc Real.exp (L k) ≤ Real.exp (m * τ + m * Real.log (774 / 1000)) := Real.exp_le_exp.2 (hL2 k hk)
      _ = T * P := by rw [Real.exp_add, Real.exp_natCast_mul m (Real.log (774 / 1000)), Real.exp_log (by norm_num), hT, hP]
  -- the sum of the exponentials
  have h3 : ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * Real.exp (L k) ≤
      T * ((2 - 3 / ((m : ℝ) + 1)) * P + 1 / 4) := by
    have hmem : ∀ j < m, j + 1 ∈ Icc 1 m := fun j hj => Finset.mem_Icc.2 ⟨by omega, by omega⟩
    rw [criterion_sum_Icc]
    obtain ⟨p, rfl⟩ : ∃ p, m = p + 2 := ⟨m - 2, by omega⟩
    rw [Finset.sum_range_succ', Finset.sum_range_succ']
    have h4 : ∑ j ∈ range p, (1 - ((j + 1 + 1 + 1 : ℕ) : ℝ) / (((p + 2 : ℕ) : ℝ) + 1)) * Real.exp (L (j + 1 + 1 + 1)) ≤ T * (1 / 4) := by
      calc _ ≤ ∑ j ∈ range p, T * (1 / 2) ^ (j + 3) := by
            refine Finset.sum_le_sum fun j hj => ?_
            have h5 := h1 (j + 1 + 1 + 1) (hmem _ (by have := Finset.mem_range.1 hj; omega))
            have h6 : 1 - ((j + 1 + 1 + 1 : ℕ) : ℝ) / (((p + 2 : ℕ) : ℝ) + 1) ≤ 1 := sub_le_self _ (by positivity)
            exact (mul_le_of_le_one_left (Real.exp_pos _).le h6).trans h5
        _ = T * (1 / 4 - (1 / 2) ^ (p + 2)) := by rw [← Finset.mul_sum, slack_geom]
        _ ≤ T * (1 / 4) := mul_le_mul_of_nonneg_left (sub_le_self _ (by positivity)) hT0.le
    have h5 := mul_le_mul_of_nonneg_left (h2 (0 + 1 + 1) (hmem _ (by omega))) (slack_weight_nonneg (m := p + 2) (k := 0 + 1 + 1) (by omega))
    have h6 := mul_le_mul_of_nonneg_left (h2 (0 + 1) (hmem _ (by omega))) (slack_weight_nonneg (m := p + 2) (k := 0 + 1) (by omega))
    refine (add_le_add (add_le_add h4 h5) h6).trans (le_of_eq ?_)
    push_cast
    ring
  -- `cosh L ≤ (exp L + 1)/2`
  have h4 : ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * Real.cosh (L k) ≤
      (∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * Real.exp (L k) + m / 2) / 2 := by
    rw [← slack_sum_weight m, ← Finset.sum_add_distrib, Finset.sum_div]
    refine Finset.sum_le_sum fun k hk => ?_
    have h5 := slack_weight_nonneg (Finset.mem_Icc.1 hk).2
    have h6 : Real.exp (-L k) ≤ 1 := Real.exp_le_one_iff.2 (neg_nonpos.2 (hL0 k hk))
    rw [Real.cosh_eq]
    have h7 := mul_le_mul_of_nonneg_left h6 h5
    linarith
  -- the numbers
  have h5 : (2 - 3 / ((m : ℝ) + 1)) * P ≤ 13 / 60 := by
    have h6 : (m : ℝ) * P ≤ 104 / 100 := by rw [hP]; exact slack_pow_bound hm
    have h7 : 2 - 3 / ((m : ℝ) + 1) = (2 * m - 1) / ((m : ℝ) + 1) := by
      field_simp
      ring
    rw [h7, div_mul_eq_mul_div, div_le_iff₀ hm1]
    have h8 : P ≤ 13 / 100 := by nlinarith
    nlinarith
  have h6 : 32 * (m : ℝ) ≤ T := by
    have h7 : (2 : ℝ) ^ m ≤ T := by
      rw [hT, Real.exp_natCast_mul]
      exact pow_le_pow_left₀ zero_le_two ((Real.log_le_iff_le_exp two_pos).1 hτ) m
    refine le_trans ?_ h7
    exact_mod_cast slack_two_pow hm
  have h7 := mul_le_mul_of_nonneg_left h5 hT0.le
  have h8 := Real.exp_pos (-(m * τ))
  rw [Real.cosh_eq, ← hT]
  linarith

end NR
