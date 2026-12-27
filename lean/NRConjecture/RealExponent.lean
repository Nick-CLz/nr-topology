module

public import NRConjecture.Criterion
public import Mathlib.MeasureTheory.Integral.DominatedConvergence
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics

@[expose] public section

/-!
# Real exponents (Theorem 7.4 and the second statement of Theorem 1.1 of the paper)

For a real exponent `p ≥ n - 1`, a shift `H > -1` and admissible points (`H + |z - x_j|² ≥ 0` on the unit circle, which is no condition for
`H ≥ 0`) the Fourier coefficients of the orders `1, …, n - 1` of `z ↦ ∑_j (H + |z - x_j|²)^p` on the unit circle vanish exactly for the
regular `n`-gons (`realExponent_iff`).  For `p > n - 1` the sum is never constant, unless all points are `0`
(`not_const_of_real_exponent` for `H ≥ 0`, `rexp_not_const` for `H > -1`).

The coefficients `G m k C` of the integer case are replaced by the integrals `g_{q,κ}(C) = ∫_0^{2π} (C + 2 cos t)^q cos (κ t) dt` (`rexpG`).

* Recursions: (A) from `2 cos t cos κt`, (B) by partial integration, `g_{q,κ}' = q g_{q-1,κ}`, and their consequences (A'), (A''), (T).
* Positivity of `g_{q,k}` for `q > k - 1`: by (A') the function `C^{-(q+k)} g_{q,k}(C)` is decreasing, and it tends to `0`.
* The cone (`rexp_cone`): the logarithmic derivatives `B_k = p g_{p-1,k} / g_{p,k}`, `k ≤ m ≤ p`, lie in the cone of `Cone.lean`.  Induction on
  `m`: by (T) the function `(C² - 4)^{1/2-p} (g_{p-1,k} g_{p,m+1} - g_{p,k} g_{p-1,m+1})` has the derivative
  `-((m+1)² - k²) (C² - 4)^{-1/2-p} g_{p,k} g_{p,m+1} / p`, and it tends to `0` at infinity.  Hence
  `(B_k - B_{m+1}) / ((m+1)² - k²) = (C² - 4)^{p-1/2} g_{p,m+1}(C)⁻¹ ∫_C^∞ (t² - 4)^{-1/2-p} g_{p,m+1}(t) (g_{p,k}(t) / g_{p,k}(C)) dt`,
  where `g_{p,k}(t) / g_{p,k}(C) = exp ∫_C^t B_k`, and the cone is closed under sums, exponentials, integrals and limits.
* The pair kernel for `C, D ≥ 2` (`rexp_kernel`), the pair test (`rexp_pairV_pos`), the Fourier coefficients (`rexp_point_integral`).
-/

open Finset ComplexConjugate Filter Topology Asymptotics

namespace NR

/-! ### The integrals and their recursions -/

/-- The integrals `g_{q,κ}(C) = ∫_0^{2π} (C + 2 cos t)^q cos (κ t) dt`. -/
noncomputable def rexpG (q κ C : ℝ) : ℝ :=
  ∫ t in (0 : ℝ)..(2 * Real.pi), (C + 2 * Real.cos t) ^ q * Real.cos (κ * t)

theorem rexp_base_nonneg {C : ℝ} (hC : 2 ≤ C) (t : ℝ) : 0 ≤ C + 2 * Real.cos t := by
  linarith [Real.neg_one_le_cos t]

theorem rexp_base_pos {C : ℝ} (hC : 2 < C) (t : ℝ) : 0 < C + 2 * Real.cos t := by
  linarith [Real.neg_one_le_cos t]

/-- Continuity in `t`; for `q ≥ 0` there is no condition on `C`. -/
theorem rexp_continuous_base {q C : ℝ} (h : 2 < C ∨ 0 ≤ q) : Continuous fun t : ℝ => (C + 2 * Real.cos t) ^ q :=
  (continuous_const.add (continuous_const.mul Real.continuous_cos)).rpow_const fun t =>
    h.imp (fun h => (rexp_base_pos h t).ne') id

theorem rexp_continuous {q C : ℝ} (h : 2 < C ∨ 0 ≤ q) (κ : ℝ) :
    Continuous fun t : ℝ => (C + 2 * Real.cos t) ^ q * Real.cos (κ * t) :=
  (rexp_continuous_base h).mul (Real.continuous_cos.comp (continuous_const.mul continuous_id))

theorem rexp_integrable {C : ℝ} (hC : 2 < C) (q κ : ℝ) :
    IntervalIntegrable (fun t : ℝ => (C + 2 * Real.cos t) ^ q * Real.cos (κ * t)) MeasureTheory.volume 0 (2 * Real.pi) :=
  (rexp_continuous (q := q) (Or.inl hC) κ).intervalIntegrable _ _

theorem rexp_two_cos_mul_cos (κ t : ℝ) :
    2 * Real.cos t * Real.cos (κ * t) = Real.cos ((κ - 1) * t) + Real.cos ((κ + 1) * t) := by
  rw [sub_mul, add_mul, one_mul, Real.cos_sub, Real.cos_add]
  ring

theorem rexp_two_sin_mul_sin (κ t : ℝ) :
    2 * Real.sin t * Real.sin (κ * t) = Real.cos ((κ - 1) * t) - Real.cos ((κ + 1) * t) := by
  rw [sub_mul, add_mul, one_mul, Real.cos_sub, Real.cos_add]
  ring

/-- (A): `g_{q+1,κ} = C g_{q,κ} + g_{q,κ-1} + g_{q,κ+1}`. -/
theorem rexp_A (q κ : ℝ) {C : ℝ} (hC : 2 < C) :
    rexpG (q + 1) κ C = C * rexpG q κ C + rexpG q (κ - 1) C + rexpG q (κ + 1) C := by
  have hi := rexp_integrable hC q
  unfold rexpG
  rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_add ((hi κ).const_mul C) (hi _),
    ← intervalIntegral.integral_add (((hi κ).const_mul C).add (hi _)) (hi _)]
  refine intervalIntegral.integral_congr fun t _ => ?_
  show (C + 2 * Real.cos t) ^ (q + 1) * Real.cos (κ * t) = _
  rw [Real.rpow_add_one (rexp_base_pos hC t).ne']
  linear_combination (C + 2 * Real.cos t) ^ q * rexp_two_cos_mul_cos κ t

/-- (B), partial integration: `κ g_{q,κ} = q (g_{q-1,κ-1} - g_{q-1,κ+1})`, if `sin (2πκ) = 0`. -/
theorem rexp_B (q : ℝ) {κ C : ℝ} (hC : 2 < C) (hκ : Real.sin (κ * (2 * Real.pi)) = 0) :
    κ * rexpG q κ C = q * (rexpG (q - 1) (κ - 1) C - rexpG (q - 1) (κ + 1) C) := by
  have hi := rexp_integrable hC
  have hd : ∀ t : ℝ, HasDerivAt (fun t : ℝ => (C + 2 * Real.cos t) ^ q * Real.sin (κ * t))
      (κ * ((C + 2 * Real.cos t) ^ q * Real.cos (κ * t)) -
        q * ((C + 2 * Real.cos t) ^ (q - 1) * Real.cos ((κ - 1) * t) -
          (C + 2 * Real.cos t) ^ (q - 1) * Real.cos ((κ + 1) * t))) t := by
    intro t
    have h1 : HasDerivAt (fun t : ℝ => C + 2 * Real.cos t) (2 * -Real.sin t) t :=
      ((Real.hasDerivAt_cos t).const_mul 2).const_add C
    have h2 : HasDerivAt (fun t : ℝ => Real.sin (κ * t)) (Real.cos (κ * t) * κ) t := by
      have h := ((hasDerivAt_id t).const_mul κ).sin
      simpa using h
    refine ((h1.rpow_const (p := q) (Or.inl (rexp_base_pos hC t).ne')).mul h2).congr_deriv ?_
    linear_combination -q * (C + 2 * Real.cos t) ^ (q - 1) * rexp_two_sin_mul_sin κ t
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := 0) (b := 2 * Real.pi) (fun t _ => hd t)
    (((hi q κ).const_mul κ).sub (((hi (q - 1) (κ - 1)).sub (hi (q - 1) (κ + 1))).const_mul q))
  rw [hκ, mul_zero, mul_zero κ, Real.sin_zero, mul_zero, sub_zero,
    intervalIntegral.integral_sub ((hi q κ).const_mul κ) (((hi (q - 1) (κ - 1)).sub (hi (q - 1) (κ + 1))).const_mul q),
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
    intervalIntegral.integral_sub (hi (q - 1) (κ - 1)) (hi (q - 1) (κ + 1))] at h
  unfold rexpG
  linarith

/-- A bound for `x ^ e` on an interval, for every sign of `e`. -/
theorem rexp_rpow_le {lo hi x : ℝ} (hlo : 0 < lo) (h1 : lo ≤ x) (h2 : x ≤ hi) (e : ℝ) : x ^ e ≤ lo ^ e + hi ^ e := by
  have hx : 0 < x := hlo.trans_le h1
  rcases le_total 0 e with he | he
  · exact (Real.rpow_le_rpow hx.le h2 he).trans (le_add_of_nonneg_left (Real.rpow_nonneg hlo.le e))
  · exact (Real.rpow_le_rpow_of_nonpos hlo h1 he).trans
      (le_add_of_nonneg_right (Real.rpow_nonneg (hx.le.trans h2) e))

/-- (C), differentiation under the integral sign: `g_{q,κ}' = q g_{q-1,κ}`. -/
theorem rexp_hasDerivAt (q κ : ℝ) {C : ℝ} (hC : 2 < C) :
    HasDerivAt (fun C => rexpG q κ C) (q * rexpG (q - 1) κ C) C := by
  obtain ⟨δ, hδ⟩ : ∃ δ : ℝ, δ = (C - 2) / 2 := ⟨_, rfl⟩
  have hδ0 : 0 < δ := by rw [hδ]; linarith
  have hlow : ∀ x ∈ Metric.ball C δ, 2 < x ∧ ∀ t : ℝ, δ ≤ x + 2 * Real.cos t ∧ x + 2 * Real.cos t ≤ C + δ + 2 := by
    intro x hx
    rw [Metric.mem_ball, Real.dist_eq, abs_lt] at hx
    refine ⟨by linarith, fun t => ⟨by linarith [Real.neg_one_le_cos t], by linarith [Real.cos_le_one t]⟩⟩
  have hd : ∀ t : ℝ, ∀ x ∈ Metric.ball C δ, HasDerivAt (fun x : ℝ => (x + 2 * Real.cos t) ^ q * Real.cos (κ * t))
      (q * ((x + 2 * Real.cos t) ^ (q - 1) * Real.cos (κ * t))) x := by
    intro t x hx
    have h1 : HasDerivAt (fun x : ℝ => x + 2 * Real.cos t) 1 x := (hasDerivAt_id x).add_const _
    refine ((h1.rpow_const (p := q) (Or.inl (rexp_base_pos (hlow x hx).1 t).ne')).mul_const _).congr_deriv ?_
    ring
  obtain ⟨M, hM⟩ : ∃ M : ℝ, M = |q| * (δ ^ (q - 1) + (C + δ + 2) ^ (q - 1)) := ⟨_, rfl⟩
  have hbd : ∀ t : ℝ, ∀ x ∈ Metric.ball C δ, ‖q * ((x + 2 * Real.cos t) ^ (q - 1) * Real.cos (κ * t))‖ ≤ M := by
    intro t x hx
    obtain ⟨h1, h2⟩ := (hlow x hx).2 t
    have h3 := rexp_rpow_le hδ0 h1 h2 (q - 1)
    have h4 : 0 ≤ (x + 2 * Real.cos t) ^ (q - 1) := Real.rpow_nonneg (hδ0.le.trans h1) _
    rw [norm_mul, norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg h4, hM]
    refine mul_le_mul_of_nonneg_left ?_ (abs_nonneg q)
    calc (x + 2 * Real.cos t) ^ (q - 1) * |Real.cos (κ * t)| ≤ (x + 2 * Real.cos t) ^ (q - 1) * 1 :=
          mul_le_mul_of_nonneg_left (Real.abs_cos_le_one _) h4
      _ ≤ _ := by rw [mul_one]; exact h3
  have hball : Metric.ball C δ ∈ 𝓝[≠] C := mem_nhdsWithin_of_mem_nhds (Metric.ball_mem_nhds C hδ0)
  have hCmem : C ∈ Metric.ball C δ := Metric.mem_ball_self hδ0
  rw [hasDerivAt_iff_tendsto_slope]
  have key := intervalIntegral.tendsto_integral_filter_of_dominated_convergence (l := 𝓝[≠] C) (μ := MeasureTheory.volume)
    (a := 0) (b := 2 * Real.pi)
    (F := fun x t => slope (fun x : ℝ => (x + 2 * Real.cos t) ^ q * Real.cos (κ * t)) C x)
    (f := fun t => q * ((C + 2 * Real.cos t) ^ (q - 1) * Real.cos (κ * t))) (fun _ => M) ?_ ?_ ?_ ?_
  · rw [intervalIntegral.integral_const_mul] at key
    refine key.congr' ?_
    filter_upwards [hball] with x hx
    have hx2 := (hlow x hx).1
    simp only [slope_def_field]
    rw [intervalIntegral.integral_div, intervalIntegral.integral_sub (rexp_integrable hx2 q κ) (rexp_integrable hC q κ)]
    rfl
  · filter_upwards [hball] with x hx
    have hx2 := (hlow x hx).1
    simp only [slope_def_field]
    exact (((rexp_continuous (q := q) (Or.inl hx2) κ).sub (rexp_continuous (q := q) (Or.inl hC) κ)).div_const
      _).aestronglyMeasurable
  · filter_upwards [hball, self_mem_nhdsWithin] with x hx hxC
    refine Eventually.of_forall fun t _ => ?_
    have h := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (fun y hy => (hd t y hy).hasDerivWithinAt)
      (hbd t) (convex_ball C δ) hCmem hx
    have h0 : 0 < ‖x - C‖ := norm_pos_iff.2 (sub_ne_zero.2 hxC)
    rw [slope_def_field, norm_div, div_le_iff₀ h0]
    exact h
  · exact intervalIntegrable_const
  · exact Eventually.of_forall fun t _ => hasDerivAt_iff_tendsto_slope.1 (hd t C hCmem)

/-- (A'): `(q + κ) g_{q,κ} = q (C g_{q-1,κ} + 2 g_{q-1,κ-1})`. -/
theorem rexp_plus (q : ℝ) {κ C : ℝ} (hC : 2 < C) (hκ : Real.sin (κ * (2 * Real.pi)) = 0) :
    (q + κ) * rexpG q κ C = q * (C * rexpG (q - 1) κ C + 2 * rexpG (q - 1) (κ - 1) C) := by
  have h1 := rexp_A (q - 1) κ hC
  rw [sub_add_cancel] at h1
  linear_combination q * h1 + rexp_B q hC hκ

/-- (A''): `(q - κ) g_{q,κ} = q (C g_{q-1,κ} + 2 g_{q-1,κ+1})`. -/
theorem rexp_minus (q : ℝ) {κ C : ℝ} (hC : 2 < C) (hκ : Real.sin (κ * (2 * Real.pi)) = 0) :
    (q - κ) * rexpG q κ C = q * (C * rexpG (q - 1) κ C + 2 * rexpG (q - 1) (κ + 1) C) := by
  have h1 := rexp_A (q - 1) κ hC
  rw [sub_add_cancel] at h1
  linear_combination q * h1 - rexp_B q hC hκ

theorem rexp_sin_sub_one {κ : ℝ} (hκ : Real.sin (κ * (2 * Real.pi)) = 0) : Real.sin ((κ - 1) * (2 * Real.pi)) = 0 := by
  rw [sub_mul, one_mul, Real.sin_sub_two_pi, hκ]

/-- (T), the three-term relation:
`(q² - κ²) g_{q,κ} = q ((2q - 1) C g_{q-1,κ} - (q - 1) (C² - 4) g_{q-2,κ})`. -/
theorem rexp_three_term (q : ℝ) {κ C : ℝ} (hC : 2 < C) (hκ : Real.sin (κ * (2 * Real.pi)) = 0) :
    (q ^ 2 - κ ^ 2) * rexpG q κ C =
      q * ((2 * q - 1) * C * rexpG (q - 1) κ C - (q - 1) * (C ^ 2 - 4) * rexpG (q - 1 - 1) κ C) := by
  have h1 := rexp_plus q hC hκ
  have h2 := rexp_minus (q - 1) hC (rexp_sin_sub_one hκ)
  have h3 := rexp_plus (q - 1) hC hκ
  rw [sub_add_cancel] at h2
  linear_combination (q - κ) * h1 + 2 * q * h2 - q * C * h3

theorem rexp_sin_nat (k : ℕ) : Real.sin ((k : ℝ) * (2 * Real.pi)) = 0 := by
  have h := Real.sin_nat_mul_pi (k * 2)
  rwa [Nat.cast_mul, Nat.cast_ofNat, mul_assoc] at h

/-! ### Size at infinity and positivity -/

/-- `g_{q,κ}(C) = O(C^q)`. -/
theorem rexp_isBigO (q κ : ℝ) : (fun C => rexpG q κ C) =O[atTop] fun C : ℝ => C ^ q := by
  refine IsBigO.of_bound (((1 / 2 : ℝ) ^ q + 2 ^ q) * |2 * Real.pi - 0|) ?_
  filter_upwards [eventually_ge_atTop (4 : ℝ)] with C hC
  have hC0 : 0 < C := by linarith
  have h1 : ∀ t ∈ Set.uIoc 0 (2 * Real.pi), ‖(C + 2 * Real.cos t) ^ q * Real.cos (κ * t)‖ ≤
      ((1 / 2 : ℝ) ^ q + 2 ^ q) * C ^ q := by
    intro t _
    have h2 : 1 / 2 * C ≤ C + 2 * Real.cos t := by linarith [Real.neg_one_le_cos t]
    have h3 : C + 2 * Real.cos t ≤ 2 * C := by linarith [Real.cos_le_one t]
    have h4 : 0 ≤ (C + 2 * Real.cos t) ^ q := Real.rpow_nonneg (by linarith) _
    rw [norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg h4, add_mul, ← Real.mul_rpow (by norm_num) hC0.le,
      ← Real.mul_rpow (by norm_num) hC0.le]
    exact (mul_le_of_le_one_right h4 (Real.abs_cos_le_one _)).trans (rexp_rpow_le (by linarith) h2 h3 q)
  refine (intervalIntegral.norm_integral_le_of_norm_le_const h1).trans_eq ?_
  rw [Real.norm_of_nonneg (Real.rpow_nonneg hC0.le q)]
  ring

/-- `g_{q,κ}(C) = O(C^{q-1})` for `κ ≠ 0`. -/
theorem rexp_isBigO_sub_one (q : ℝ) {κ : ℝ} (hκ : Real.sin (κ * (2 * Real.pi)) = 0) (h0 : κ ≠ 0) :
    (fun C => rexpG q κ C) =O[atTop] fun C : ℝ => C ^ (q - 1) := by
  refine (((rexp_isBigO (q - 1) (κ - 1)).sub (rexp_isBigO (q - 1) (κ + 1))).const_mul_left (q / κ)).congr' ?_
    EventuallyEq.rfl
  filter_upwards [eventually_gt_atTop (2 : ℝ)] with C hC
  have h := rexp_B q hC hκ
  field_simp
  linarith

/-- A decreasing function on `(2, ∞)` with the limit `0` is nonnegative. -/
theorem rexp_nonneg_of_deriv {F F' : ℝ → ℝ} (hd : ∀ C, 2 < C → HasDerivAt F (F' C) C) (h : ∀ C, 2 < C → F' C ≤ 0)
    (hl : Tendsto F atTop (𝓝 0)) {C : ℝ} (hC : 2 < C) : 0 ≤ F C := by
  have hanti : AntitoneOn F (Set.Ioi 2) := by
    refine antitoneOn_of_deriv_nonpos (convex_Ioi 2) (fun x hx => (hd x hx).continuousAt.continuousWithinAt) ?_ ?_
    · rw [interior_Ioi]
      exact fun x hx => (hd x hx).differentiableAt.differentiableWithinAt
    · rw [interior_Ioi]
      intro x hx
      rw [(hd x hx).deriv]
      exact h x hx
  refine le_of_tendsto hl ?_
  filter_upwards [eventually_ge_atTop C] with x hx using hanti hC (hC.trans_le hx) hx

/-- A strictly decreasing function on `(2, ∞)` with the limit `0` is positive. -/
theorem rexp_pos_of_deriv {F F' : ℝ → ℝ} (hd : ∀ C, 2 < C → HasDerivAt F (F' C) C) (h : ∀ C, 2 < C → F' C < 0)
    (hl : Tendsto F atTop (𝓝 0)) {C : ℝ} (hC : 2 < C) : 0 < F C := by
  have hanti : StrictAntiOn F (Set.Ioi 2) := by
    refine strictAntiOn_of_deriv_neg (convex_Ioi 2) (fun x hx => (hd x hx).continuousAt.continuousWithinAt) ?_
    rw [interior_Ioi]
    intro x hx
    rw [(hd x hx).deriv]
    exact h x hx
  have h1 : 2 < C + 1 := by linarith
  exact (rexp_nonneg_of_deriv hd (fun C hC => (h C hC).le) hl h1).trans_lt (hanti hC h1 (by linarith))

/-- Derivative of `C^{-(q+κ)} g_{q,κ}(C)`. -/
theorem rexp_weight_deriv (q : ℝ) {κ C : ℝ} (hC : 2 < C) (hκ : Real.sin (κ * (2 * Real.pi)) = 0) :
    HasDerivAt (fun C : ℝ => C ^ (-(q + κ)) * rexpG q κ C)
      (-(C ^ (-(q + κ) - 1) * (2 * q * rexpG (q - 1) (κ - 1) C))) C := by
  have hC0 : C ≠ 0 := by linarith
  refine ((Real.hasDerivAt_rpow_const (p := -(q + κ)) (Or.inl hC0)).mul (rexp_hasDerivAt q κ hC)).congr_deriv ?_
  have h1 : C ^ (-(q + κ)) = C ^ (-(q + κ) - 1) * C := by rw [← Real.rpow_add_one hC0, sub_add_cancel]
  rw [h1]
  linear_combination -C ^ (-(q + κ) - 1) * rexp_plus q hC hκ

theorem rexp_weight_tendsto (q : ℝ) {κ : ℝ} (hκ : 0 < κ) :
    Tendsto (fun C : ℝ => C ^ (-(q + κ)) * rexpG q κ C) atTop (𝓝 0) := by
  refine ((isBigO_refl (fun C : ℝ => C ^ (-(q + κ))) atTop).mul (rexp_isBigO q κ)).trans_tendsto
    ((tendsto_rpow_neg_atTop hκ).congr' ?_)
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with C hC
  rw [← Real.rpow_add hC]
  congr 1
  ring

/-- **Positivity**: for `C > 2` we have `g_{q,k}(C) > 0` if `q > k - 1`, and `g_{q,k}(C) ≥ 0` if `q = k - 1`. -/
theorem rexp_pos_aux (k : ℕ) : ∀ q : ℝ, (k : ℝ) - 1 ≤ q → ∀ C : ℝ, 2 < C →
    0 ≤ rexpG q k C ∧ ((k : ℝ) - 1 < q → 0 < rexpG q k C) := by
  induction k with
  | zero =>
    intro q _ C hC
    have h : 0 < rexpG q (0 : ℕ) C := by
      refine intervalIntegral.intervalIntegral_pos_of_pos (rexp_integrable hC q _) (fun t => ?_) (by positivity)
      rw [Nat.cast_zero, zero_mul, Real.cos_zero, mul_one]
      exact Real.rpow_pos_of_pos (rexp_base_pos hC t) q
    exact ⟨h.le, fun _ => h⟩
  | succ k ih =>
    intro q hq C hC
    have hk : (0 : ℝ) ≤ k := k.cast_nonneg
    have hκ := rexp_sin_nat (k + 1)
    have hκ0 : (0 : ℝ) < ((k + 1 : ℕ) : ℝ) := by positivity
    have e : ((k + 1 : ℕ) : ℝ) - 1 = k := by push_cast; ring
    rw [e] at hq ⊢
    have hd := fun C (hC : 2 < C) => rexp_weight_deriv q hC hκ
    have hw : ∀ (C : ℝ) (a : ℝ), 2 < C → 0 < C ^ a := fun C a hC => Real.rpow_pos_of_pos (by linarith) a
    refine ⟨?_, fun hq' => ?_⟩
    · refine (mul_nonneg_iff_of_pos_left (hw C _ hC)).1 (rexp_nonneg_of_deriv hd (fun C hC => ?_)
        (rexp_weight_tendsto q hκ0) hC)
      rw [e]
      have h1 := (ih (q - 1) (by linarith) C hC).1
      have h2 := hw C (-(q + ((k + 1 : ℕ) : ℝ)) - 1) hC
      have h3 : 0 ≤ q := hk.trans hq
      exact neg_nonpos.2 (by positivity)
    · refine (mul_pos_iff_of_pos_left (hw C _ hC)).1 (rexp_pos_of_deriv hd (fun C hC => ?_)
        (rexp_weight_tendsto q hκ0) hC)
      rw [e]
      have h1 := (ih (q - 1) (by linarith) C hC).2 (by linarith)
      have h2 := hw C (-(q + ((k + 1 : ℕ) : ℝ)) - 1) hC
      have h3 : 0 < q := hk.trans_lt hq'
      exact neg_neg_iff_pos.2 (by positivity)

/-! ### Values up to `C = 2` -/

theorem rexp_continuous_C {p : ℝ} (hp : 0 ≤ p) (κ : ℝ) : Continuous fun C => rexpG p κ C := by
  refine intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' ?_ _ _
  exact ((continuous_fst.add (continuous_const.mul (Real.continuous_cos.comp continuous_snd))).rpow_const
    fun _ => Or.inr hp).mul (Real.continuous_cos.comp (continuous_const.mul continuous_snd))

/-- `C^{-(p+k)} g_{p,k}(C)` is decreasing on `[2, ∞)`. -/
theorem rexp_antitone {p : ℝ} (hp : 1 ≤ p) {k : ℕ} (hk : (k : ℝ) - 1 ≤ p) :
    AntitoneOn (fun C : ℝ => C ^ (-(p + k)) * rexpG p k C) (Set.Ici 2) := by
  have hnn : ∀ C : ℝ, 2 < C → 0 ≤ rexpG (p - 1) ((k : ℝ) - 1) C := by
    intro C hC
    cases k with
    | zero =>
      have e : rexpG (p - 1) (((0 : ℕ) : ℝ) - 1) C = rexpG (p - 1) ((1 : ℕ) : ℝ) C := by
        unfold rexpG
        refine intervalIntegral.integral_congr fun t _ => ?_
        have h : (((0 : ℕ) : ℝ) - 1) * t = -(((1 : ℕ) : ℝ) * t) := by push_cast; ring
        show _ * Real.cos _ = _ * Real.cos _
        rw [h, Real.cos_neg]
      rw [e]
      exact (rexp_pos_aux 1 (p - 1) (by push_cast; linarith) C hC).1
    | succ k =>
      have e : ((k + 1 : ℕ) : ℝ) - 1 = k := by push_cast; ring
      rw [e] at hk ⊢
      exact (rexp_pos_aux k (p - 1) (by linarith) C hC).1
  have hd := fun (C : ℝ) (hC : 2 < C) => rexp_weight_deriv p hC (rexp_sin_nat k)
  refine antitoneOn_of_deriv_nonpos (convex_Ici 2) ?_ ?_ ?_
  · intro C hC
    have hC0 : C ≠ 0 := by have : (2 : ℝ) ≤ C := hC; linarith
    exact ((Real.continuousAt_rpow_const C _ (Or.inl hC0)).mul
      (rexp_continuous_C (by linarith) k).continuousAt).continuousWithinAt
  · rw [interior_Ici]
    exact fun C hC => (hd C hC).differentiableAt.differentiableWithinAt
  · rw [interior_Ici]
    intro C hC
    rw [(hd C hC).deriv]
    have hC0 : (0 : ℝ) < C := by have : (2 : ℝ) < C := hC; linarith
    have h1 := hnn C hC
    have h2 := Real.rpow_pos_of_pos hC0 (-(p + (k : ℝ)) - 1)
    exact neg_nonpos.2 (by positivity)

/-- Positivity for `C ≥ 2`. -/
theorem rexp_pos {p : ℝ} (hp : 1 ≤ p) {k : ℕ} (hk : (k : ℝ) - 1 < p) {C : ℝ} (hC : 2 ≤ C) : 0 < rexpG p k C := by
  have h1 : 0 < (C + 1) ^ (-(p + k)) * rexpG p k (C + 1) :=
    mul_pos (Real.rpow_pos_of_pos (by linarith) _) ((rexp_pos_aux k p hk.le (C + 1) (by linarith)).2 hk)
  have h2 := rexp_antitone hp hk.le (show C ∈ Set.Ici (2 : ℝ) from hC)
    (show C + 1 ∈ Set.Ici (2 : ℝ) from (by linarith : (2 : ℝ) ≤ C + 1)) (by linarith)
  exact (mul_pos_iff_of_pos_left (Real.rpow_pos_of_pos (by linarith) (-(p + (k : ℝ))))).1 (h1.trans_le h2)

/-- The values of order `0`: `0 ≤ log (g_{p,0}(C) / g_{p,0}(D)) ≤ p log (C / D)` for `C ≥ D ≥ 2`. -/
theorem rexp_log_zero {p : ℝ} (hp : 1 ≤ p) {C D : ℝ} (hD : 2 ≤ D) (hDC : D ≤ C) :
    |Real.log (rexpG p (0 : ℕ) C) - Real.log (rexpG p (0 : ℕ) D)| ≤ p * (Real.log C - Real.log D) := by
  have hC : 2 ≤ C := hD.trans hDC
  have hC0 : 0 < C := by linarith
  have hD0 : 0 < D := by linarith
  have h0 : ((0 : ℕ) : ℝ) - 1 < p := by push_cast; linarith
  have hgC := rexp_pos hp h0 hC
  have hgD := rexp_pos hp h0 hD
  have h1 : Real.log (rexpG p (0 : ℕ) D) ≤ Real.log (rexpG p (0 : ℕ) C) := by
    refine Real.log_le_log hgD ?_
    have hi : ∀ C : ℝ, IntervalIntegrable (fun t : ℝ => (C + 2 * Real.cos t) ^ p * Real.cos (((0 : ℕ) : ℝ) * t))
        MeasureTheory.volume 0 (2 * Real.pi) := fun C =>
      (rexp_continuous (q := p) (C := C) (Or.inr (by linarith)) _).intervalIntegrable _ _
    refine intervalIntegral.integral_mono (by positivity) (hi D) (hi C) fun t => ?_
    show _ * _ ≤ _ * _
    rw [Nat.cast_zero, zero_mul, Real.cos_zero, mul_one, mul_one]
    exact Real.rpow_le_rpow (rexp_base_nonneg hD t) (by linarith) (by linarith)
  have h2 := rexp_antitone hp h0.le (show D ∈ Set.Ici (2 : ℝ) from hD) (show C ∈ Set.Ici (2 : ℝ) from hC) hDC
  have h3 := Real.log_le_log (mul_pos (Real.rpow_pos_of_pos hC0 _) hgC) h2
  rw [Real.log_mul (Real.rpow_pos_of_pos hC0 _).ne' hgC.ne', Real.log_mul (Real.rpow_pos_of_pos hD0 _).ne' hgD.ne',
    Real.log_rpow hC0, Real.log_rpow hD0, Nat.cast_zero, add_zero] at h3
  rw [Nat.cast_zero] at h1 ⊢
  rw [abs_of_nonneg (by linarith)]
  linarith

/-! ### The cone -/

/-- The cone is closed under limits. -/
theorem rexp_cone_of_tendsto {ι : Type*} {l : Filter ι} [l.NeBot] {m : ℕ} : ∀ {Φ : ι → ℕ → ℝ} {φ : ℕ → ℝ},
    (∀ᶠ i in l, Cone m (Φ i)) → (∀ k : ℕ, k ≤ m → Tendsto (fun i => Φ i k) l (𝓝 (φ k))) → Cone m φ := by
  induction m with
  | zero => exact fun h hl => ge_of_tendsto (hl 0 le_rfl) h
  | succ m ih =>
    intro Φ φ h hl
    rw [cone_succ_iff]
    exact ⟨ge_of_tendsto (hl (m + 1) le_rfl) (h.mono fun i hi => (cone_succ_iff.1 hi).1),
      ih (h.mono fun i hi => (cone_succ_iff.1 hi).2) fun k hk =>
        ((hl k (by omega)).sub (hl (m + 1) le_rfl)).div_const _⟩

/-- The cone is closed under the exponential function. -/
theorem rexp_cone_exp {m : ℕ} {L : ℕ → ℝ} (h : Cone m L) : Cone m (fun k => Real.exp (L k)) := by
  refine rexp_cone_of_tendsto (l := atTop) (Φ := fun N k => ∑ i ∈ range N, L k ^ i / (i.factorial : ℝ))
    (Eventually.of_forall fun N => ?_) fun k _ => ?_
  · induction N with
    | zero => exact (Cone.const m le_rfl).congr fun k _ => by simp
    | succ N ih =>
      refine (ih.add ((h.pow N).smul (a := (N.factorial : ℝ)⁻¹) (by positivity))).congr fun k _ => ?_
      rw [Finset.sum_range_succ, div_eq_inv_mul]
  · rw [Real.exp_eq_exp_ℝ]
    exact (NormedSpace.expSeries_div_hasSum_exp (L k)).tendsto_sum_nat

/-- The weighted Wronskian `(C² - 4)^{1/2-p} (g_{p-1,κ} g_{p,μ} - g_{p,κ} g_{p-1,μ})` and its derivative. -/
theorem rexp_wronskian {p κ μ C : ℝ} (hp : p ≠ 0) (hC : 2 < C) (hκ : Real.sin (κ * (2 * Real.pi)) = 0)
    (hμ : Real.sin (μ * (2 * Real.pi)) = 0) :
    HasDerivAt (fun t : ℝ => (t ^ 2 - 4) ^ (1 / 2 - p) *
        (rexpG (p - 1) κ t * rexpG p μ t - rexpG p κ t * rexpG (p - 1) μ t))
      (-((C ^ 2 - 4) ^ (1 / 2 - p - 1) * ((μ ^ 2 - κ ^ 2) / p * (rexpG p κ C * rexpG p μ C)))) C := by
  have h4 : C ^ 2 - 4 ≠ 0 := by nlinarith
  have h1 : HasDerivAt (fun t : ℝ => t ^ 2 - 4) (2 * C) C := by
    simpa using (hasDerivAt_pow 2 C).sub_const 4
  have h2 := (h1.rpow_const (p := 1 / 2 - p) (Or.inl h4)).mul
    (((rexp_hasDerivAt (p - 1) κ hC).mul (rexp_hasDerivAt p μ hC)).sub
      ((rexp_hasDerivAt p κ hC).mul (rexp_hasDerivAt (p - 1) μ hC)))
  refine h2.congr_deriv ?_
  have h3 : (C ^ 2 - 4) ^ (1 / 2 - p) = (C ^ 2 - 4) ^ (1 / 2 - p - 1) * (C ^ 2 - 4) := by
    rw [← Real.rpow_add_one h4, sub_add_cancel]
  simp only [Pi.sub_apply, Pi.mul_apply]
  rw [h3]
  have h5 := rexp_three_term p hC hκ
  have h6 := rexp_three_term p hC hμ
  generalize (C ^ 2 - 4) ^ (1 / 2 - p - 1) = E
  have h7 : p * -(E * ((μ ^ 2 - κ ^ 2) / p * (rexpG p κ C * rexpG p μ C))) =
      -(E * ((μ ^ 2 - κ ^ 2) * (rexpG p κ C * rexpG p μ C))) := by
    field_simp
  refine mul_left_cancel₀ hp ?_
  rw [h7]
  linear_combination E * rexpG p μ C * h5 - E * rexpG p κ C * h6

/-- The weighted Wronskian tends to `0` at infinity (it is `O(1/C)`). -/
theorem rexp_wronskian_tendsto {p κ μ : ℝ} (hp : 1 ≤ p) (hμ : Real.sin (μ * (2 * Real.pi)) = 0) (hμ0 : μ ≠ 0) :
    Tendsto (fun t : ℝ => (t ^ 2 - 4) ^ (1 / 2 - p) *
      (rexpG (p - 1) κ t * rexpG p μ t - rexpG p κ t * rexpG (p - 1) μ t)) atTop (𝓝 0) := by
  have hN : (fun t : ℝ => (t ^ 2 - 4) ^ (1 / 2 - p)) =O[atTop] fun t : ℝ => t ^ (1 - 2 * p) := by
    refine IsBigO.of_bound ((1 / 2 : ℝ) ^ (1 / 2 - p)) ?_
    filter_upwards [eventually_ge_atTop (4 : ℝ)] with t ht
    have ht0 : 0 < t := by linarith
    have h1 : 0 < 1 / 2 * t ^ 2 := by positivity
    have h2 : 1 / 2 * t ^ 2 ≤ t ^ 2 - 4 := by nlinarith
    have h3 : t ^ (1 - 2 * p) = (t ^ 2) ^ (1 / 2 - p) := by
      rw [← Real.rpow_natCast_mul ht0.le]
      congr 1
      push_cast
      ring
    rw [Real.norm_of_nonneg (Real.rpow_nonneg (h1.le.trans h2) _), Real.norm_of_nonneg (Real.rpow_nonneg ht0.le _), h3,
      ← Real.mul_rpow (by norm_num) (by positivity)]
    exact Real.rpow_le_rpow_of_nonpos h1 h2 (by linarith)
  have hW1 : (fun t : ℝ => rexpG (p - 1) κ t * rexpG p μ t) =O[atTop] fun t : ℝ => t ^ (2 * p - 2) := by
    refine ((rexp_isBigO (p - 1) κ).mul (rexp_isBigO_sub_one p hμ hμ0)).congr' EventuallyEq.rfl ?_
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
    rw [← Real.rpow_add ht]
    congr 1
    ring
  have hW2 : (fun t : ℝ => rexpG p κ t * rexpG (p - 1) μ t) =O[atTop] fun t : ℝ => t ^ (2 * p - 2) := by
    refine ((rexp_isBigO p κ).mul (rexp_isBigO_sub_one (p - 1) hμ hμ0)).congr' EventuallyEq.rfl ?_
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
    rw [← Real.rpow_add ht]
    congr 1
    ring
  refine (hN.mul (hW1.sub hW2)).trans_tendsto ((tendsto_rpow_neg_atTop (y := 1) zero_lt_one).congr' ?_)
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
  rw [← Real.rpow_add ht]
  congr 1
  ring

/-- Integration of the logarithmic derivatives. -/
theorem rexp_cone_log_of_cone {p : ℝ} {m : ℕ} (hm : (m : ℝ) ≤ p)
    (h : ∀ C : ℝ, 2 < C → Cone m (fun k => p * rexpG (p - 1) k C / rexpG p k C)) {C D : ℝ} (hD : 2 < D) (hDC : D ≤ C) :
    Cone m (fun k => Real.log (rexpG p k C) - Real.log (rexpG p k D)) := by
  refine cone_of_deriv hDC m (fun s k => Real.log (rexpG p k s)) (fun s k => p * rexpG (p - 1) k s / rexpG p k s)
    (fun s hs k hk => ?_) (fun s hs => h s (hD.trans_le hs.1))
  have h1 : (k : ℝ) ≤ p := (Nat.cast_le.2 hk).trans hm
  exact (rexp_hasDerivAt p k (hD.trans_le hs.1)).log
    ((rexp_pos_aux k p (by linarith) s (hD.trans_le hs.1)).2 (by linarith)).ne'

/-- **The logarithmic derivatives `B_k = p g_{p-1,k} / g_{p,k}`, `0 ≤ k ≤ m`, lie in the cone** for real `p ≥ max(m, 1)` and `C > 2`. -/
theorem rexp_cone {p : ℝ} (hp : 1 ≤ p) (m : ℕ) : (m : ℝ) ≤ p → ∀ C : ℝ, 2 < C →
    Cone m (fun k => p * rexpG (p - 1) k C / rexpG p k C) := by
  have hp0 : 0 < p := by linarith
  have upos : ∀ k : ℕ, (k : ℝ) ≤ p → ∀ C : ℝ, 2 < C → 0 < rexpG p k C := fun k hk C hC =>
    (rexp_pos_aux k p (by linarith) C hC).2 (by linarith)
  have vnn : ∀ k : ℕ, (k : ℝ) ≤ p → ∀ C : ℝ, 2 < C → 0 ≤ rexpG (p - 1) k C := fun k hk C hC =>
    (rexp_pos_aux k (p - 1) (by linarith) C hC).1
  induction m with
  | zero =>
    intro h0 C hC
    exact div_nonneg (mul_nonneg hp0.le (vnn 0 h0 C hC)) (upos 0 h0 C hC).le
  | succ m ih =>
    intro hm C hC
    have hkp : ∀ k : ℕ, k ≤ m → (k : ℝ) ≤ p := fun k hk =>
      (Nat.cast_le.2 (by omega : k ≤ m + 1)).trans hm
    have hΔ : ∀ k : ℕ, k ≤ m → 0 < ((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2 := by
      intro k hk
      have h1 : (k : ℝ) ≤ m := by exact_mod_cast hk
      have h2 : (0 : ℝ) ≤ k := k.cast_nonneg
      nlinarith
    have h4 : ∀ t : ℝ, 2 < t → 0 < t ^ 2 - 4 := fun t ht => by nlinarith
    have hc : ((m + 1 : ℕ) : ℝ) = (m : ℝ) + 1 := by push_cast; ring
    rw [cone_succ_iff]
    refine ⟨div_nonneg (mul_nonneg hp0.le (vnn _ hm C hC)) (upos _ hm C hC).le, ?_⟩
    -- the function that is integrated from `C` to infinity
    obtain ⟨F, hF⟩ : ∃ F : ℝ → ℕ → ℝ, ∀ t k, F t k = ((t ^ 2 - 4) ^ (1 / 2 - p) *
        (rexpG (p - 1) k t * rexpG p (m + 1 : ℕ) t - rexpG p k t * rexpG (p - 1) (m + 1 : ℕ) t)) *
          (-(((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2)⁻¹ * (rexpG p k C)⁻¹) := ⟨_, fun _ _ => rfl⟩
    obtain ⟨F', hF'⟩ : ∃ F' : ℝ → ℕ → ℝ, ∀ t k, F' t k = (t ^ 2 - 4) ^ (1 / 2 - p - 1) / p * rexpG p (m + 1 : ℕ) t *
        (rexpG p k t / rexpG p k C) := ⟨_, fun _ _ => rfl⟩
    have hder : ∀ t : ℝ, 2 < t → ∀ k : ℕ, k ≤ m → HasDerivAt (fun s => F s k) (F' t k) t := by
      intro t ht k hk
      have h := (rexp_wronskian hp0.ne' ht (rexp_sin_nat k) (rexp_sin_nat (m + 1))).mul_const
        (-(((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2)⁻¹ * (rexpG p k C)⁻¹)
      refine (h.congr_of_eventuallyEq (Eventually.of_forall fun s => hF s k)).congr_deriv ?_
      have h1 := (hΔ k hk).ne'
      have h2 := (upos k (hkp k hk) C hC).ne'
      rw [hF', hc]
      field_simp
    have hcone : ∀ t : ℝ, C ≤ t → Cone m (F' t) := by
      intro t ht
      have h1 := rexp_cone_log_of_cone (hkp m le_rfl) (ih (hkp m le_rfl)) hC ht
      have ht2 := hC.trans_le ht
      refine ((rexp_cone_exp h1).smul (a := (t ^ 2 - 4) ^ (1 / 2 - p - 1) / p * rexpG p (m + 1 : ℕ) t) ?_).congr
        fun k hk => ?_
      · exact mul_nonneg (div_nonneg (Real.rpow_nonneg (h4 t ht2).le _) hp0.le) (upos _ hm t ht2).le
      · rw [hF', Real.exp_sub, Real.exp_log (upos k (hkp k hk) t ht2), Real.exp_log (upos k (hkp k hk) C hC)]
    have hlim : Cone m (fun k => 0 - F C k) := by
      refine rexp_cone_of_tendsto (l := atTop) (Φ := fun T k => F T k - F C k) ?_ fun k _ => ?_
      · filter_upwards [eventually_ge_atTop C] with T hT
        exact cone_of_deriv hT m F F' (fun t ht k hk => hder t (hC.trans_le ht.1) k hk) (fun t ht => hcone t ht.1)
      · refine Tendsto.sub_const ?_ _
        have h := (rexp_wronskian_tendsto (κ := k) hp (rexp_sin_nat (m + 1)) (Nat.cast_ne_zero.2 m.succ_ne_zero)).mul_const
          (-(((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2)⁻¹ * (rexpG p k C)⁻¹)
        rw [zero_mul] at h
        exact h.congr fun T => (hF T k).symm
    have hN := Real.rpow_pos_of_pos (h4 C hC) (1 / 2 - p)
    have hu := upos _ hm C hC
    refine (hlim.smul (a := p / ((C ^ 2 - 4) ^ (1 / 2 - p) * rexpG p (m + 1 : ℕ) C)) (by positivity)).congr fun k hk => ?_
    have h1 := (hΔ k hk).ne'
    have h2 := (upos k (hkp k hk) C hC).ne'
    have h3 := hu.ne'
    rw [hF]
    generalize (C ^ 2 - 4) ^ (1 / 2 - p) = N at hN ⊢
    have h5 := hN.ne'
    field_simp
    ring

/-! ### The pair kernel and the pair test -/

/-- **The cosine sum** `cosh L_0 + 2 ∑_{k=1}^m c_k cosh(L_k) cos(kθ) ≥ 0`, `L_k = log (g_{p,k}(C) / g_{p,k}(D))`, for real `p ≥ m` and
`C, D ≥ 2`. -/
theorem rexp_kernel {p : ℝ} (hp : 1 ≤ p) {m : ℕ} (hm : (m : ℝ) ≤ p) {C D : ℝ} (hC : 2 ≤ C) (hD : 2 ≤ D) {w : ℂ}
    (hw : Complex.normSq w = 1) :
    0 ≤ ∑ k ∈ range (m + 1), wt m w k * Real.cosh (Real.log (rexpG p k C) - Real.log (rexpG p k D)) := by
  have h1 : ∀ C D : ℝ, 2 < D → D ≤ C →
      0 ≤ ∑ k ∈ range (m + 1), wt m w k * Real.cosh (Real.log (rexpG p k C) - Real.log (rexpG p k D)) :=
    fun C D hD hDC => (rexp_cone_log_of_cone hm (rexp_cone hp m hm) hD hDC).cosh_sum_nonneg (wt m w)
      fun j hj => kernel_sum_nonneg m j hj hw
  have h2 : ∀ C D : ℝ, 2 < C → 2 < D →
      0 ≤ ∑ k ∈ range (m + 1), wt m w k * Real.cosh (Real.log (rexpG p k C) - Real.log (rexpG p k D)) := by
    intro C D hC hD
    rcases le_total D C with h | h
    · exact h1 C D hD h
    · refine (h1 D C hC h).trans_eq (Finset.sum_congr rfl fun k _ => ?_)
      rw [← Real.cosh_neg, neg_sub]
  -- the values at `2` by continuity
  have h3 : ∀ k ∈ range (m + 1), ∀ C : ℝ, 2 ≤ C →
      Tendsto (fun ε : ℝ => Real.log (rexpG p k (C + ε))) (𝓝[>] 0) (𝓝 (Real.log (rexpG p k C))) := by
    intro k hk C hC
    have hk' : (k : ℝ) ≤ m := Nat.cast_le.2 (by have := Finset.mem_range.1 hk; omega)
    have h4 : ContinuousAt (fun ε : ℝ => Real.log (rexpG p k (C + ε))) 0 := by
      refine ContinuousAt.log ((rexp_continuous_C (by linarith) k).comp (continuous_const.add continuous_id)).continuousAt ?_
      show rexpG p k (C + 0) ≠ 0
      rw [add_zero]
      exact (rexp_pos hp (by linarith) hC).ne'
    have h5 := h4.tendsto
    rw [add_zero] at h5
    exact h5.mono_left nhdsWithin_le_nhds
  refine ge_of_tendsto (tendsto_finsetSum (range (m + 1)) fun k hk =>
    ((Real.continuous_cosh.tendsto _).comp ((h3 k hk C hC).sub (h3 k hk D hD))).const_mul (wt m w k)) ?_
  filter_upwards [self_mem_nhdsWithin] with ε hε
  have hε' : 0 < ε := hε
  exact h2 (C + ε) (D + ε) (by linarith) (by linarith)

/-- `cosh x < cosh y` if `|x| < |y|`. -/
theorem rexp_cosh_lt {x y : ℝ} (h : |x| < |y|) : Real.cosh x < Real.cosh y := by
  rw [← Real.cosh_abs x, ← Real.cosh_abs y, Real.cosh_eq, Real.cosh_eq, Real.exp_neg, Real.exp_neg]
  have h1 : 1 ≤ Real.exp |x| := Real.one_le_exp (abs_nonneg x)
  have h2 : Real.exp |x| < Real.exp |y| := Real.exp_lt_exp.2 h
  generalize Real.exp |x| = u at h1 h2 ⊢
  generalize Real.exp |y| = v at h2 ⊢
  have hu : 0 < u := by linarith
  have hv : 0 < v := by linarith
  have h3 : v + v⁻¹ - (u + u⁻¹) = (v - u) * (u * v - 1) / (u * v) := by
    field_simp
    ring
  have h4 : 0 < (v - u) * (u * v - 1) / (u * v) := div_pos (mul_pos (by linarith) (by nlinarith)) (mul_pos hu hv)
  linarith

/-- `|log (C(r) / C(s))| < |log (r / s)|` for `H > -1`, `r ≠ s`. -/
theorem rexp_log_cc {H : ℝ} (hH : -1 < H) {r s : ℝ} (hr : 0 < r) (hs : 0 < s) (hrs : r ≠ s) :
    |Real.log (cc H r) - Real.log (cc H s)| < |Real.log r - Real.log s| := by
  have main : ∀ r s : ℝ, 0 < s → s < r → |Real.log (cc H r) - Real.log (cc H s)| < |Real.log r - Real.log s| := by
    intro r s hs hsr
    have hr : 0 < r := hs.trans hsr
    have hCr : 0 < cc H r := div_pos (by nlinarith [sq_nonneg r]) hr
    have hCs : 0 < cc H s := div_pos (by nlinarith [sq_nonneg s]) hs
    have h0 := Real.log_lt_log hs hsr
    have e1 := mul_cc H hr
    have e2 := mul_cc H hs
    have h1 : cc H s * s < cc H r * r := by nlinarith
    have h2 : cc H r * s < cc H s * r := by
      have h3 : 0 < r * s * (cc H s * r - cc H r * s) := by
        have h4 : r * s * (cc H s * r - cc H r * s) = (H + 1) * ((r - s) * (r + s)) := by
          linear_combination r ^ 2 * e2 - s ^ 2 * e1
        rw [h4]
        exact mul_pos (by linarith) (mul_pos (by linarith) (by linarith))
      linarith [(mul_pos_iff_of_pos_left (mul_pos hr hs)).1 h3]
    have h3 := Real.log_lt_log (mul_pos hCs hs) h1
    have h4 := Real.log_lt_log (mul_pos hCr hs) h2
    rw [Real.log_mul hCs.ne' hs.ne', Real.log_mul hCr.ne' hr.ne'] at h3
    rw [Real.log_mul hCr.ne' hs.ne', Real.log_mul hCs.ne' hr.ne'] at h4
    rw [abs_of_pos (sub_pos.2 h0), abs_lt]
    constructor <;> linarith
  rcases lt_or_gt_of_ne hrs with h | h
  · rw [abs_sub_comm, abs_sub_comm (Real.log r)]
    exact main s r hr h
  · exact main r s hs h

/-- **The pair test for the real exponent `p ≥ n - 1`.** -/
theorem rexp_pairV_pos {n : ℕ} (hn : 2 ≤ n) {p : ℝ} (hp : (n : ℝ) - 1 ≤ p) {H : ℝ} (hH : -1 < H) {r s : ℝ} (hr : 0 < r)
    (hs : 0 < s) (hrs : r ≠ s) (hCr : 2 ≤ cc H r) (hCs : 2 ≤ cc H s) (θ : ℝ) :
    0 < pairV n (fun r => r ^ p) (fun k r => r ^ p * rexpG p k (cc H r)) r s θ := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have hm1 : (1 : ℝ) ≤ m := by exact_mod_cast (by omega : 1 ≤ m)
  have hm : (m : ℝ) ≤ p := by push_cast at hp; linarith
  have hp1 : 1 ≤ p := hm1.trans hm
  have hw : Complex.normSq (Complex.exp (θ * Complex.I)) = 1 := by
    rw [Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow]
  have hre : ∀ k : ℕ, (Complex.exp (θ * Complex.I) ^ k).re = Real.cos (k * θ) := by
    intro k
    rw [← Complex.exp_natCast_mul, show (k : ℂ) * (θ * Complex.I) = ((k * θ : ℝ) : ℂ) * Complex.I by push_cast; ring,
      Complex.exp_ofReal_mul_I_re]
  have hrp := Real.rpow_pos_of_pos hr p
  have hsp := Real.rpow_pos_of_pos hs p
  have h1 := rexp_kernel hp1 hm hCr hCs hw
  rw [Finset.sum_range_succ', wt_zero, one_mul] at h1
  -- the constant term
  have h2 : (r ^ p / s ^ p + s ^ p / r ^ p) / 2 = Real.cosh (p * (Real.log r - Real.log s)) := by
    rw [Real.cosh_eq, show -(p * (Real.log r - Real.log s)) = Real.log s * p - Real.log r * p by ring,
      show p * (Real.log r - Real.log s) = Real.log r * p - Real.log s * p by ring, Real.exp_sub, Real.exp_sub,
      ← Real.rpow_def_of_pos hr, ← Real.rpow_def_of_pos hs]
  have h3 : Real.cosh (Real.log (rexpG p (0 : ℕ) (cc H r)) - Real.log (rexpG p (0 : ℕ) (cc H s))) <
      Real.cosh (p * (Real.log r - Real.log s)) := by
    have hp0 : 0 < p := by linarith
    refine rexp_cosh_lt ?_
    rw [abs_mul, abs_of_pos hp0]
    refine lt_of_le_of_lt ?_ (mul_lt_mul_of_pos_left (rexp_log_cc hH hr hs hrs) hp0)
    rcases le_total (cc H s) (cc H r) with h | h
    · refine (rexp_log_zero hp1 hCs h).trans (mul_le_mul_of_nonneg_left (le_abs_self _) hp0.le)
    · rw [abs_sub_comm, abs_sub_comm (Real.log (cc H r))]
      exact (rexp_log_zero hp1 hCr h).trans (mul_le_mul_of_nonneg_left (le_abs_self _) hp0.le)
  unfold pairV
  rw [Nat.add_sub_cancel, criterion_sum_Icc]
  have h4 : 2 * ∑ k ∈ range m, (1 - ((k + 1 : ℕ) : ℝ) / ((m + 1 : ℕ) : ℝ)) * Real.cosh (Real.log
      ((r ^ p * rexpG p (k + 1 : ℕ) (cc H r) / r ^ p) / (s ^ p * rexpG p (k + 1 : ℕ) (cc H s) / s ^ p))) *
        Real.cos ((k + 1 : ℕ) * θ) =
      ∑ k ∈ range m, wt m (Complex.exp (θ * Complex.I)) (k + 1) *
        Real.cosh (Real.log (rexpG p (k + 1 : ℕ) (cc H r)) - Real.log (rexpG p (k + 1 : ℕ) (cc H s))) := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun k hk => ?_
    have hk' : ((k + 1 : ℕ) : ℝ) ≤ m := Nat.cast_le.2 (by have := Finset.mem_range.1 hk; omega)
    have h5 := rexp_pos hp1 (k := k + 1) (by linarith) hCr
    have h6 := rexp_pos hp1 (k := k + 1) (by linarith) hCs
    rw [wt_succ, hre, mul_div_cancel_left₀ _ hrp.ne', mul_div_cancel_left₀ _ hsp.ne', Real.log_div h5.ne' h6.ne']
    push_cast
    ring
  show 0 < (r ^ p / s ^ p + s ^ p / r ^ p) / 2 + _
  rw [h4, h2]
  linarith

/-! ### The Fourier coefficients -/

theorem rexp_exp_sub (z : ℂ) (k : ℕ) : Complex.exp (z - k * (2 * Real.pi * Complex.I)) = Complex.exp z := by
  rw [Complex.exp_sub, Complex.exp_nat_mul_two_pi_mul_I, div_one]

/-- Shift of a periodic function. -/
theorem rexp_shift {f : ℝ → ℂ} (hf : Continuous f) (hper : ∀ t, f (t + 2 * Real.pi) = f t) (a : ℝ) :
    ∫ t in (0 : ℝ)..(2 * Real.pi), f (t - a) = ∫ t in (0 : ℝ)..(2 * Real.pi), f t := by
  have hi : ∀ u v : ℝ, IntervalIntegrable f MeasureTheory.volume u v := fun u v => hf.intervalIntegrable u v
  have h1 : ∫ t in (0 - a)..0, f t = ∫ t in (2 * Real.pi - a)..(2 * Real.pi), f t := by
    have h := intervalIntegral.integral_comp_add_right (a := 0 - a) (b := 0) f (2 * Real.pi)
    simp only [hper] at h
    rw [h]
    congr 1 <;> ring
  rw [intervalIntegral.integral_comp_sub_right f a,
    ← intervalIntegral.integral_add_adjacent_intervals (hi (0 - a) 0) (hi 0 (2 * Real.pi - a)), h1, add_comm,
    intervalIntegral.integral_add_adjacent_intervals (hi _ _) (hi _ _)]

theorem rexp_sin_integral (p C : ℝ) (k : ℕ) :
    ∫ t in (0 : ℝ)..(2 * Real.pi), (C + 2 * Real.cos t) ^ p * Real.sin (k * t) = 0 := by
  have h := intervalIntegral.integral_comp_sub_left (a := 0) (b := 2 * Real.pi)
    (fun t : ℝ => (C + 2 * Real.cos t) ^ p * Real.sin (k * t)) (2 * Real.pi)
  have h1 : ∀ t : ℝ, (C + 2 * Real.cos (2 * Real.pi - t)) ^ p * Real.sin (k * (2 * Real.pi - t)) =
      -((C + 2 * Real.cos t) ^ p * Real.sin (k * t)) := by
    intro t
    have h2 : Real.sin (k * (2 * Real.pi - t)) = -Real.sin (k * t) := by
      rw [mul_sub]
      exact Real.sin_nat_mul_two_pi_sub (k * t) k
    rw [Real.cos_two_pi_sub, h2, mul_neg]
  simp only [h1] at h
  rw [intervalIntegral.integral_neg, sub_self, sub_zero] at h
  linarith

theorem rexp_exp_eq (k : ℕ) (t : ℝ) :
    Complex.exp (-(k * t) * Complex.I) = (Real.cos (k * t) : ℂ) - (Real.sin (k * t) : ℂ) * Complex.I := by
  rw [show (-((k : ℂ) * (t : ℂ)) * Complex.I) = ((-(k * t) : ℝ) : ℂ) * Complex.I by push_cast; ring, Complex.exp_mul_I,
    ← Complex.ofReal_cos, ← Complex.ofReal_sin, Real.cos_neg, Real.sin_neg]
  push_cast
  ring

/-- The Fourier coefficients of `(C + 2 cos t)^p`. -/
theorem rexp_exp_integral {p C : ℝ} (h : 2 < C ∨ 0 ≤ p) (k : ℕ) :
    ∫ t in (0 : ℝ)..(2 * Real.pi), (((C + 2 * Real.cos t) ^ p : ℝ) : ℂ) * Complex.exp (-(k * t) * Complex.I) =
      (rexpG p k C : ℂ) := by
  have h1 : ∀ t : ℝ, (((C + 2 * Real.cos t) ^ p : ℝ) : ℂ) * Complex.exp (-(k * t) * Complex.I) =
      (((C + 2 * Real.cos t) ^ p * Real.cos (k * t) : ℝ) : ℂ) -
        (((C + 2 * Real.cos t) ^ p * Real.sin (k * t) : ℝ) : ℂ) * Complex.I := by
    intro t
    rw [rexp_exp_eq]
    push_cast
    ring
  have hc : Continuous fun t : ℝ => (C + 2 * Real.cos t) ^ p * Real.sin (k * t) :=
    (rexp_continuous_base h).mul (Real.continuous_sin.comp (continuous_const.mul continuous_id))
  have i1 : IntervalIntegrable (fun t : ℝ => (((C + 2 * Real.cos t) ^ p * Real.cos (k * t) : ℝ) : ℂ))
      MeasureTheory.volume 0 (2 * Real.pi) := (Complex.continuous_ofReal.comp (rexp_continuous h k)).intervalIntegrable _ _
  have i2 : IntervalIntegrable (fun t : ℝ => (((C + 2 * Real.cos t) ^ p * Real.sin (k * t) : ℝ) : ℂ) * Complex.I)
      MeasureTheory.volume 0 (2 * Real.pi) :=
    ((Complex.continuous_ofReal.comp hc).mul continuous_const).intervalIntegrable _ _
  simp only [h1]
  rw [intervalIntegral.integral_sub i1 i2, intervalIntegral.integral_mul_const, intervalIntegral.integral_ofReal,
    intervalIntegral.integral_ofReal, rexp_sin_integral, Complex.ofReal_zero, zero_mul, sub_zero]
  rfl

/-- The exponentials of the orders `k ≥ 1` have the integral `0`. -/
theorem rexp_exp_integral_zero {k : ℕ} (hk : 1 ≤ k) :
    ∫ t in (0 : ℝ)..(2 * Real.pi), Complex.exp (-(k * t) * Complex.I) = 0 := by
  have h := rexp_exp_integral (p := 0) (C := 3) (Or.inr le_rfl) k
  have h1 := rexp_B 0 (C := 3) (by norm_num) (rexp_sin_nat k)
  rw [zero_mul] at h1
  have h2 : rexpG 0 k 3 = 0 := (mul_eq_zero.1 h1).resolve_left (Nat.cast_ne_zero.2 (by omega))
  rw [h2] at h
  simpa using h

/-- The contribution of one point `x` to the coefficient of order `k ≥ 1`. -/
theorem rexp_point_integral {p H : ℝ} (hp : 0 < p) {x : ℂ} (hx : x ≠ 0 → 2 ≤ cc H ‖x‖) {k : ℕ} (hk : 1 ≤ k) :
    ∫ t in (0 : ℝ)..(2 * Real.pi), (((H + Complex.normSq (Complex.exp (t * Complex.I) - x)) ^ p : ℝ) : ℂ) *
      Complex.exp (-(k * t) * Complex.I) =
      (-1) ^ k * conj (((‖x‖ ^ p * rexpG p k (cc H ‖x‖) : ℝ) : ℂ) * dir x ^ k) := by
  rcases eq_or_ne x 0 with rfl | hx0
  · have h1 : ∀ t : ℝ, Complex.normSq (Complex.exp (t * Complex.I) - 0) = 1 := by
      intro t
      rw [sub_zero, Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow]
    simp only [h1]
    rw [intervalIntegral.integral_const_mul, rexp_exp_integral_zero hk, norm_zero, Real.zero_rpow hp.ne']
    simp
  have hC := hx hx0
  have hr : 0 < ‖x‖ := norm_pos_iff.2 hx0
  obtain ⟨φ, hφ⟩ : ∃ φ : ℝ, dir x = Complex.exp (φ * Complex.I) := by
    refine ⟨x.arg, ?_⟩
    have h := Complex.norm_mul_exp_arg_mul_I x
    unfold dir
    rw [div_eq_iff (Complex.ofReal_ne_zero.2 hr.ne'), mul_comm]
    exact h.symm
  -- the identity `H + |e^{it} - x|² = r (C + 2 cos (t - φ - π))`
  have h1 : ∀ t : ℝ, H + Complex.normSq (Complex.exp (t * Complex.I) - x) =
      ‖x‖ * (cc H ‖x‖ + 2 * Real.cos (t - (φ + Real.pi))) := by
    intro t
    have hxe : x = ‖x‖ * Complex.exp (φ * Complex.I) := by rw [← hφ, norm_mul_dir]
    have h2 : Complex.normSq (Complex.exp (t * Complex.I) - x) = 1 + ‖x‖ ^ 2 - 2 * ‖x‖ * Real.cos (t - φ) := by
      have h3 : (Complex.exp (t * Complex.I) - x).re = Real.cos t - ‖x‖ * Real.cos φ := by
        conv_lhs => rw [hxe]
        rw [Complex.sub_re, Complex.exp_ofReal_mul_I_re, Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re]
      have h4 : (Complex.exp (t * Complex.I) - x).im = Real.sin t - ‖x‖ * Real.sin φ := by
        conv_lhs => rw [hxe]
        rw [Complex.sub_im, Complex.exp_ofReal_mul_I_im, Complex.im_ofReal_mul, Complex.exp_ofReal_mul_I_im]
      rw [Complex.normSq_apply, h3, h4, Real.cos_sub]
      linear_combination Real.sin_sq_add_cos_sq t + ‖x‖ ^ 2 * Real.sin_sq_add_cos_sq φ
    rw [h2, ← sub_sub, Real.cos_sub_pi]
    linear_combination -mul_cc H hr
  have h2 : ∀ t : ℝ, (((H + Complex.normSq (Complex.exp (t * Complex.I) - x)) ^ p : ℝ) : ℂ) *
      Complex.exp (-(k * t) * Complex.I) =
      (((‖x‖ ^ p : ℝ) : ℂ) * Complex.exp (-(k * (φ + Real.pi)) * Complex.I)) *
        ((((cc H ‖x‖ + 2 * Real.cos (t - (φ + Real.pi))) ^ p : ℝ) : ℂ) *
          Complex.exp (-(k * ((t - (φ + Real.pi) : ℝ) : ℂ)) * Complex.I)) := by
    intro t
    have h3 : Complex.exp (-(k * t) * Complex.I) = Complex.exp (-(k * (φ + Real.pi)) * Complex.I) *
        Complex.exp (-(k * ((t - (φ + Real.pi) : ℝ) : ℂ)) * Complex.I) := by
      rw [← Complex.exp_add]
      congr 1
      push_cast
      ring
    rw [h1, Real.mul_rpow hr.le (rexp_base_nonneg hC _), h3]
    push_cast
    ring
  have h4 : Complex.exp (-(k * (φ + Real.pi)) * Complex.I) = (-1) ^ k * conj (dir x) ^ k := by
    rw [hφ, ← Complex.exp_conj, map_mul, Complex.conj_ofReal, Complex.conj_I, ← Complex.exp_natCast_mul,
      ← Complex.exp_pi_mul_I, ← Complex.exp_natCast_mul, ← Complex.exp_add]
    -- `e^{-iπk} = e^{iπk}`
    rw [show (-((k : ℂ) * (φ + Real.pi)) * Complex.I) =
      (k : ℂ) * (Real.pi * Complex.I) + (k : ℂ) * ((φ : ℂ) * -Complex.I) - (k : ℂ) * (2 * Real.pi * Complex.I) by ring]
    exact rexp_exp_sub _ k
  have hf : Continuous fun s : ℝ => (((cc H ‖x‖ + 2 * Real.cos s) ^ p : ℝ) : ℂ) *
      Complex.exp (-(k * (s : ℂ)) * Complex.I) :=
    (Complex.continuous_ofReal.comp (rexp_continuous_base (Or.inr hp.le))).mul
      (Complex.continuous_exp.comp (((continuous_const.mul Complex.continuous_ofReal).neg).mul continuous_const))
  have hper : ∀ s : ℝ, (((cc H ‖x‖ + 2 * Real.cos (s + 2 * Real.pi)) ^ p : ℝ) : ℂ) *
      Complex.exp (-(k * ((s + 2 * Real.pi : ℝ) : ℂ)) * Complex.I) = (((cc H ‖x‖ + 2 * Real.cos s) ^ p : ℝ) : ℂ) *
        Complex.exp (-(k * (s : ℂ)) * Complex.I) := by
    intro s
    rw [Real.cos_add_two_pi]
    congr 1
    rw [show (-((k : ℂ) * ((s + 2 * Real.pi : ℝ) : ℂ)) * Complex.I) =
      -((k : ℂ) * (s : ℂ)) * Complex.I - (k : ℂ) * (2 * Real.pi * Complex.I) by push_cast; ring]
    exact rexp_exp_sub _ k
  simp only [h2]
  rw [intervalIntegral.integral_const_mul, rexp_shift hf hper, rexp_exp_integral (Or.inr hp.le), h4, map_mul,
    Complex.conj_ofReal, map_pow]
  push_cast
  ring

/-! ### The theorems -/

/-- The sum with a real exponent `p`. -/
noncomputable def potentialR (n : ℕ) (p H : ℝ) (x : Fin n → ℂ) (z : ℂ) : ℝ := ∑ j, (H + Complex.normSq (z - x j)) ^ p

/-- `2π` times the Fourier coefficient of order `k` of `t ↦ potentialR n p H x (e^{it})`. -/
noncomputable def fourierR (n : ℕ) (p H : ℝ) (x : Fin n → ℂ) (k : ℕ) : ℂ :=
  ∫ t in (0:ℝ)..(2*Real.pi), ((potentialR n p H x (Complex.exp (t * Complex.I)) : ℝ) : ℂ) * Complex.exp (-(k * t) * Complex.I)

/-- The Fourier coefficients of the sum. -/
theorem rexp_fourierR {n : ℕ} {p H : ℝ} (hp : 0 < p) {x : Fin n → ℂ} (hx : ∀ j, x j ≠ 0 → 2 ≤ cc H ‖x j‖) {k : ℕ}
    (hk : 1 ≤ k) :
    fourierR n p H x k = (-1) ^ k * conj (∑ j, ((‖x j‖ ^ p * rexpG p k (cc H ‖x j‖) : ℝ) : ℂ) * dir (x j) ^ k) := by
  have h1 : ∀ t : ℝ, ((potentialR n p H x (Complex.exp (t * Complex.I)) : ℝ) : ℂ) * Complex.exp (-(k * t) * Complex.I) =
      ∑ j, (((H + Complex.normSq (Complex.exp (t * Complex.I) - x j)) ^ p : ℝ) : ℂ) *
        Complex.exp (-(k * t) * Complex.I) := by
    intro t
    unfold potentialR
    rw [Complex.ofReal_sum, Finset.sum_mul]
  have hc : ∀ j, Continuous fun t : ℝ => (((H + Complex.normSq (Complex.exp (t * Complex.I) - x j)) ^ p : ℝ) : ℂ) *
      Complex.exp (-(k * t) * Complex.I) := by
    intro j
    refine (Complex.continuous_ofReal.comp ((continuous_const.add (Complex.continuous_normSq.comp
      ((Complex.continuous_exp.comp (Complex.continuous_ofReal.mul continuous_const)).sub continuous_const))).rpow_const
        fun _ => Or.inr hp.le)).mul
      (Complex.continuous_exp.comp (((continuous_const.mul Complex.continuous_ofReal).neg).mul continuous_const))
  unfold fourierR
  simp only [h1]
  rw [intervalIntegral.integral_finsetSum fun j _ => (hc j).intervalIntegrable _ _, map_sum, Finset.mul_sum]
  exact Finset.sum_congr rfl fun j _ => rexp_point_integral hp (hx j) hk

/-- Admissible points satisfy `C(|x|) ≥ 2`. -/
theorem rexp_two_le_cc {H : ℝ} {x : ℂ} (h : ∀ z : ℂ, Complex.normSq z = 1 → 0 ≤ H + Complex.normSq (z - x)) (hx : x ≠ 0) :
    2 ≤ cc H ‖x‖ := by
  have hr : 0 < ‖x‖ := norm_pos_iff.2 hx
  have h1 : Complex.normSq (dir x) = 1 := by
    have h2 := dir_mul_conj hx
    rw [Complex.mul_conj] at h2
    exact_mod_cast h2
  have h2 : Complex.normSq (dir x - x) = (1 - ‖x‖) ^ 2 := by
    have h3 : dir x - x = ((1 - ‖x‖ : ℝ) : ℂ) * dir x := by
      push_cast
      linear_combination norm_mul_dir x
    rw [h3, Complex.normSq_mul, h1, Complex.normSq_ofReal]
    ring
  have h3 := h (dir x) h1
  rw [h2] at h3
  unfold cc
  rw [le_div_iff₀ hr]
  nlinarith

/-- For a regular polygon the sum over the points is a multiple of the power sum. -/
theorem rexp_regular_sum {n : ℕ} (hn : 1 ≤ n) {x : Fin n → ℂ} (hx : IsRegularPolygon x) (p H : ℝ) (k : ℕ) :
    ∃ r : ℝ, 0 < r ∧ (∀ j, ‖x j‖ = r) ∧ ∑ j, ((‖x j‖ ^ p * rexpG p k (cc H ‖x j‖) : ℝ) : ℂ) * dir (x j) ^ k =
      ((r ^ p * rexpG p k (cc H r) : ℝ) : ℂ) * ((r : ℂ)⁻¹ ^ k * ∑ j, x j ^ k) := by
  obtain ⟨-, a, ha, hxa⟩ := hx
  have hr : ∀ i j, ‖x i‖ = ‖x j‖ := fun i j =>
    (pow_left_inj₀ (norm_nonneg _) (norm_nonneg _) (by omega : n ≠ 0)).1
      (by rw [← norm_pow, ← norm_pow, hxa, hxa])
  have i₀ : Fin n := ⟨0, by omega⟩
  have h0 : x i₀ ≠ 0 := by
    intro h
    apply ha
    rw [← hxa i₀, h, zero_pow (by omega)]
  refine ⟨‖x i₀‖, norm_pos_iff.2 h0, fun j => hr j i₀, ?_⟩
  rw [Finset.mul_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [hr j i₀, dir, hr j i₀, div_eq_inv_mul, mul_pow]

/-- **Theorem 7.4 of the paper for real exponents**: for real `p ≥ n - 1`, `H > -1` and admissible points the Fourier coefficients of
the orders `1, …, n - 1` of `z ↦ ∑_j (H + |z - x_j|²)^p` on the unit circle vanish exactly for the regular `n`-gons. -/
theorem realExponent_iff {n : ℕ} (hn : 2 ≤ n) {p : ℝ} (hp : (n:ℝ) - 1 ≤ p) {H : ℝ} (hH : -1 < H) {x : Fin n → ℂ} (hx : x ≠ 0)
    (hadm : ∀ j, ∀ z : ℂ, Complex.normSq z = 1 → 0 ≤ H + Complex.normSq (z - x j)) :
    (∀ k : ℕ, 1 ≤ k → k ≤ n - 1 → fourierR n p H x k = 0) ↔ IsRegularPolygon x := by
  have hn' : (2 : ℝ) ≤ n := by exact_mod_cast hn
  have hp1 : 1 ≤ p := by linarith
  have hp0 : 0 < p := by linarith
  have hcc : ∀ j, x j ≠ 0 → 2 ≤ cc H ‖x j‖ := fun j hj => rexp_two_le_cc (hadm j) hj
  constructor
  · intro h
    refine regular_of_pair_test hn (A := {r | 0 < r ∧ 2 ≤ cc H r}) (fun r hr => hr.1) (fun r => r ^ p)
      (fun k r => r ^ p * rexpG p k (cc H r)) (fun r hr => Real.rpow_pos_of_pos hr.1 p) (fun k _ hk2 r hr => ?_)
      (fun k _ _ => ?_) (fun r hr s hs hrs θ => rexp_pairV_pos hn hp hH hr.1 hs.1 hrs hr.2 hs.2 θ) hx (fun j => ?_)
      (fun k hk1 hk2 => ?_)
    · have h1 : (k : ℝ) + 1 ≤ n := by exact_mod_cast (by omega : k + 1 ≤ n)
      exact mul_pos (Real.rpow_pos_of_pos hr.1 p) (rexp_pos hp1 (by linarith) hr.2)
    · show (0 : ℝ) ^ p * _ = 0
      rw [Real.zero_rpow hp0.ne', zero_mul]
    · rcases eq_or_ne (x j) 0 with h0 | h0
      · exact Or.inl h0
      · exact Or.inr ⟨norm_pos_iff.2 h0, hcc j h0⟩
    · have h1 := h k hk1 hk2
      rw [rexp_fourierR hp0 hcc hk1] at h1
      have h2 := (mul_eq_zero.1 h1).resolve_left (pow_ne_zero _ (neg_ne_zero.2 one_ne_zero))
      exact (map_eq_zero _).1 h2
  · intro hreg k hk1 hk2
    obtain ⟨r, -, -, hs⟩ := rexp_regular_sum (by omega) hreg p H k
    rw [rexp_fourierR hp0 hcc hk1, hs, hreg.psum_eq_zero hk1 (by omega), mul_zero, mul_zero, map_zero, mul_zero]

/-- **The sum is not constant** for real `p > n - 1`, `H > -1` and admissible points, not all `0`. -/
theorem rexp_not_const {n : ℕ} (hn : 2 ≤ n) {p : ℝ} (hp : (n:ℝ) - 1 < p) {H : ℝ} (hH : -1 < H) {x : Fin n → ℂ} (hx : x ≠ 0)
    (hadm : ∀ j, ∀ z : ℂ, Complex.normSq z = 1 → 0 ≤ H + Complex.normSq (z - x j)) :
    ¬ ∃ c : ℝ, ∀ z : ℂ, Complex.normSq z = 1 → potentialR n p H x z = c := by
  rintro ⟨c, hc⟩
  have hn' : (2 : ℝ) ≤ n := by exact_mod_cast hn
  have hp1 : 1 ≤ p := by linarith
  have hp0 : 0 < p := by linarith
  have hcc : ∀ j, x j ≠ 0 → 2 ≤ cc H ‖x j‖ := fun j hj => rexp_two_le_cc (hadm j) hj
  -- all coefficients of the orders `k ≥ 1` vanish
  have h0 : ∀ k : ℕ, 1 ≤ k → fourierR n p H x k = 0 := by
    intro k hk
    have h1 : ∀ t : ℝ, potentialR n p H x (Complex.exp (t * Complex.I)) = c := fun t =>
      hc _ (by rw [Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow])
    unfold fourierR
    simp only [h1]
    rw [intervalIntegral.integral_const_mul, rexp_exp_integral_zero hk, mul_zero]
  have hreg := (realExponent_iff hn hp.le hH hx hadm).1 fun k hk _ => h0 k hk
  -- the coefficient of order `n` of a regular `n`-gon does not vanish
  obtain ⟨r, hr, hrx, hs⟩ := rexp_regular_sum (by omega) hreg p H n
  obtain ⟨-, a, ha, hxa⟩ := hreg
  have h1 := h0 n (by omega)
  rw [rexp_fourierR hp0 hcc (by omega), hs] at h1
  have h2 := (map_eq_zero _).1 ((mul_eq_zero.1 h1).resolve_left (pow_ne_zero _ (neg_ne_zero.2 one_ne_zero)))
  have h3 : 2 ≤ cc H r := by
    have i₀ : Fin n := ⟨0, by omega⟩
    have h4 := hcc i₀ (norm_pos_iff.1 (by rw [hrx i₀]; exact hr))
    rwa [hrx i₀] at h4
  have h4 : 0 < r ^ p * rexpG p n (cc H r) := mul_pos (Real.rpow_pos_of_pos hr p) (rexp_pos hp1 hp h3)
  have h5 : ∑ j, x j ^ n = n * a := by
    rw [Finset.sum_congr rfl fun j _ => hxa j, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  rw [h5] at h2
  exact mul_ne_zero (Complex.ofReal_ne_zero.2 h4.ne') (mul_ne_zero (pow_ne_zero _ (inv_ne_zero
    (Complex.ofReal_ne_zero.2 hr.ne'))) (mul_ne_zero (Nat.cast_ne_zero.2 (by omega)) ha)) h2

/-- **Theorem 1.1 of the paper, second statement, for real exponents**: for real `p > n - 1`, `H ≥ 0` and `x ≠ 0` the sum
`∑_j (H + |z - x_j|²)^p` is not constant on the unit circle. -/
theorem not_const_of_real_exponent {n : ℕ} (hn : 2 ≤ n) {p : ℝ} (hp : (n:ℝ) - 1 < p) {H : ℝ} (hH : 0 ≤ H) {x : Fin n → ℂ}
    (hx : x ≠ 0) : ¬ ∃ c : ℝ, ∀ z : ℂ, Complex.normSq z = 1 → potentialR n p H x z = c :=
  rexp_not_const hn hp (by linarith) hx fun _ _ _ => add_nonneg hH (Complex.normSq_nonneg _)

end NR
