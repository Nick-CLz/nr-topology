module

public import NRConjecture.Cone
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Series
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

@[expose] public section

/-!
# Chords of curves of constant speed in the hyperbolic plane (Lemma 8.7 of the paper)
-/

open Finset

namespace NR

/-! ### A monotonicity principle -/

/-- A function whose derivative is nonnegative to the right of `s` is at least `f s` there. -/
theorem chord_le_of_hasDerivAt_nonneg {f f' : ℝ → ℝ} {s t : ℝ} (hf : ∀ y, HasDerivAt f (f' y) y)
    (h : ∀ y, s ≤ y → 0 ≤ f' y) (ht : s ≤ t) : f s ≤ f t := by
  have hm : MonotoneOn f (Set.Ici s) := by
    apply monotoneOn_of_deriv_nonneg (convex_Ici s)
    · exact fun y _ => (hf y).continuousAt.continuousWithinAt
    · exact fun y _ => (hf y).differentiableAt.differentiableWithinAt
    · intro y hy
      rw [interior_Ici] at hy
      rw [(hf y).deriv]
      exact h y (le_of_lt hy)
  exact hm (Set.mem_Ici.2 le_rfl) (Set.mem_Ici.2 ht) ht

/-! ### The comparison for the moving frame -/

/-- The linear system `a' = v b`, `b' = v a - ϰ c`, `c' = ϰ b` with `κ v ≤ ϰ ≤ v`, started at
`(1, 0, 0)`: bounds for `a`.  Here `ψ'' = 1 + δ² ψ`, `ψ = ψ' = 0` at `s`, `δ² = v² (1 - κ²)`. -/
theorem chord_frame_bounds {a b c ϰ ψ ψ₁ : ℝ → ℝ} {v κ δ s t : ℝ} (hv : 0 ≤ v)
    (ha : ∀ y, HasDerivAt a (v * b y) y)
    (hb : ∀ y, HasDerivAt b (v * a y - ϰ y * c y) y)
    (hc : ∀ y, HasDerivAt c (ϰ y * b y) y)
    (hκ : 0 ≤ κ) (h0 : ∀ y, κ * v ≤ ϰ y) (h1 : ∀ y, ϰ y ≤ v) (hapos : ∀ y, 0 < a y)
    (ha0 : a s = 1) (hb0 : b s = 0) (hc0 : c s = 0)
    (hδκ : δ ^ 2 = v ^ 2 * (1 - κ ^ 2))
    (hψ : ∀ y, HasDerivAt ψ (ψ₁ y) y) (hψ₁ : ∀ y, HasDerivAt ψ₁ (1 + δ ^ 2 * ψ y) y)
    (hψ0 : ψ s = 0) (hψ10 : ψ₁ s = 0) (ht : s ≤ t) :
    1 + v ^ 2 * (t - s) ^ 2 / 2 ≤ a t ∧ a t ≤ 1 + v ^ 2 * ψ t := by
  have hϰ : ∀ y, 0 ≤ ϰ y := fun y => (mul_nonneg hκ hv).trans (h0 y)
  -- the invariant
  have hq : ∀ y, a y ^ 2 - b y ^ 2 - c y ^ 2 = 1 := by
    have hd : ∀ y, HasDerivAt (fun y => a y ^ 2 - b y ^ 2 - c y ^ 2) 0 y := by
      intro y
      have := (((ha y).pow 2).sub ((hb y).pow 2)).sub ((hc y).pow 2)
      refine this.congr_deriv ?_
      push_cast
      ring
    intro y
    have := is_const_of_deriv_eq_zero (fun z => (hd z).differentiableAt) (fun z => (hd z).deriv) y s
    simp only [ha0, hb0, hc0] at this
    linarith
  have hac : ∀ y, |c y| ≤ a y := by
    intro y
    refine abs_le_of_sq_le_sq ?_ (hapos y).le
    nlinarith [hq y, sq_nonneg (b y)]
  -- `b` is nondecreasing
  have hbn : ∀ y, s ≤ y → 0 ≤ b y := by
    intro y hy
    have h2 := chord_le_of_hasDerivAt_nonneg hb (fun z _ => by
      have h3 : ϰ z * c z ≤ v * a z :=
        (mul_le_mul_of_nonneg_left (le_abs_self _) (hϰ z)).trans
          (mul_le_mul (h1 z) (hac z) (abs_nonneg _) hv)
      linarith) hy
    rwa [hb0] at h2
  have ha1 : ∀ y, s ≤ y → 1 ≤ a y := by
    intro y hy
    have h2 := chord_le_of_hasDerivAt_nonneg ha (fun z hz => mul_nonneg hv (hbn z hz)) hy
    rwa [ha0] at h2
  have hc1 : ∀ y, s ≤ y → c y ≤ a y - 1 := by
    intro y hy
    have h2 := chord_le_of_hasDerivAt_nonneg (f := fun z => a z - c z) (fun z => (ha z).sub (hc z))
      (fun z hz => by nlinarith [h1 z, hbn z hz]) hy
    simp only [ha0, hc0] at h2
    linarith
  have hc2 : ∀ y, s ≤ y → κ * (a y - 1) ≤ c y := by
    intro y hy
    have h2 := chord_le_of_hasDerivAt_nonneg (f := fun z => c z - κ * a z)
      (fun z => (hc z).sub ((ha z).const_mul κ))
      (fun z hz => by nlinarith [h0 z, hbn z hz]) hy
    simp only [ha0, hc0] at h2
    linarith
  have hcn : ∀ y, s ≤ y → 0 ≤ c y := fun y hy =>
    (mul_nonneg hκ (sub_nonneg.2 (ha1 y hy))).trans (hc2 y hy)
  constructor
  · -- lower bound
    have hb1 : ∀ y, s ≤ y → v * (y - s) ≤ b y := by
      intro y hy
      have hd : ∀ z, HasDerivAt (fun z => b z - v * (z - s)) (v * a z - ϰ z * c z - v) z := by
        intro z
        have h2 : HasDerivAt (fun z : ℝ => v * (z - s)) (v * 1) z :=
          ((hasDerivAt_id z).sub_const s).const_mul v
        exact ((hb z).sub h2).congr_deriv (by ring)
      have h2 := chord_le_of_hasDerivAt_nonneg hd (fun z hz => by
        have h3 : ϰ z * c z ≤ v * (a z - 1) := mul_le_mul (h1 z) (hc1 z hz) (hcn z hz) hv
        linarith) hy
      simp only [hb0, sub_self, mul_zero] at h2
      linarith
    have hd : ∀ z, HasDerivAt (fun z => a z - v ^ 2 * (z - s) ^ 2 / 2)
        (v * b z - v ^ 2 * (z - s)) z := by
      intro z
      have h2 : HasDerivAt (fun z : ℝ => v ^ 2 * (z - s) ^ 2 / 2) (v ^ 2 * (z - s)) z := by
        have h3 := ((((hasDerivAt_id z).sub_const s).pow 2).const_mul (v ^ 2)).div_const 2
        refine h3.congr_deriv ?_
        simp; ring
      exact (ha z).sub h2
    have h2 := chord_le_of_hasDerivAt_nonneg hd
      (fun z hz => by nlinarith [mul_le_mul_of_nonneg_left (hb1 z hz) hv]) ht
    simp only [ha0, sub_self] at h2
    linarith
  · -- upper bound: `D = v² ψ - (a - 1)` satisfies `D'' ≥ δ² D`
    have hE : ∀ e z : ℝ, HasDerivAt (fun z => Real.exp (e * (z - s)))
        (e * Real.exp (e * (z - s))) z := by
      intro e z
      have h2 : HasDerivAt (fun z : ℝ => e * (z - s)) (e * 1) z :=
        ((hasDerivAt_id z).sub_const s).const_mul e
      refine h2.exp.congr_deriv ?_
      ring
    have hP : ∀ y, s ≤ y → 0 ≤ (v ^ 2 * ψ₁ y - v * b y) + δ * (v ^ 2 * ψ y - (a y - 1)) := by
      intro y hy
      have hd : ∀ z, HasDerivAt (fun z => Real.exp (-δ * (z - s)) *
          ((v ^ 2 * ψ₁ z - v * b z) + δ * (v ^ 2 * ψ z - (a z - 1))))
          (Real.exp (-δ * (z - s)) * (v * (ϰ z * c z - κ ^ 2 * v * (a z - 1)))) z := by
        intro z
        refine ((hE (-δ) z).mul ((((hψ₁ z).const_mul (v ^ 2)).sub ((hb z).const_mul v)).add
          ((((hψ z).const_mul (v ^ 2)).sub ((ha z).sub_const 1)).const_mul δ))).congr_deriv ?_
        simp only [Pi.add_apply, Pi.sub_apply]
        linear_combination (Real.exp (-δ * (z - s)) * (a z - 1)) * hδκ
      have h2 := chord_le_of_hasDerivAt_nonneg hd (fun z hz => by
        refine mul_nonneg (Real.exp_pos _).le (mul_nonneg hv ?_)
        have h3 : κ * v * (κ * (a z - 1)) ≤ ϰ z * c z :=
          mul_le_mul (h0 z) (hc2 z hz) (mul_nonneg hκ (sub_nonneg.2 (ha1 z hz))) (hϰ z)
        nlinarith) hy
      simp only [ha0, hb0, hψ0, hψ10, sub_self, mul_zero, add_zero] at h2
      exact (mul_nonneg_iff_of_pos_left (Real.exp_pos _)).1 h2
    have hd : ∀ z, HasDerivAt (fun z => Real.exp (δ * (z - s)) * (v ^ 2 * ψ z - (a z - 1)))
        (Real.exp (δ * (z - s)) *
          ((v ^ 2 * ψ₁ z - v * b z) + δ * (v ^ 2 * ψ z - (a z - 1)))) z := by
      intro z
      refine ((hE δ z).mul (((hψ z).const_mul (v ^ 2)).sub ((ha z).sub_const 1))).congr_deriv ?_
      simp only [Pi.sub_apply]
      ring
    have h2 := chord_le_of_hasDerivAt_nonneg hd
      (fun z hz => mul_nonneg (Real.exp_pos _).le (hP z hz)) ht
    simp only [ha0, hψ0, sub_self, mul_zero] at h2
    have h3 := (mul_nonneg_iff_of_pos_left (Real.exp_pos _)).1 h2
    linarith

/-! ### The comparison function -/

/-- The functions `ψ = (cosh (δ τ) - 1) / δ²` (`τ²/2` for `δ = 0`), `τ = y - s`, solve `ψ'' = 1 + δ² ψ`. -/
theorem chord_exists_comparison (δ s : ℝ) : ∃ ψ ψ₁ : ℝ → ℝ, (∀ y, HasDerivAt ψ (ψ₁ y) y) ∧
    (∀ y, HasDerivAt ψ₁ (1 + δ ^ 2 * ψ y) y) ∧ ψ s = 0 ∧ ψ₁ s = 0 ∧
    ∀ y, 2 * ψ y = (y - s) ^ 2 +
      2 * ∑' i : ℕ, δ ^ (2 * i + 2) * (y - s) ^ (2 * i + 4) / ((2 * i + 4).factorial : ℝ) := by
  rcases eq_or_ne δ 0 with rfl | hδ
  · refine ⟨fun y => (y - s) ^ 2 / 2, fun y => y - s, fun y => ?_, fun y => ?_, by simp, by simp,
      fun y => ?_⟩
    · refine ((((hasDerivAt_id y).sub_const s).pow 2).div_const 2).congr_deriv ?_
      simp
    · exact ((hasDerivAt_id y).sub_const s).congr_deriv (by ring)
    · have h : ∀ i : ℕ, (0 : ℝ) ^ (2 * i + 2) * (y - s) ^ (2 * i + 4) /
          ((2 * i + 4).factorial : ℝ) = 0 := by
        intro i
        rw [zero_pow (by omega), zero_mul, zero_div]
      simp only [h, tsum_zero]
      ring
  · have hE : ∀ e z : ℝ, HasDerivAt (fun z => Real.exp (e * (z - s)))
        (e * Real.exp (e * (z - s))) z := by
      intro e z
      have h2 : HasDerivAt (fun z : ℝ => e * (z - s)) (e * 1) z :=
        ((hasDerivAt_id z).sub_const s).const_mul e
      refine h2.exp.congr_deriv ?_
      ring
    refine ⟨fun y => ((Real.exp (δ * (y - s)) + Real.exp (-δ * (y - s))) / 2 - 1) / δ ^ 2,
      fun y => (Real.exp (δ * (y - s)) - Real.exp (-δ * (y - s))) / (2 * δ),
      fun y => ?_, fun y => ?_, by simp, by simp, fun y => ?_⟩
    · refine (((((hE δ y).add (hE (-δ) y)).div_const 2).sub_const 1).div_const (δ ^ 2)).congr_deriv ?_
      field_simp
      ring
    · refine (((hE δ y).sub (hE (-δ) y)).div_const (2 * δ)).congr_deriv ?_
      field_simp
      ring
    · have h1 := Real.hasSum_cosh (δ * (y - s))
      have h2 := (hasSum_nat_add_iff' 2).2 h1
      have h3 := h2.div_const (δ ^ 2)
      have h4 : ∀ i : ℕ, δ ^ (2 * i + 2) * (y - s) ^ (2 * i + 4) / ((2 * i + 4).factorial : ℝ) =
          (δ * (y - s)) ^ (2 * (i + 2)) / ((2 * (i + 2)).factorial : ℝ) / δ ^ 2 := by
        intro i
        have e2 : 2 * (i + 2) = 2 * i + 4 := by ring
        rw [e2, mul_pow]
        field_simp
        ring
      simp only [h4]
      rw [h3.tsum_eq, Real.cosh_eq, neg_mul]
      simp only [Finset.sum_range_succ, Finset.sum_range_zero]
      norm_num [Nat.factorial]
      field_simp
      ring

/-! ### The curve `(u, 1/φ)` of constant speed `v` -/

/-- The chord estimate for a positive function `φ` with `φ'^2 ≤ φ φ''`, `|φ'| < v φ` and `φ'' ≤ (1 - κ₀) v² φ`. -/
theorem chord_of_logConvex {φ φ₁ φ₂ : ℝ → ℝ} {v κ₀ δ : ℝ} (hv : 0 < v) (h0 : ∀ t, 0 < φ t)
    (h1 : ∀ t, HasDerivAt φ (φ₁ t) t) (h2 : ∀ t, HasDerivAt φ₁ (φ₂ t) t)
    (hc : ∀ t, φ₁ t ^ 2 ≤ φ t * φ₂ t) (hqq' : ∀ t, φ₁ t ^ 2 < v ^ 2 * φ t ^ 2)
    (hκ₀ : 0 ≤ κ₀) (hb : ∀ t, φ₂ t ≤ (1 - κ₀) * v ^ 2 * φ t) (hδκ : δ ^ 2 = v ^ 2 * (1 - κ₀ ^ 2)) :
    ∃ u : ℝ → ℝ, ∀ s t,
      2 + v ^ 2 * (t - s) ^ 2 ≤ φ t / φ s + φ s / φ t + φ t * φ s * (u t - u s) ^ 2 ∧
      φ t / φ s + φ s / φ t + φ t * φ s * (u t - u s) ^ 2 ≤ 2 + v ^ 2 * (t - s) ^ 2 +
          2 * v ^ 2 * ∑' i : ℕ, δ ^ (2 * i + 2) * (t - s) ^ (2 * i + 4) / ((2 * i + 4).factorial : ℝ) := by
  have hqq : ∀ t, 0 < v ^ 2 * φ t ^ 2 - φ₁ t ^ 2 := fun t => sub_pos.2 (hqq' t)
  obtain ⟨q, hq⟩ : ∃ q : ℝ → ℝ, q = fun t => √(v ^ 2 * φ t ^ 2 - φ₁ t ^ 2) := ⟨_, rfl⟩
  have hq0 : ∀ t, 0 < q t := fun t => by rw [hq]; exact Real.sqrt_pos.2 (hqq t)
  have hq2 : ∀ t, q t ^ 2 = v ^ 2 * φ t ^ 2 - φ₁ t ^ 2 := fun t => by
    rw [hq]; exact Real.sq_sqrt (hqq t).le
  obtain ⟨κ, hκ⟩ : ∃ κ : ℝ → ℝ, κ = fun t => (v ^ 2 * φ t - φ₂ t) / q t := ⟨_, rfl⟩
  have hκq : ∀ t, φ₂ t = v ^ 2 * φ t - κ t * q t := fun t => by
    rw [hκ]; have := (hq0 t).ne'; field_simp; ring
  have hκ0 : ∀ t, 0 ≤ κ t := fun t => by
    rw [hκ]
    refine div_nonneg ?_ (hq0 t).le
    have := mul_nonneg (mul_nonneg hκ₀ (sq_nonneg v)) (h0 t).le
    linarith [hb t]
  have hqv : ∀ t, q t ≤ v * φ t := fun t => by
    by_contra hcon
    push Not at hcon
    nlinarith [hq2 t, mul_pos hv (h0 t), sq_nonneg (φ₁ t), hq0 t]
  have hκ1 : ∀ t, κ₀ * v ≤ κ t := fun t => by
    rw [hκ, le_div_iff₀ (hq0 t)]
    have h3 := mul_le_mul_of_nonneg_left (hqv t) (mul_nonneg hκ₀ hv.le)
    linarith [hb t]
  have hκv : ∀ t, κ t ≤ v := fun t => by
    have h3 : φ t * (κ t * q t) ≤ q t ^ 2 := by
      have e : φ t * (κ t * q t) = v ^ 2 * φ t ^ 2 - φ t * φ₂ t := by
        linear_combination φ t * hκq t
      rw [e, hq2 t]
      linarith [hc t]
    have h4 : φ t * κ t ≤ q t := by
      by_contra hcon
      push Not at hcon
      nlinarith [hq0 t]
    have h5 : q t ≤ v * φ t := by
      by_contra hcon
      push Not at hcon
      nlinarith [hq2 t, mul_pos hv (h0 t), sq_nonneg (φ₁ t), hq0 t]
    by_contra hcon
    push Not at hcon
    nlinarith [h0 t]
  have hcφ : Continuous φ := continuous_iff_continuousAt.2 fun t => (h1 t).continuousAt
  have hcφ₁ : Continuous φ₁ := continuous_iff_continuousAt.2 fun t => (h2 t).continuousAt
  have hcq : Continuous q := by
    rw [hq]
    exact ((continuous_const.mul (hcφ.pow 2)).sub (hcφ₁.pow 2)).sqrt
  have hcu : Continuous fun t => q t / φ t ^ 2 :=
    hcq.div (hcφ.pow 2) fun t => (pow_pos (h0 t) 2).ne'
  obtain ⟨u, hu⟩ : ∃ u : ℝ → ℝ, ∀ t, HasDerivAt u (q t / φ t ^ 2) t :=
    ⟨fun t => ∫ y in (0:ℝ)..t, q y / φ y ^ 2,
      fun t => (hcu.integral_hasStrictDerivAt 0 t).hasDerivAt⟩
  have hdq : ∀ t, HasDerivAt q (κ t * φ₁ t) t := by
    intro t
    have h3 : HasDerivAt (fun t => v ^ 2 * φ t ^ 2 - φ₁ t ^ 2)
        (v ^ 2 * (2 * φ t * φ₁ t) - 2 * φ₁ t * φ₂ t) t := by
      refine ((((h1 t).pow 2).const_mul (v ^ 2)).sub ((h2 t).pow 2)).congr_deriv ?_
      push_cast; ring
    have h4 := h3.sqrt (hqq t).ne'
    have h5 : √(v ^ 2 * φ t ^ 2 - φ₁ t ^ 2) = q t := by rw [hq]
    rw [h5] at h4
    rw [hq]
    refine h4.congr_deriv ?_
    have := (hq0 t).ne'
    rw [hκ]
    field_simp
  have key : ∀ s t, s ≤ t →
      2 + v ^ 2 * (t - s) ^ 2 ≤ φ t / φ s + φ s / φ t + φ t * φ s * (u t - u s) ^ 2 ∧
      φ t / φ s + φ s / φ t + φ t * φ s * (u t - u s) ^ 2 ≤ 2 + v ^ 2 * (t - s) ^ 2 +
          2 * v ^ 2 * ∑' i : ℕ, δ ^ (2 * i + 2) * (t - s) ^ (2 * i + 4) / ((2 * i + 4).factorial : ℝ) := by
    intro s t hst
    obtain ⟨ψ, ψ₁, hψ, hψ₁, hψ0, hψ10, hψs⟩ := chord_exists_comparison δ s
    have hS := (h0 s).ne'
    have hφ : ∀ y, φ y ≠ 0 := fun y => (h0 y).ne'
    have hv' := hv.ne'
    have e0 : 1 / φ s - φ s / φ s ^ 2 = 0 := by field_simp; ring
    have hD : ∀ y, HasDerivAt (fun y => u y - u s) (q y / φ y ^ 2) y := fun y => (hu y).sub_const _
    have hda : ∀ y, HasDerivAt
        (fun y => (φ y / φ s + φ s / φ y + φ y * φ s * (u y - u s) ^ 2) / 2)
        (v * ((φ₁ y * (1 / φ s - φ s / φ y ^ 2 + φ s * (u y - u s) ^ 2)
          + q y * (2 * φ s * (u y - u s) / φ y)) / (2 * v))) y := by
      intro y
      refine ((((h1 y).div_const (φ s)).add (((hasDerivAt_const y (φ s))).div (h1 y) (hφ y))).add
        (((h1 y).mul_const (φ s)).mul ((hD y).pow 2))).div_const 2 |>.congr_deriv ?_
      have := hφ y
      simp only [Pi.pow_apply]
      field_simp
      ring
    have hdR : ∀ y, HasDerivAt (fun y => 1 / φ s - φ s / φ y ^ 2 + φ s * (u y - u s) ^ 2)
        (2 * φ s * φ₁ y / φ y ^ 3 + 2 * φ s * (u y - u s) * q y / φ y ^ 2) y := by
      intro y
      refine (((hasDerivAt_const y (1 / φ s)).sub (((hasDerivAt_const y (φ s))).div ((h1 y).pow 2)
        (pow_ne_zero 2 (hφ y)))).add (((hD y).pow 2).const_mul (φ s))).congr_deriv ?_
      have := hφ y
      simp only [Pi.pow_apply]
      field_simp
      ring
    have hdT : ∀ y, HasDerivAt (fun y => 2 * φ s * (u y - u s) / φ y)
        (2 * φ s * q y / φ y ^ 3 - 2 * φ s * (u y - u s) * φ₁ y / φ y ^ 2) y := by
      intro y
      refine (((hD y).const_mul (2 * φ s)).div (h1 y) (hφ y)).congr_deriv ?_
      have := hφ y
      field_simp
    have := chord_frame_bounds (ϰ := κ) (κ := κ₀) (δ := δ) (ψ := ψ) (ψ₁ := ψ₁) (s := s) (t := t) hv.le hda
      (b := fun y => (φ₁ y * (1 / φ s - φ s / φ y ^ 2 + φ s * (u y - u s) ^ 2)
          + q y * (2 * φ s * (u y - u s) / φ y)) / (2 * v))
      (c := fun y => (q y * (1 / φ s - φ s / φ y ^ 2 + φ s * (u y - u s) ^ 2)
          - φ₁ y * (2 * φ s * (u y - u s) / φ y)) / (2 * v))
      (fun y => by
        refine ((((h2 y).mul (hdR y)).add ((hdq y).mul (hdT y))).div_const (2 * v)).congr_deriv ?_
        have := hφ y
        have h3 := hκq y
        have h4 := hq2 y
        rw [h3]
        field_simp
        linear_combination (2 * φ s ^ 2) * h4)
      (fun y => by
        refine ((((hdq y).mul (hdR y)).sub ((h2 y).mul (hdT y))).div_const (2 * v)).congr_deriv ?_
        have := hφ y
        have h3 := hκq y
        have h4 := hq2 y
        rw [h3]
        field_simp
        linear_combination (2 * φ s ^ 2 * φ y * (u y - u s)) * h4)
      hκ₀ hκ1 hκv
      (fun y => by have := h0 y; have := h0 s; positivity)
      (by simp only [sub_self]; field_simp; norm_num)
      (by simp only [sub_self, e0]; ring)
      (by simp only [sub_self, e0]; ring) hδκ hψ hψ₁ hψ0 hψ10 hst
    have h7 : v ^ 2 * (2 * ψ t) = v ^ 2 * (t - s) ^ 2 + 2 * v ^ 2 *
        ∑' i : ℕ, δ ^ (2 * i + 2) * (t - s) ^ (2 * i + 4) / ((2 * i + 4).factorial : ℝ) := by
      rw [hψs t]; ring
    constructor <;> linarith [this.1, this.2]
  refine ⟨u, fun s t => ?_⟩
  rcases le_total s t with h | h
  · exact key s t h
  · have := key t s h
    have e1 : φ s / φ t + φ t / φ s + φ s * φ t * (u s - u t) ^ 2 =
      φ t / φ s + φ s / φ t + φ t * φ s * (u t - u s) ^ 2 := by ring
    have e2 : v ^ 2 * (s - t) ^ 2 = v ^ 2 * (t - s) ^ 2 := by ring
    have e3 : ∀ i : ℕ, (s - t) ^ (2 * i + 4) = (t - s) ^ (2 * i + 4) := by
      intro i
      rw [show s - t = -(t - s) by ring, Even.neg_pow ⟨i + 2, by ring⟩]
    simp only [e3] at this
    rwa [e1, e2] at this

/-- The exponential sum `φ(t) = ∑_j A_j e^{λ_j t}`. -/
noncomputable def expSum {ι : Type*} (S : Finset ι) (A lam : ι → ℝ) (t : ℝ) : ℝ :=
  ∑ j ∈ S, A j * Real.exp (lam j * t)

/-! ### Exponential sums -/

theorem hasDerivAt_expSum {ι : Type*} (S : Finset ι) (A lam : ι → ℝ) (t : ℝ) :
    HasDerivAt (expSum S A lam) (expSum S (fun j => A j * lam j) lam t) t := by
  have h : ∀ j ∈ S, HasDerivAt (fun t => A j * Real.exp (lam j * t)) (A j * lam j * Real.exp (lam j * t)) t := by
    intro j _
    have h1 : HasDerivAt (fun t : ℝ => lam j * t) (lam j * 1) t := (hasDerivAt_id t).const_mul (lam j)
    refine (h1.exp.const_mul (A j)).congr_deriv ?_
    ring
  exact HasDerivAt.fun_sum h

theorem expSum_pos {ι : Type*} {S : Finset ι} {A : ι → ℝ} (lam : ι → ℝ) (hA : ∀ j ∈ S, 0 ≤ A j)
    (hA' : ∃ j ∈ S, 0 < A j) (t : ℝ) : 0 < expSum S A lam t := by
  obtain ⟨j, hj, h⟩ := hA'
  exact sum_pos' (fun i hi => mul_nonneg (hA i hi) (Real.exp_pos _).le) ⟨j, hj, mul_pos h (Real.exp_pos _)⟩

theorem expSum_logConvex {ι : Type*} (S : Finset ι) {A : ι → ℝ} (lam : ι → ℝ) (hA : ∀ j ∈ S, 0 ≤ A j) (t : ℝ) :
    expSum S (fun j => A j * lam j) lam t ^ 2 ≤
      expSum S A lam t * expSum S (fun j => A j * lam j * lam j) lam t := by
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul
  · exact fun j hj => mul_nonneg (hA j hj) (Real.exp_pos _).le
  · intro j hj
    have := mul_nonneg (mul_nonneg (hA j hj) (mul_self_nonneg (lam j))) (Real.exp_pos (lam j * t)).le
    linarith
  · intro j _
    apply le_of_eq
    ring

/-- **Lemma 8.7.**  Let `0 ≤ d ≤ v`, `δ = d (2 - d²/v²)^{1/2}`, and let `φ` be a sum of exponentials `A_j e^{λ_j t}` with
`A_j > 0` and `|λ_j| ≤ d`.  There is a function `u` such that for all `s`, `t`, with `τ = |t - s|`,
`2 + v²τ² ≤ φ(t)/φ(s) + φ(s)/φ(t) + φ(t)φ(s)(u(t) - u(s))² ≤ 2 + v²τ² + 2v² ∑_{i ≥ 2} δ^(2i-2) τ^(2i) / (2i)!`. -/
theorem chord {ι : Type*} (S : Finset ι) (A lam : ι → ℝ) (hS : S.Nonempty) (hA : ∀ j ∈ S, 0 < A j) {v d δ : ℝ}
    (hd : 0 ≤ d) (hdv : d ≤ v) (hl : ∀ j ∈ S, |lam j| ≤ d) (hδ : δ = d * √(2 - d ^ 2 / v ^ 2)) :
    ∃ u : ℝ → ℝ, ∀ s t : ℝ,
      2 + v ^ 2 * (t - s) ^ 2 ≤ expSum S A lam t / expSum S A lam s + expSum S A lam s / expSum S A lam t +
          expSum S A lam t * expSum S A lam s * (u t - u s) ^ 2 ∧
      expSum S A lam t / expSum S A lam s + expSum S A lam s / expSum S A lam t +
          expSum S A lam t * expSum S A lam s * (u t - u s) ^ 2 ≤
        2 + v ^ 2 * (t - s) ^ 2 +
          2 * v ^ 2 * ∑' i : ℕ, δ ^ (2 * i + 2) * (t - s) ^ (2 * i + 4) / ((2 * i + 4).factorial : ℝ) := by
  have hv : 0 ≤ v := hd.trans hdv
  have hA0 : ∀ j ∈ S, 0 ≤ A j := fun j hj => (hA j hj).le
  have hpos : ∀ t, 0 < expSum S A lam t := by
    obtain ⟨j, hj⟩ := hS
    exact expSum_pos lam hA0 ⟨j, hj, hA j hj⟩
  -- the exceptional case: all exponents are equal to `e`, `e ^ 2 = v ^ 2` and `d = v`
  have hexc : ∀ e : ℝ, (∀ j ∈ S, lam j = e) → e ^ 2 = v ^ 2 → d = v → ∃ u : ℝ → ℝ, ∀ s t : ℝ,
      2 + v ^ 2 * (t - s) ^ 2 ≤ expSum S A lam t / expSum S A lam s + expSum S A lam s / expSum S A lam t +
          expSum S A lam t * expSum S A lam s * (u t - u s) ^ 2 ∧
      expSum S A lam t / expSum S A lam s + expSum S A lam s / expSum S A lam t +
          expSum S A lam t * expSum S A lam s * (u t - u s) ^ 2 ≤
        2 + v ^ 2 * (t - s) ^ 2 +
          2 * v ^ 2 * ∑' i : ℕ, δ ^ (2 * i + 2) * (t - s) ^ (2 * i + 4) / ((2 * i + 4).factorial : ℝ) := by
    intro e he hev hdv'
    refine ⟨fun _ => 0, fun s t => ?_⟩
    have hB : 0 < ∑ j ∈ S, A j := sum_pos hA hS
    have hE : ∀ y, expSum S A lam y = (∑ j ∈ S, A j) * Real.exp (e * y) := by
      intro y
      rw [expSum, sum_mul]
      exact sum_congr rfl fun j hj => by rw [he j hj]
    have h1 : expSum S A lam t / expSum S A lam s + expSum S A lam s / expSum S A lam t +
          expSum S A lam t * expSum S A lam s * ((0 : ℝ) - 0) ^ 2 = 2 * Real.cosh (e * (t - s)) := by
      rw [hE, hE, Real.cosh_eq, mul_div_mul_left _ _ hB.ne', mul_div_mul_left _ _ hB.ne', ← Real.exp_sub,
        ← Real.exp_sub]
      rw [show e * t - e * s = e * (t - s) by ring, show e * s - e * t = -(e * (t - s)) by ring]
      ring
    have hδv : δ ^ 2 = e ^ 2 := by
      rw [hδ, hdv', hev, mul_pow, Real.sq_sqrt]
      · rcases eq_or_ne v 0 with h | h
        · simp [h]
        · field_simp
          norm_num
      · rcases eq_or_ne v 0 with h | h
        · simp [h]
        · rw [div_self (pow_ne_zero 2 h)]; norm_num
    have h2 : 2 * Real.cosh (e * (t - s)) = 2 + v ^ 2 * (t - s) ^ 2 +
          2 * v ^ 2 * ∑' i : ℕ, δ ^ (2 * i + 2) * (t - s) ^ (2 * i + 4) / ((2 * i + 4).factorial : ℝ) := by
      have h3 := (hasSum_nat_add_iff' 2).2 (Real.hasSum_cosh (e * (t - s)))
      have h4 : ∀ i : ℕ, (e * (t - s)) ^ (2 * (i + 2)) / ((2 * (i + 2)).factorial : ℝ) =
          v ^ 2 * (δ ^ (2 * i + 2) * (t - s) ^ (2 * i + 4) / ((2 * i + 4).factorial : ℝ)) := by
        intro i
        have e2 : 2 * (i + 2) = 2 * i + 4 := by ring
        have e3 : δ ^ (2 * i + 2) = e ^ (2 * i + 2) := by
          rw [show 2 * i + 2 = 2 * (i + 1) by ring, pow_mul, pow_mul, hδv]
        rw [e2, mul_pow, e3, ← hev]
        ring
      simp only [h4] at h3
      have h5 := h3.tsum_eq
      rw [tsum_mul_left] at h5
      simp only [Finset.sum_range_succ, Finset.sum_range_zero] at h5
      norm_num at h5
      have h6 : (e * (t - s)) ^ 2 = v ^ 2 * (t - s) ^ 2 := by rw [mul_pow, hev]
      rw [h6] at h5
      linarith
    have h7 : 0 ≤ ∑' i : ℕ, δ ^ (2 * i + 2) * (t - s) ^ (2 * i + 4) / ((2 * i + 4).factorial : ℝ) := by
      refine tsum_nonneg fun i => div_nonneg (mul_nonneg ?_ ?_) (Nat.cast_nonneg _)
      · exact Even.pow_nonneg ⟨i + 1, by ring⟩ _
      · exact Even.pow_nonneg ⟨i + 2, by ring⟩ _
    simp only [h1]
    constructor
    · rw [h2]
      have := mul_nonneg (mul_nonneg zero_le_two (sq_nonneg v)) h7
      linarith
    · exact h2.le
  by_cases hall1 : ∀ j ∈ S, lam j = v
  · refine hexc v hall1 rfl ?_
    obtain ⟨j, hj⟩ := hS
    have := (le_abs_self _).trans (hl j hj)
    rw [hall1 j hj] at this
    exact le_antisymm hdv this
  by_cases hall2 : ∀ j ∈ S, lam j = -v
  · refine hexc (-v) hall2 (by ring) ?_
    obtain ⟨j, hj⟩ := hS
    have := (neg_abs_le (lam j)).trans' (neg_le_neg (hl j hj))
    rw [hall2 j hj] at this
    exact le_antisymm hdv (by linarith)
  push Not at hall1 hall2
  obtain ⟨j₁, hj₁, hn₁⟩ := hall1
  obtain ⟨j₂, hj₂, hn₂⟩ := hall2
  have hlv : ∀ j ∈ S, -v ≤ lam j ∧ lam j ≤ v := fun j hj => abs_le.1 ((hl j hj).trans hdv)
  have hv0 : 0 < v := by
    rcases hv.lt_or_eq with h | h
    · exact h
    · exfalso
      have h3 := hlv j₁ hj₁
      rw [← h] at h3
      exact hn₁ (by rw [← h]; linarith [h3.1, h3.2])
  have hdv2 : d ^ 2 / v ^ 2 ≤ 1 := by
    rw [div_le_one (by positivity)]
    exact pow_le_pow_left₀ hd hdv 2
  have hd2 : 0 ≤ d ^ 2 / v ^ 2 := by positivity
  have hlin : ∀ (e : ℝ) (t : ℝ), e * expSum S A lam t + expSum S (fun j => A j * lam j) lam t =
      expSum S (fun j => A j * (e + lam j)) lam t := by
    intro e t
    simp only [expSum, mul_sum, ← sum_add_distrib]
    exact sum_congr rfl fun j _ => by ring
  refine chord_of_logConvex (φ := expSum S A lam) (φ₁ := expSum S (fun j => A j * lam j) lam)
    (φ₂ := expSum S (fun j => A j * lam j * lam j) lam) (κ₀ := 1 - d ^ 2 / v ^ 2) hv0 hpos
    (hasDerivAt_expSum S A lam) (hasDerivAt_expSum S _ lam) (expSum_logConvex S lam hA0) ?_ (by linarith) ?_ ?_
  · intro t
    have h3 : 0 < v * expSum S A lam t + expSum S (fun j => A j * lam j) lam t := by
      rw [hlin]
      refine expSum_pos (A := fun j => A j * (v + lam j)) lam
        (fun j hj => mul_nonneg (hA0 j hj) (by linarith [(hlv j hj).1])) ⟨j₂, hj₂, mul_pos (hA j₂ hj₂) ?_⟩ t
      have := lt_of_le_of_ne (hlv j₂ hj₂).1 (Ne.symm hn₂)
      linarith
    have h4 : 0 < v * expSum S A lam t - expSum S (fun j => A j * lam j) lam t := by
      have h5 := hlin (-v) t
      have h6 : 0 < expSum S (fun j => A j * (v - lam j)) lam t := by
        refine expSum_pos (A := fun j => A j * (v - lam j)) lam
          (fun j hj => mul_nonneg (hA0 j hj) (by linarith [(hlv j hj).2])) ⟨j₁, hj₁, mul_pos (hA j₁ hj₁) ?_⟩ t
        have := lt_of_le_of_ne (hlv j₁ hj₁).2 hn₁
        linarith
      have h7 : expSum S (fun j => A j * (v - lam j)) lam t = -expSum S (fun j => A j * (-v + lam j)) lam t := by
        simp only [expSum, ← sum_neg_distrib]
        exact sum_congr rfl fun j _ => by ring
      linarith
    nlinarith [mul_pos h3 h4]
  · intro t
    have h3 : (1 - (1 - d ^ 2 / v ^ 2)) * v ^ 2 = d ^ 2 := by
      have := hv0.ne'
      field_simp
      ring
    rw [h3, expSum, expSum, mul_sum]
    refine sum_le_sum fun j hj => ?_
    have h4 : lam j * lam j ≤ d ^ 2 := by
      rw [← abs_mul_abs_self (lam j), sq]
      exact mul_self_le_mul_self (abs_nonneg _) (hl j hj)
    have h5 := mul_le_mul_of_nonneg_left h4 (mul_nonneg (hA0 j hj) (Real.exp_pos (lam j * t)).le)
    linarith
  · rw [hδ, mul_pow, Real.sq_sqrt (by linarith)]
    have := hv0.ne'
    field_simp
    ring

end NR
