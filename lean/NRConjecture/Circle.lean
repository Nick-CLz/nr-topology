module

public import NRConjecture.Main

/-!
# Arbitrary circles

`Defs.lean` uses the unit circle with centre `0`.  Here the general case is reduced to it: for the circle with centre `c` and
radius `R > 0` replace `x_j` by `(x_j - c) / R` and `H` by `H / R²`.  This gives Theorem 1.1 of the paper (first statement) for
every circle, and the conjecture in the form in which Nikolov and Rafailov stated it.
-/

@[expose] public section

open Finset ComplexConjugate

namespace NR

/-- **Reduction to the unit circle**, for every real `H`. -/
theorem circle_const_iff {n : ℕ} (H : ℝ) {R : ℝ} (hR : 0 < R) (c : ℂ) (x : Fin n → ℂ) :
    (∃ K : ℝ, ∀ z : ℂ, ‖z - c‖ = R → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = K) ↔
      ConstOnCircle n (H / R ^ 2) (fun j => (x j - c) / R) := by
  have hR0 : (R : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 hR.ne'
  have hRn : (R ^ 2) ^ (n - 1) ≠ 0 := by positivity
  have key : ∀ w : ℂ, ∑ j, (H + ‖(c + R * w) - x j‖ ^ 2) ^ (n - 1) =
      (R ^ 2) ^ (n - 1) * potential n (H / R ^ 2) (fun j => (x j - c) / R) w := by
    intro w
    unfold potential
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    have e : (c + R * w) - x j = R * (w - (x j - c) / R) := by
      field_simp
      ring
    rw [← mul_pow, e, norm_mul, Complex.normSq_eq_norm_sq, Complex.norm_real, Real.norm_of_nonneg hR.le]
    congr 1
    field_simp
  constructor
  · rintro ⟨K, hK⟩
    refine ⟨K / (R ^ 2) ^ (n - 1), fun w hw => ?_⟩
    rw [eq_div_iff hRn, mul_comm, ← key]
    refine hK _ ?_
    have hw1 : ‖w‖ = 1 := by
      rw [Complex.normSq_eq_norm_sq] at hw
      exact (pow_eq_one_iff_of_nonneg (norm_nonneg _) two_ne_zero).1 hw
    rw [add_sub_cancel_left, norm_mul, hw1, mul_one, Complex.norm_real, Real.norm_of_nonneg hR.le]
  · rintro ⟨K, hK⟩
    refine ⟨(R ^ 2) ^ (n - 1) * K, fun z hz => ?_⟩
    have e : z = c + R * ((z - c) / R) := by
      field_simp
      ring
    have hw : Complex.normSq ((z - c) / R) = 1 := by
      rw [Complex.normSq_eq_norm_sq, norm_div, hz, Complex.norm_real, Real.norm_of_nonneg hR.le, div_self hR.ne', one_pow]
    rw [← hK _ hw, ← key, ← e]

/-- Division by `R > 0` does not change whether the points are the vertices of a regular polygon centred at `0`. -/
theorem circle_isRegularPolygon_iff {n : ℕ} {R : ℝ} (hR : 0 < R) (y : Fin n → ℂ) :
    IsRegularPolygon (fun j => y j / R) ↔ IsRegularPolygon y := by
  have hR0 : (R : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 hR.ne'
  constructor
  · rintro ⟨hinj, a, ha, h⟩
    refine ⟨fun i j hij => hinj (congrArg (· / (R : ℂ)) hij), R ^ n * a, mul_ne_zero (pow_ne_zero _ hR0) ha, fun j => ?_⟩
    rw [← h j, ← mul_pow, mul_div_cancel₀ _ hR0]
  · rintro ⟨hinj, a, ha, h⟩
    refine ⟨fun i j hij => hinj ((div_left_inj₀ hR0).1 hij), a / R ^ n, div_ne_zero ha (pow_ne_zero _ hR0), fun j => ?_⟩
    simp only [div_pow, h j]

/-- **Theorem 1.1, first statement, for an arbitrary circle** with centre `c` and radius `R > 0`: if `H ≥ 0` and not all points
coincide with the centre, then `∑ (H + |z - x_j|²)^(n-1)` is constant on the circle if and only if the `x_j` are the vertices of a
regular `n`-gon with centre `c`. -/
theorem const_on_circle_iff {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : 0 ≤ H) {R : ℝ} (hR : 0 < R) (c : ℂ) {x : Fin n → ℂ}
    (hx : ∃ j, x j ≠ c) :
    (∃ K : ℝ, ∀ z : ℂ, ‖z - c‖ = R → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = K) ↔
      IsRegularPolygon (fun j => x j - c) := by
  have hR0 : (R : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 hR.ne'
  have hy0 : (fun j => (x j - c) / (R : ℂ)) ≠ 0 := by
    obtain ⟨j, hj⟩ := hx
    exact fun h => hj (sub_eq_zero.1 ((div_eq_zero_iff.1 (congrFun h j)).resolve_right hR0))
  rw [circle_const_iff H hR c x, constOnCircle_iff hn (by positivity) hy0, circle_isRegularPolygon_iff hR fun j => x j - c]

/-- **The conjecture of Nikolov and Rafailov in its original form**: if for `n ≥ 3` distinct points the sum
`∑ |z - x_j|^(2(n-1))` is constant on some circle, then the points are the vertices of a regular `n`-gon with the same centre. -/
theorem nikolov_rafailov_circle {n : ℕ} (hn : 3 ≤ n) {x : Fin n → ℂ} (hinj : Function.Injective x) {R : ℝ} (hR : 0 < R)
    (c : ℂ) (h : ∃ K : ℝ, ∀ z : ℂ, ‖z - c‖ = R → ∑ j, ‖z - x j‖ ^ (2 * (n - 1)) = K) :
    IsRegularPolygon (fun j => x j - c) := by
  have hx : ∃ j, x j ≠ c := by
    by_contra hcon
    push Not at hcon
    have h1 : (⟨0, by omega⟩ : Fin n) = ⟨1, by omega⟩ := hinj (by rw [hcon, hcon])
    exact absurd (Fin.mk.inj h1) (by decide)
  refine (const_on_circle_iff (by omega) le_rfl hR c hx).1 ?_
  obtain ⟨K, hK⟩ := h
  refine ⟨K, fun z hz => ?_⟩
  rw [← hK z hz]
  exact Finset.sum_congr rfl fun j _ => by rw [zero_add, pow_mul]

end NR
