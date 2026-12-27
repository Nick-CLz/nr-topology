module

public import NRConjecture.Degree
public import NRConjecture.Count
public import NRConjecture.Negative
public import Mathlib.Order.Interval.Set.Infinite

/-!
# Theorems 1.4 and 1.5 of the paper: consequences of the other files

* For every `n ≥ 3` and `H < -1` there are solutions of norm `ρ = √(n(-1-H))` which are not regular `n`-gons, for even `n`
  infinitely many modulo rotation (Theorem 1.5(ii)); so the statements of Theorems 1.4 and 1.5 fail for `H < -1`.
* For `n ≤ 10` they hold for `H ≥ -1` (from `Degree.lean`).  For every `n` this is proved in `ShiftAll.lean`.
-/

@[expose] public section

open Finset ComplexConjugate

namespace NR

/-! ### `H < -1`, every `n ≥ 3` -/

/-- **Theorem 1.5(ii), first half.**  Let `H < -1` and `ρ² = n(-1-H)`.  Then there is a solution of norm `ρ` which is not a regular
`n`-gon. -/
theorem shift_exists_irregular {n : ℕ} (hn : 3 ≤ n) {H ρ : ℝ} (hH : H < -1) (hρ : ρ ^ 2 = n * (-1 - H)) :
    ∃ x : Sol n H ρ, ¬ IsRegularPolygon x.1 := by
  obtain ⟨x, h1, h2, h3⟩ := exists_irregular_of_lt_neg_one hn hH
  refine ⟨⟨x, ?_, h2⟩, h3⟩
  rw [Finset.sum_congr rfl fun j _ => h1 j, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, hρ]

/-- The unit circle is infinite. -/
theorem shift_infinite_circle : Infinite {u : ℂ // Complex.normSq u = 1} := by
  have h01 : Infinite (Set.Icc (0 : ℝ) 1) := Set.infinite_coe_iff.2 (Set.Icc_infinite zero_lt_one)
  refine Infinite.of_injective (fun t : Set.Icc (0 : ℝ) 1 =>
    (⟨⟨t, Real.sqrt (1 - (t : ℝ) ^ 2)⟩, ?_⟩ : {u : ℂ // Complex.normSq u = 1})) fun s t hst => ?_
  · have h2 : 0 ≤ 1 - (t : ℝ) ^ 2 := by nlinarith [t.2.1, t.2.2]
    rw [Complex.normSq_mk, Real.mul_self_sqrt h2]
    ring
  · exact Subtype.ext (congrArg (fun u : {u : ℂ // Complex.normSq u = 1} => (u : ℂ).re) hst)

/-- **Theorem 1.5(ii), second half.**  For even `n` there are infinitely many solutions of this norm modulo rotation. -/
theorem shift_infinite_of_even {n : ℕ} (hn : 3 ≤ n) (he : Even n) {H ρ : ℝ} (hH : H < -1) (hρ : ρ ^ 2 = n * (-1 - H)) :
    Infinite (Quotient (rotSetoid n H ρ)) := by
  choose x h1 h2 h3 using fun u : {u : ℂ // Complex.normSq u = 1} => negative_even hn he hH u.2
  have hinf := shift_infinite_circle
  let F : {u : ℂ // Complex.normSq u = 1} → Quotient (rotSetoid n H ρ) := fun u => Quotient.mk _ ⟨x u, by
    rw [Finset.sum_congr rfl fun j _ => h1 u j, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, hρ],
    h2 u⟩
  refine Infinite.of_injective F fun u v huv => ?_
  obtain ⟨w, hw, h⟩ : (rotSetoid n H ρ).r _ _ := Quotient.exact huv
  have h0 : x u ⟨0, by omega⟩ ≠ 0 := fun h0 => by
    have := h1 u ⟨0, by omega⟩
    rw [h0, map_zero] at this
    linarith
  have hw0 : w ≠ 0 := by
    rintro rfl
    simp at hw
  have e0 := h ⟨0, by omega⟩
  have e2 := h ⟨2, by omega⟩
  simp only at e0 e2
  rw [h3 v, h3 u, e0] at e2
  have : (v : ℂ) * (w * x u ⟨0, by omega⟩) = u * (w * x u ⟨0, by omega⟩) := by
    rw [e2]
    ring
  exact Subtype.ext (mul_right_cancel₀ (mul_ne_zero hw0 h0) this).symm

/-- **Theorem 1.4, "only if", every `n ≥ 3`.** -/
theorem shift_ge_of_forall {n : ℕ} (hn : 3 ≤ n) {H : ℝ}
    (h : ∀ x : Fin n → ℂ, x ≠ 0 → (ConstOnCircle n H x ↔ IsRegularPolygon x)) : -1 ≤ H := by
  by_contra hH
  obtain ⟨x, hx, hc, hr⟩ := exists_irregular_of_lt_neg_one hn (not_le.1 hH)
  refine hr ((h x ?_).1 hc)
  rintro rfl
  have h1 := hx ⟨0, by omega⟩
  rw [Pi.zero_apply, map_zero] at h1
  linarith

/-- **Theorem 1.5, last sentence, "only if", every `n ≥ 3`.** -/
theorem shift_ge_of_card {n : ℕ} (hn : 3 ≤ n) {H : ℝ}
    (h : ∀ ρ : ℝ, 0 < ρ → Nat.card (Quotient (rotSetoid n H ρ)) = (n - 1).factorial) : -1 ≤ H := by
  by_contra hH
  have hH' := not_le.1 hH
  have hpos : 0 < (n : ℝ) * (-1 - H) := mul_pos (Nat.cast_pos.2 (by omega)) (by linarith)
  obtain ⟨x, hx⟩ := shift_exists_irregular hn hH' (Real.sq_sqrt hpos.le)
  exact hx ((count_card_solutions_iff (by omega) H (Real.sqrt_pos.2 hpos)).1 (h _ (Real.sqrt_pos.2 hpos)) x)

/-- If for a given `H` the constant sums belong exactly to the regular `n`-gons, then there are exactly `(n-1)!` solutions of every
norm `ρ > 0` modulo rotation. -/
theorem shift_card_of_forall {n : ℕ} (hn : 2 ≤ n) {H : ℝ}
    (h : ∀ x : Fin n → ℂ, x ≠ 0 → (ConstOnCircle n H x ↔ IsRegularPolygon x)) {ρ : ℝ} (hρ : 0 < ρ) :
    Nat.card (Quotient (rotSetoid n H ρ)) = (n - 1).factorial := by
  refine (count_card_solutions_iff (by omega) H hρ).2 fun ⟨x, hxρ, hxc⟩ => ?_
  refine (h x ?_).1 hxc
  rintro rfl
  simp only [Pi.zero_apply, map_zero, Finset.sum_const_zero] at hxρ
  exact (pow_pos hρ 2).ne hxρ

/-! ### `n ≤ 10` -/

/-- **Theorem 1.4 for `3 ≤ n ≤ 10`.** -/
theorem shift_range_of_le_ten {n : ℕ} (hn : 3 ≤ n) (hn' : n ≤ 10) {H : ℝ} :
    (∀ x : Fin n → ℂ, x ≠ 0 → (ConstOnCircle n H x ↔ IsRegularPolygon x)) ↔ -1 ≤ H :=
  ⟨shift_ge_of_forall hn, fun hH _ hx => constOnCircle_iff_of_le_ten (by omega) hn' hH hx⟩

/-- **Theorem 1.5, the count and the last sentence, for `3 ≤ n ≤ 10`.** -/
theorem shift_card_iff_of_le_ten {n : ℕ} (hn : 3 ≤ n) (hn' : n ≤ 10) (H : ℝ) :
    (∀ ρ : ℝ, 0 < ρ → Nat.card (Quotient (rotSetoid n H ρ)) = (n - 1).factorial) ↔ -1 ≤ H :=
  ⟨shift_ge_of_card hn, fun hH _ hρ =>
    shift_card_of_forall (by omega) (fun _ hx => constOnCircle_iff_of_le_ten (by omega) hn' hH hx) hρ⟩

end NR
