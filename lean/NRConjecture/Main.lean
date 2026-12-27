module

public import NRConjecture.PairTest
public import NRConjecture.Converse

@[expose] public section

/-!
# The conjecture of Nikolov and Rafailov for every `n` and every shift `H ≥ 0`
-/

open Finset ComplexConjugate

namespace NR

/-- H1.  The power sums `p_1, …, p_m` vanish. -/
theorem psum_eq_zero_of_const {n m : ℕ}
    (hn : n = m + 1) (hm : m ≠ 0) {H : ℝ} (hH : 0 ≤ H) (x : Fin n → ℂ) (hx : ∃ j, x j ≠ 0)
    (hc : ConstOnCircle n H x) : ∀ k : ℕ, 0 < k → k < n → ∑ j, x j ^ k = 0 := by
  have hE := fourier_system hn H x hc
  have hr := equal_norms hn hm hH x hE
  obtain ⟨i, hi⟩ := hx
  have hri : 0 < ‖x i‖ := norm_pos_iff.2 hi
  intro k hk0 hkn
  obtain ⟨l, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hk0.ne'
  have h1 := hE l (by omega)
  have hG : 0 < G m (l + 1) (cc H ‖x i‖) := by
    have hc := two_le_cc hH hri
    exact G_pos (by linarith) m (l + 1) (by omega)
  have h2 : ∀ j ∈ (univ : Finset (Fin n)),
      ((‖x j‖ ^ m * G m (l + 1) (cc H ‖x j‖) : ℝ) : ℂ) * dir (x j) ^ (l + 1) =
      ((‖x i‖ ^ m * G m (l + 1) (cc H ‖x i‖) : ℝ) : ℂ) * dir (x j) ^ (l + 1) :=
    fun j _ => by rw [hr j i]
  rw [Finset.sum_congr rfl h2, ← Finset.mul_sum] at h1
  have h3 : ((‖x i‖ ^ m * G m (l + 1) (cc H ‖x i‖) : ℝ) : ℂ) ≠ 0 :=
    Complex.ofReal_ne_zero.2 (by positivity)
  have h4 := (mul_eq_zero.1 h1).resolve_left h3
  have h5 : ∀ j ∈ (univ : Finset (Fin n)),
      x j ^ (l + 1) = (‖x i‖ : ℂ) ^ (l + 1) * dir (x j) ^ (l + 1) := by
    intro j _
    rw [← mul_pow, ← hr j i, norm_mul_dir]
  rw [Finset.sum_congr rfl h5, ← Finset.mul_sum, h4, mul_zero]

open Polynomial in
/-- H2.  Points with vanishing power sums `p_1, …, p_{n-1}`, not all `0`, are distinct. -/
theorem injective_of_psum_eq_zero {n : ℕ} (hn : 0 < n) (x : Fin n → ℂ) (hx : ∃ j, x j ≠ 0)
    (h : ∀ k, 0 < k → k < n → ∑ j, x j ^ k = 0) : Function.Injective x := by
  obtain ⟨a, ha⟩ := prod_X_sub_C_of_psum_eq_zero hn x h
  have ha0 : a ≠ 0 := by
    obtain ⟨j, hj⟩ := hx
    have h1 := congrArg (Polynomial.eval (x j)) ha
    rw [Polynomial.eval_prod, Finset.prod_eq_zero (Finset.mem_univ j) (by simp)] at h1
    simp only [Polynomial.eval_sub, Polynomial.eval_pow, Polynomial.eval_X,
      Polynomial.eval_C] at h1
    rw [← sub_eq_zero.1 h1.symm]
    exact pow_ne_zero n hj
  have hsep : (∏ j, (X - C (x j))).Separable := by
    rw [ha]
    exact separable_X_pow_sub_C a (Nat.cast_ne_zero.2 hn.ne') ha0
  exact separable_prod_X_sub_C_iff.1 hsep

/-- H3.  Main theorem, for `n ≥ 2` and `x ≠ 0`, without the assumption that the points are
distinct. -/
theorem isRegularPolygon_of_const {n : ℕ} (hn : 2 ≤ n)
    {H : ℝ} (hH : 0 ≤ H) (x : Fin n → ℂ) (hx : ∃ j, x j ≠ 0) (hc : ConstOnCircle n H x) :
    IsRegularPolygon x := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have h := psum_eq_zero_of_const rfl (by omega) hH x hx hc
  exact isRegularPolygon_of_psum_eq_zero hn x (injective_of_psum_eq_zero (by omega) x hx h) h


/-- **The conjecture of Nikolov and Rafailov, shifted form** (`H ≥ 0`), for every `n ≥ 3`. -/
theorem nikolov_rafailov_shifted (n : ℕ) (hn : 3 ≤ n) : ShiftedConjecture n := by
  intro H hH x hinj hc
  refine isRegularPolygon_of_const (by omega) hH x ?_ hc
  by_contra hcon
  push Not at hcon
  have h : (⟨0, by omega⟩ : Fin n) = ⟨1, by omega⟩ := hinj (by rw [hcon, hcon])
  exact absurd (Fin.mk.inj h) (by decide)

/-- **The conjecture of Nikolov and Rafailov** for every `n ≥ 3`. -/
theorem nikolov_rafailov (n : ℕ) (hn : 3 ≤ n) : Conjecture n :=
  (nikolov_rafailov_shifted n hn).conjecture

/-- For distinct points: the potential is constant on the unit circle if and only if the points are the
vertices of a regular `n`-gon with centre `0`. -/
theorem constOnCircle_iff_isRegularPolygon (n : ℕ) (hn : 3 ≤ n) (H : ℝ) (hH : 0 ≤ H)
    (x : Fin n → ℂ) (hinj : Function.Injective x) :
    ConstOnCircle n H x ↔ IsRegularPolygon x :=
  ⟨fun hc => nikolov_rafailov_shifted n hn H hH x hinj hc, fun hx => hx.constOnCircle H⟩

/-- **Theorem 1.1 of the paper, first statement.**  `n ≥ 2`, `H ≥ 0`, `x ≠ 0`; the points are not assumed to be
distinct. -/
theorem constOnCircle_iff {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : 0 ≤ H) {x : Fin n → ℂ} (hx : x ≠ 0) :
    ConstOnCircle n H x ↔ IsRegularPolygon x :=
  ⟨fun hc => isRegularPolygon_of_const hn hH x (Function.ne_iff.1 hx) hc, fun h => h.constOnCircle H⟩

end NR
