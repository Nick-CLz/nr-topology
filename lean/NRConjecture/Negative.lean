module

public import NRConjecture.Main

@[expose] public section

/-!
# Shifts `H < -1` (Proposition 9.2(i) of the paper): the statement is false for every `n ≥ 3`

On the circle `|x|^2 = -1 - H` one has `H + |z - x|^2 = -2 Re (z conj x)` for `|z| = 1`.  So for even `n` (odd exponent
`n - 1`) the sum vanishes for every family of `n / 2` pairs `±x` on this circle, and for odd `n` (even exponent) a vertex of a
regular `n`-gon may be replaced by its negative.

For `n = 2` the statement holds for every real `H` (`negative_constOnCircle_iff_two`).
-/

open Finset ComplexConjugate

namespace NR

/-- For `|x|^2 = -1 - H` and `|z| = 1` the summand is `H + |z - x|^2 = -2 Re (z conj x)`. -/
theorem negative_summand {H : ℝ} {x z : ℂ} (hx : Complex.normSq x = -1 - H) (hz : Complex.normSq z = 1) :
    H + Complex.normSq (z - x) = -2 * (z * conj x).re := by
  rw [Complex.normSq_sub, hx, hz]
  ring

/-! ### Even `n` -/

/-- A sum whose terms cancel in pairs. -/
theorem negative_sum_pairs {g : ℕ → ℝ} (h : ∀ i, g (2 * i + 1) = -g (2 * i)) (q : ℕ) :
    ∑ j ∈ range (2 * q), g j = 0 := by
  induction q with
  | zero => simp
  | succ q ih =>
    rw [show 2 * (q + 1) = 2 * q + 1 + 1 by ring, Finset.sum_range_succ, Finset.sum_range_succ, ih, h]
    ring

/-- **`n` even.**  If the points form the `n / 2` pairs `±w 0, ±w 1, …` on the circle `|x|^2 = -1 - H`, then the sum vanishes
identically on the unit circle. -/
theorem negative_pairs {n : ℕ} (hn : n ≠ 0) (he : Even n) {H : ℝ} {w : ℕ → ℂ}
    (hw : ∀ i, Complex.normSq (w i) = -1 - H) {z : ℂ} (hz : Complex.normSq z = 1) :
    potential n H (fun j : Fin n => (-1) ^ (j : ℕ) * w ((j : ℕ) / 2)) z = 0 := by
  have hodd : Odd (n - 1) := Nat.Even.sub_odd (by omega) he odd_one
  obtain ⟨q, hq⟩ := he.two_dvd
  have h := negative_sum_pairs (g := fun j => (H + Complex.normSq (z - (-1) ^ j * w (j / 2))) ^ (n - 1)) (fun i => by
    have e1 : (2 * i + 1) / 2 = i := by omega
    have e2 : 2 * i / 2 = i := by omega
    have e3 : (-1 : ℂ) ^ (2 * i) = 1 := by rw [pow_mul, neg_one_sq, one_pow]
    simp only [e1, e2, pow_succ, e3, one_mul, neg_mul]
    rw [negative_summand (by rw [Complex.normSq_neg, hw]) hz, negative_summand (hw i) hz, map_neg, mul_neg,
      Complex.neg_re, mul_neg, hodd.neg_pow]) q
  rw [← hq, ← Fin.sum_univ_eq_sum_range] at h
  exact h

/-- **`n` even: a one-parameter family of solutions.**  For every `u` with `|u| = 1` there is a solution with
`x_2 = u x_0`; as `x_2 / x_0` is invariant under rotations, there are infinitely many solutions modulo rotation
(compare Theorem 1.5(ii) of the paper).  For `u = 1` the points are not distinct. -/
theorem negative_even {n : ℕ} (hn : 3 ≤ n) (he : Even n) {H : ℝ} (hH : H < -1) {u : ℂ} (hu : Complex.normSq u = 1) :
    ∃ x : Fin n → ℂ, (∀ j, Complex.normSq (x j) = -1 - H) ∧ ConstOnCircle n H x ∧
      x ⟨2, by omega⟩ = u * x ⟨0, by omega⟩ := by
  have hR : Complex.normSq (Real.sqrt (-1 - H) : ℂ) = -1 - H := by
    rw [Complex.normSq_ofReal, Real.mul_self_sqrt (by linarith)]
  obtain ⟨w, hw⟩ : ∃ w : ℕ → ℂ, w = fun i => if i = 1 then u * (Real.sqrt (-1 - H) : ℂ) else (Real.sqrt (-1 - H) : ℂ) :=
    ⟨_, rfl⟩
  have hw' : ∀ i, Complex.normSq (w i) = -1 - H := by
    intro i
    rw [hw]
    show Complex.normSq (if i = 1 then _ else _) = _
    split_ifs
    · rw [map_mul, hu, one_mul, hR]
    · exact hR
  refine ⟨fun j => (-1) ^ (j : ℕ) * w ((j : ℕ) / 2), fun j => ?_, ⟨0, fun z hz => ?_⟩, ?_⟩
  · rw [map_mul, map_pow, Complex.normSq_neg, map_one, one_pow, one_mul, hw']
  · exact negative_pairs (by omega) he hw' hz
  · rw [hw]
    norm_num

/-! ### Odd `n` -/

/-- The points `R ζ^j`, `ζ = e^{2πi/n}`, `0 ≤ j < n`, are the vertices of a regular `n`-gon. -/
theorem negative_regular {n : ℕ} (hn : n ≠ 0) {R : ℝ} (hR : R ≠ 0) :
    IsRegularPolygon
      (fun j : Fin n => (R : ℂ) * Complex.exp (2 * Real.pi * Complex.I / n) ^ (j : ℕ)) := by
  have hζ := Complex.isPrimitiveRoot_exp n hn
  have hR' : (R : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 hR
  refine ⟨fun i j h => Fin.ext (hζ.pow_inj i.2 j.2 (mul_left_cancel₀ hR' h)), (R : ℂ) ^ n,
    pow_ne_zero n hR', fun j => ?_⟩
  rw [mul_pow, ← pow_mul, mul_comm (j : ℕ) n, pow_mul, hζ.pow_eq_one, one_pow, mul_one]

/-- **`n` odd.**  Replace the vertex `y_0` of a regular `n`-gon on the circle `|x|^2 = -1 - H` by its negative.  The exponent
`n - 1` is even, so that the sum does not change; the new points do not form a regular `n`-gon, because
`(-y_0)^n = -y_0^n ≠ y_1^n`. -/
theorem negative_odd {n : ℕ} (hn : 3 ≤ n) (ho : Odd n) {H : ℝ} {y : Fin n → ℂ} (hy : IsRegularPolygon y)
    (hny : ∀ j, Complex.normSq (y j) = -1 - H) :
    ∃ x : Fin n → ℂ, (∀ j, Complex.normSq (x j) = -1 - H) ∧ ConstOnCircle n H x ∧ ¬ IsRegularPolygon x := by
  have heven : Even (n - 1) := Nat.Odd.sub_odd ho odd_one
  obtain ⟨c, hc⟩ := hy.constOnCircle H
  obtain ⟨-, a, ha, hya⟩ := hy
  obtain ⟨x, hx⟩ : ∃ x : Fin n → ℂ, ∀ j : Fin n, x j = if (j : ℕ) = 0 then -y j else y j := ⟨_, fun _ => rfl⟩
  have hnx : ∀ j, Complex.normSq (x j) = -1 - H := by
    intro j
    rw [hx]
    split_ifs
    · rw [Complex.normSq_neg, hny]
    · exact hny j
  refine ⟨x, hnx, ⟨c, fun z hz => ?_⟩, fun h => ?_⟩
  · rw [← hc z hz]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [negative_summand (hnx j) hz, negative_summand (hny j) hz, hx]
    split_ifs
    · rw [map_neg, mul_neg, Complex.neg_re, mul_neg, heven.neg_pow]
    · rfl
  · obtain ⟨-, b, -, hb⟩ := h
    have h0 := hb ⟨0, by omega⟩
    have h1 := hb ⟨1, by omega⟩
    rw [hx, ite_eq_left rfl, ho.neg_pow, hya] at h0
    rw [hx, ite_eq_right one_ne_zero, hya] at h1
    rw [← h1] at h0
    exact ha (self_eq_neg.1 h0.symm)

/-! ### The result -/

/-- For `n ≥ 3` and `H < -1` there are points `x_j ≠ 0`, all of modulus `(-1-H)^{1/2}`, for which the potential is constant on
the unit circle and which are not the vertices of a regular `n`-gon. -/
theorem exists_irregular_of_lt_neg_one {n : ℕ} (hn : 3 ≤ n) {H : ℝ} (hH : H < -1) :
    ∃ x : Fin n → ℂ, (∀ j, Complex.normSq (x j) = -1 - H) ∧ ConstOnCircle n H x ∧ ¬ IsRegularPolygon x := by
  rcases Nat.even_or_odd n with he | ho
  · obtain ⟨x, h1, h2, h3⟩ := negative_even hn he hH (u := 1) (map_one _)
    refine ⟨x, h1, h2, fun h => ?_⟩
    exact absurd (Fin.mk.inj (h.1 (h3.trans (one_mul _)))) (by decide)
  · have h0 : 0 < -1 - H := by linarith
    refine negative_odd hn ho (negative_regular (by omega) (Real.sqrt_pos.2 h0).ne') fun j => ?_
    have h1 := (Complex.isPrimitiveRoot_exp n (by omega)).norm'_eq_one (by omega)
    rw [Complex.normSq_eq_norm_sq, norm_mul, norm_pow, h1, one_pow, mul_one, Complex.norm_real, Real.norm_eq_abs,
      sq_abs, Real.sq_sqrt h0.le]

/-- For `n = 2` the statement of the conjecture holds for every real shift `H`: the sum is constant if and only if
`x_1 + x_2 = 0`. -/
theorem negative_constOnCircle_iff_two {H : ℝ} {x : Fin 2 → ℂ} (hx : x ≠ 0) :
    ConstOnCircle 2 H x ↔ IsRegularPolygon x := by
  refine ⟨fun ⟨c, hc⟩ => ?_, fun h => h.constOnCircle H⟩
  -- compare the values at `z` and `-z` for `z = 1` and `z = i`
  have h1 : ∀ z : ℂ, Complex.normSq z = 1 → (z * conj (x 0 + x 1)).re = 0 := by
    intro z hz
    have h2 := (hc z hz).trans (hc (-z) (by rw [Complex.normSq_neg, hz])).symm
    simp only [potential, Fin.sum_univ_two, Nat.add_one_sub_one, pow_one, Complex.normSq_sub, Complex.normSq_neg, neg_mul,
      Complex.neg_re] at h2
    rw [map_add, mul_add, Complex.add_re]
    linarith
  have h2 : x 0 + x 1 = 0 := by
    have h3 := h1 1 (map_one _)
    have h4 := h1 Complex.I Complex.normSq_I
    rw [one_mul, Complex.conj_re] at h3
    rw [Complex.I_mul_re, Complex.conj_im, neg_neg] at h4
    exact Complex.ext h3 h4
  have h3 : x 1 = -x 0 := by linear_combination h2
  have h0 : x 0 ≠ 0 := by
    intro h
    refine hx (funext fun j => ?_)
    fin_cases j
    · exact h
    · exact h3.trans (by rw [h, neg_zero]; rfl)
  refine isRegularPolygon_of_psum_eq_zero le_rfl x (injective_of_psum_eq_zero two_pos x ⟨0, h0⟩ ?_) ?_ <;>
  · intro k hk0 hk2
    obtain rfl : k = 1 := by omega
    rw [Fin.sum_univ_two, pow_one, pow_one, h2]

end NR
