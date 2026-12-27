module

public import NRConjecture.Main

@[expose] public section

/-!
# The system of equations `E_1 = … = E_{n-1} = 0`, for every real shift

* `coef m k A y` is the coefficient of `a^k` in `(A + a + b)^m`, where `a b = y` (`coef_expand`).  It is given by the
  recursion in its definition, by the explicit sum of Section 8 of the paper (`coef_eq_sum`, `coef_eq_sum'`), by the
  radial polynomials `G` of `Radial.lean` (`coef_pow_mul_G`) and by an integral (`coef_integral`).
* `potential_expansion` is the Fourier expansion of the potential on the unit circle, for every real `H`, and
  `constOnCircle_iff_E` says that the potential is constant on the circle if and only if `E_1 = … = E_{n-1} = 0`.
* `exists_polynomial_Gk`, `exists_polynomial_Gk'`, `Gk_zero_pos`, `Gk_pos`: for `H ≥ -1` the functions `G_k` are
  polynomials of degree `n - 1 - k` with nonnegative coefficients.
* `E_scale` is the scaling behind the formula `eq:EPhi` of the paper; `coef_contDiff`, `coef_hasDerivAt` and
  `Gk_hasDerivAt` contain the derivatives; `Gk_integral` identifies `r^k G_k(r²)` with the integral `f_k(r)` of the
  formula `eq:fk` in Section 2 of the paper.
-/

open Finset ComplexConjugate

namespace NR

/-- If `a b = y`, then `(A + a + b)^m = coef m 0 A y + ∑_{k ≥ 1} coef m k A y (a^k + b^k)`.
Explicitly `coef m k A y = ∑_l m! / (l! (l+k)! (m-2l-k)!) y^l A^(m-2l-k)`, see `coef_eq_sum`. -/
noncomputable def coef : ℕ → ℕ → ℝ → ℝ → ℝ
  | 0, 0, _, _ => 1
  | 0, _ + 1, _, _ => 0
  | m + 1, 0, A, y => A * coef m 0 A y + 2 * y * coef m 1 A y
  | m + 1, k + 1, A, y => A * coef m (k + 1) A y + coef m k A y + y * coef m (k + 2) A y

/-- `sys g k x = ∑_j x_j^k g_k(|x_j|^2)`: the systems of Lemma 8.1 and of Theorem 1.6 of the paper. -/
noncomputable def sys {n : ℕ} (g : ℕ → ℝ → ℝ) (k : ℕ) (x : Fin n → ℂ) : ℂ :=
  ∑ j, x j ^ k * ((g k (Complex.normSq (x j)) : ℝ) : ℂ)

/-- The function `G_k` with `E_k(x; H) = ∑_j x_j^k G_k(|x_j|^2)`. -/
noncomputable def Gk (n : ℕ) (H : ℝ) (k : ℕ) (y : ℝ) : ℝ := coef (n - 1) k (H + 1 + y) y

/-- `E_k(x; H)`: up to the sign `(-1)^k` the coefficient of `e^{-ikt}` in `∑_j (H + |e^{it} - x_j|^2)^(n-1)`,
see `potential_expansion`. -/
noncomputable def E (n : ℕ) (H : ℝ) (k : ℕ) (x : Fin n → ℂ) : ℂ := sys (Gk n H) k x

/-! ### Part A. The recursion: zeros, signs, values, homogeneity -/

theorem coef_zero_zero (A y : ℝ) : coef 0 0 A y = 1 := rfl

theorem coef_zero_succ (k : ℕ) (A y : ℝ) : coef 0 (k + 1) A y = 0 := rfl

theorem coef_succ_zero (m : ℕ) (A y : ℝ) :
    coef (m + 1) 0 A y = A * coef m 0 A y + 2 * y * coef m 1 A y := rfl

theorem coef_succ_succ (m k : ℕ) (A y : ℝ) :
    coef (m + 1) (k + 1) A y = A * coef m (k + 1) A y + coef m k A y + y * coef m (k + 2) A y := rfl

/-- `coef m k = 0` for `k > m`. -/
theorem coef_eq_zero (A y : ℝ) (m : ℕ) : ∀ k : ℕ, m < k → coef m k A y = 0 := by
  induction m with
  | zero =>
    intro k hk
    cases k with
    | zero => omega
    | succ k => exact coef_zero_succ k A y
  | succ m ih =>
    intro k hk
    cases k with
    | zero => omega
    | succ k =>
      rw [coef_succ_succ, ih (k + 1) (by omega), ih k (by omega), ih (k + 2) (by omega)]
      ring

/-- `coef m m = 1`. -/
theorem coef_self (A y : ℝ) (m : ℕ) : coef m m A y = 1 := by
  induction m with
  | zero => exact coef_zero_zero A y
  | succ m ih =>
    rw [coef_succ_succ, ih, coef_eq_zero A y m (m + 1) (by omega), coef_eq_zero A y m (m + 2) (by omega)]
    ring

theorem coef_nonneg {A y : ℝ} (hA : 0 ≤ A) (hy : 0 ≤ y) (m : ℕ) : ∀ k : ℕ, 0 ≤ coef m k A y := by
  induction m with
  | zero =>
    intro k
    cases k with
    | zero => rw [coef_zero_zero]; exact zero_le_one
    | succ k => exact (coef_zero_succ k A y).ge
  | succ m ih =>
    intro k
    cases k with
    | zero =>
      rw [coef_succ_zero]
      have h0 := ih 0
      have h1 := ih 1
      positivity
    | succ k =>
      rw [coef_succ_succ]
      have h0 := ih k
      have h1 := ih (k + 1)
      have h2 := ih (k + 2)
      positivity

theorem coef_pos {A y : ℝ} (hA : 0 < A) (hy : 0 ≤ y) (m : ℕ) : ∀ k : ℕ, k ≤ m → 0 < coef m k A y := by
  induction m with
  | zero =>
    intro k hk
    obtain rfl : k = 0 := by omega
    rw [coef_zero_zero]; exact zero_lt_one
  | succ m ih =>
    intro k hk
    cases k with
    | zero =>
      rw [coef_succ_zero]
      have h0 := ih 0 (Nat.zero_le m)
      have h1 := coef_nonneg hA.le hy m 1
      positivity
    | succ k =>
      rw [coef_succ_succ]
      have h0 := ih k (by omega)
      have h1 := coef_nonneg hA.le hy m (k + 1)
      have h2 := coef_nonneg hA.le hy m (k + 2)
      positivity

/-- `coef m k A 0 = (m.choose k) A^(m-k)`; both sides are `0` for `k > m`. -/
theorem coef_zero_right (A : ℝ) (m : ℕ) : ∀ k : ℕ, coef m k A 0 = (m.choose k : ℝ) * A ^ (m - k) := by
  induction m with
  | zero =>
    intro k
    cases k with
    | zero => simp [coef_zero_zero]
    | succ k => simp [coef_zero_succ]
  | succ m ih =>
    intro k
    cases k with
    | zero => rw [coef_succ_zero, ih 0]; simp [pow_succ']
    | succ k =>
      rw [coef_succ_succ, ih (k + 1), ih k, Nat.choose_succ_succ]
      rcases lt_or_ge k m with h | h
      · obtain ⟨r, rfl⟩ : ∃ r, m = k + 1 + r := ⟨m - (k + 1), by omega⟩
        rw [show k + 1 + r - (k + 1) = r by omega, show k + 1 + r - k = r + 1 by omega,
          show k + 1 + r + 1 - (k + 1) = r + 1 by omega]
        push_cast
        ring
      · rw [Nat.choose_eq_zero_of_lt (show m < k + 1 by omega), show m + 1 - (k + 1) = m - k by omega]
        push_cast
        ring

/-- Homogeneity: `coef m k (tA) (t²y) = t^(m-k) coef m k A y` for `k ≤ m`. -/
theorem coef_homog (t A y : ℝ) (m k : ℕ) (hk : k ≤ m) :
    coef m k (t * A) (t ^ 2 * y) = t ^ (m - k) * coef m k A y := by
  induction m generalizing k with
  | zero =>
    obtain rfl : k = 0 := by omega
    simp [coef_zero_zero]
  | succ m ih =>
    have key : ∀ k, coef m k (t * A) (t ^ 2 * y) = t ^ (m - k) * coef m k A y := by
      intro k
      rcases le_or_gt k m with h | h
      · exact ih k h
      · rw [coef_eq_zero _ _ m k h, coef_eq_zero _ _ m k h, mul_zero]
    cases k with
    | zero =>
      rw [coef_succ_zero, coef_succ_zero, key 0, key 1]
      cases m with
      | zero => rw [coef_zero_succ]; simp; ring
      | succ m =>
        rw [show m + 1 - 1 = m by omega, show m + 1 - 0 = m + 1 by omega, show m + 1 + 1 - 0 = m + 2 by omega]
        ring
    | succ k =>
      rw [coef_succ_succ, coef_succ_succ, key k, key (k + 1), key (k + 2)]
      rcases Nat.lt_or_ge (k + 1) m with h | h
      · obtain ⟨r, rfl⟩ : ∃ r, m = k + 2 + r := ⟨m - (k + 2), by omega⟩
        rw [show k + 2 + r - (k + 2) = r by omega, show k + 2 + r - (k + 1) = r + 1 by omega,
          show k + 2 + r - k = r + 2 by omega, show k + 2 + r + 1 - (k + 1) = r + 2 by omega]
        ring
      · rw [coef_eq_zero _ _ m (k + 2) (by omega)]
        rcases Nat.lt_or_ge k m with h' | h'
        · obtain rfl : m = k + 1 := by omega
          rw [show k + 1 - (k + 1) = 0 by omega, show k + 1 - k = 1 by omega,
            show k + 1 + 1 - (k + 1) = 1 by omega]
          ring
        · obtain rfl : m = k := by omega
          rw [coef_eq_zero _ _ m (m + 1) (by omega), show m - m = 0 by omega,
            show m + 1 - (m + 1) = 0 by omega]
          ring

/-- Relation with the radial polynomials `G`: `r^m G m k (A/r) = r^k coef m k A (r²)`. -/
theorem coef_pow_mul_G {r : ℝ} (hr : r ≠ 0) (A : ℝ) (m : ℕ) : ∀ k,
    r ^ m * G m k (A / r) = r ^ k * coef m k A (r ^ 2) := by
  obtain ⟨C, hC⟩ : ∃ C, C = A / r := ⟨_, rfl⟩
  have hC' : r * C = A := by rw [hC]; field_simp
  rw [← hC]
  induction m with
  | zero =>
    intro k
    cases k with
    | zero => rw [G_zero_zero, coef_zero_zero, pow_zero]
    | succ k => rw [G_zero_succ, coef_zero_succ, mul_zero, mul_zero]
  | succ m ih =>
    intro k
    cases k with
    | zero =>
      rw [G_succ_zero, coef_succ_zero]
      linear_combination r * C * ih 0 + 2 * r * ih 1 + coef m 0 A (r ^ 2) * hC'
    | succ k =>
      rw [G_succ_succ, coef_succ_succ]
      linear_combination r * C * ih (k + 1) + r * ih k + r * ih (k + 2) +
        r ^ (k + 1) * coef m (k + 1) A (r ^ 2) * hC'

/-- `r^m G m k (C(r)) = r^k G_k(r²)` with `m = n - 1` and `C(r) = cc H r = (H + 1 + r²)/r`. -/
theorem Gk_eq_G {r : ℝ} (hr : r ≠ 0) (H : ℝ) (n k : ℕ) :
    r ^ (n - 1) * G (n - 1) k (cc H r) = r ^ k * Gk n H k (r ^ 2) :=
  coef_pow_mul_G hr _ _ _

/-! ### Part B. The explicit formula -/

/-- The `l`-th term of the sum in `coef_eq_sum`. -/
noncomputable def coefTerm (m k l : ℕ) (A y : ℝ) : ℝ := if 2 * l + k ≤ m then
    (m.factorial : ℝ) / ((l.factorial : ℝ) * ((l + k).factorial : ℝ) * ((m - 2 * l - k).factorial : ℝ)) *
      y ^ l * A ^ (m - 2 * l - k) else 0

theorem coefTerm_eq_zero {m k l : ℕ} (h : m < 2 * l + k) (A y : ℝ) : coefTerm m k l A y = 0 :=
  ite_eq_right (by omega)

theorem coefTerm_of_eq {m k l r : ℕ} (h : m = 2 * l + k + r) (A y : ℝ) : coefTerm m k l A y =
    (m.factorial : ℝ) / ((l.factorial : ℝ) * ((l + k).factorial : ℝ) * (r.factorial : ℝ)) * y ^ l * A ^ r := by
  rw [coefTerm, ite_eq_left (by omega), show m - 2 * l - k = r by omega]

/-- Pascal's rule for trinomial coefficients, `l = 0`, `k ≥ 1`. -/
theorem coefTerm_succ_succ_zero (m k : ℕ) (A y : ℝ) :
    coefTerm (m + 1) (k + 1) 0 A y = A * coefTerm m (k + 1) 0 A y + coefTerm m k 0 A y := by
  rcases Nat.lt_or_ge m k with h | h
  · rw [coefTerm_eq_zero (by omega), coefTerm_eq_zero (by omega), coefTerm_eq_zero (by omega)]; ring
  · obtain ⟨r, rfl⟩ := Nat.exists_eq_add_of_le h
    rw [coefTerm_of_eq (r := r) (by omega), coefTerm_of_eq (r := r) (l := 0) (k := k) (by omega)]
    have h1 : ((k + r + 1).factorial : ℝ) = (k + r + 1) * (k + r).factorial := by
      rw [Nat.factorial_succ]; push_cast; ring
    have h2 : ((0 + (k + 1)).factorial : ℝ) = (k + 1) * k.factorial := by
      rw [zero_add, Nat.factorial_succ]; push_cast; ring
    have h3 : ((0 + k).factorial : ℝ) = k.factorial := by rw [zero_add]
    cases r with
    | zero =>
      rw [coefTerm_eq_zero (by omega), h1, h2, h3]
      field_simp
      push_cast
      ring
    | succ r =>
      rw [coefTerm_of_eq (r := r) (by omega), h1, h2, h3]
      have h4 : ((r + 1).factorial : ℝ) = (r + 1) * r.factorial := by
        rw [Nat.factorial_succ]; push_cast; ring
      rw [h4]
      field_simp
      push_cast
      ring

/-- Pascal's rule for trinomial coefficients, `l ≥ 1`, `k ≥ 1`. -/
theorem coefTerm_succ_succ_succ (m k l : ℕ) (A y : ℝ) :
    coefTerm (m + 1) (k + 1) (l + 1) A y =
      A * coefTerm m (k + 1) (l + 1) A y + coefTerm m k (l + 1) A y + y * coefTerm m (k + 2) l A y := by
  rcases Nat.lt_or_ge m (2 * l + k + 2) with h | h
  · rw [coefTerm_eq_zero (by omega), coefTerm_eq_zero (by omega), coefTerm_eq_zero (by omega),
      coefTerm_eq_zero (by omega)]; ring
  · obtain ⟨r, hr⟩ := Nat.exists_eq_add_of_le h
    rw [coefTerm_of_eq (r := r) (by omega), coefTerm_of_eq (r := r) (l := l + 1) (k := k) (by omega),
      coefTerm_of_eq (r := r) (l := l) (k := k + 2) (by omega)]
    have h1 : ((m + 1).factorial : ℝ) = (2 * l + k + r + 3) * m.factorial := by
      rw [Nat.factorial_succ, hr]; push_cast; ring
    have h2 : ((l + 1 + (k + 1)).factorial : ℝ) = (l + k + 2) * (l + k + 1).factorial := by
      rw [show l + 1 + (k + 1) = l + k + 1 + 1 by ring, Nat.factorial_succ]; push_cast; ring
    have h3 : ((l + (k + 2)).factorial : ℝ) = (l + k + 2) * (l + k + 1).factorial := by
      rw [show l + (k + 2) = l + k + 1 + 1 by ring, Nat.factorial_succ]; push_cast; ring
    have h4 : ((l + 1 + k).factorial : ℝ) = (l + k + 1).factorial := by
      rw [show l + 1 + k = l + k + 1 by ring]
    have h5 : ((l + 1).factorial : ℝ) = (l + 1) * l.factorial := by
      rw [Nat.factorial_succ]; push_cast; ring
    cases r with
    | zero =>
      rw [coefTerm_eq_zero (m := m) (by omega), h1, h2, h3, h4, h5]
      field_simp
      push_cast
      ring
    | succ r =>
      rw [coefTerm_of_eq (r := r) (by omega), h1, h2, h3, h4, h5]
      have h6 : ((r + 1).factorial : ℝ) = (r + 1) * r.factorial := by
        rw [Nat.factorial_succ]; push_cast; ring
      rw [h6]
      field_simp
      push_cast
      ring

/-- Pascal's rule for trinomial coefficients, `l = 0`, `k = 0`. -/
theorem coefTerm_succ_zero_zero (m : ℕ) (A y : ℝ) :
    coefTerm (m + 1) 0 0 A y = A * coefTerm m 0 0 A y := by
  rw [coefTerm_of_eq (r := m + 1) (by omega), coefTerm_of_eq (r := m) (by omega)]
  simp
  field_simp
  ring

/-- Pascal's rule for trinomial coefficients, `l ≥ 1`, `k = 0`. -/
theorem coefTerm_succ_zero_succ (m l : ℕ) (A y : ℝ) :
    coefTerm (m + 1) 0 (l + 1) A y = A * coefTerm m 0 (l + 1) A y + 2 * y * coefTerm m 1 l A y := by
  rcases Nat.lt_or_ge m (2 * l + 1) with h | h
  · rw [coefTerm_eq_zero (by omega), coefTerm_eq_zero (by omega), coefTerm_eq_zero (by omega)]; ring
  · obtain ⟨r, hr⟩ := Nat.exists_eq_add_of_le h
    rw [coefTerm_of_eq (r := r) (by omega), coefTerm_of_eq (r := r) (l := l) (k := 1) (by omega)]
    have h1 : ((m + 1).factorial : ℝ) = (2 * l + r + 2) * m.factorial := by
      rw [Nat.factorial_succ, hr]; push_cast; ring
    have h4 : ((l + 1 + 0).factorial : ℝ) = (l + 1) * l.factorial := by
      rw [add_zero, Nat.factorial_succ]; push_cast; ring
    cases r with
    | zero =>
      rw [coefTerm_eq_zero (m := m) (by omega), h1, h4]
      field_simp
      push_cast
      ring
    | succ r =>
      rw [coefTerm_of_eq (r := r) (by omega), h1, h4]
      have h6 : ((r + 1).factorial : ℝ) = (r + 1) * r.factorial := by
        rw [Nat.factorial_succ]; push_cast; ring
      rw [h6]
      field_simp
      push_cast
      ring

theorem coef_eq_sum_coefTerm (A y : ℝ) (m : ℕ) : ∀ k : ℕ,
    coef m k A y = ∑ l ∈ range (m + 1), coefTerm m k l A y := by
  induction m with
  | zero =>
    intro k
    rw [zero_add, Finset.sum_range_one]
    cases k with
    | zero => rw [coef_zero_zero, coefTerm_of_eq (r := 0) (by omega)]; simp
    | succ k => rw [coef_zero_succ, coefTerm_eq_zero (by omega)]
  | succ m ih =>
    have ih' : ∀ k, coef m k A y = ∑ l ∈ range (m + 2), coefTerm m k l A y := by
      intro k
      rw [Finset.sum_range_succ, ← ih k, coefTerm_eq_zero (by omega), add_zero]
    intro k
    cases k with
    | zero =>
      rw [coef_succ_zero, ih' 0, ih 1, Finset.sum_range_succ' _ (m + 1), Finset.sum_range_succ' _ (m + 1),
        coefTerm_succ_zero_zero, mul_add, Finset.mul_sum, Finset.mul_sum,
        Finset.sum_congr rfl fun l _ => coefTerm_succ_zero_succ m l A y, Finset.sum_add_distrib]
      ring
    | succ k =>
      rw [coef_succ_succ, ih' (k + 1), ih' k, ih (k + 2), Finset.sum_range_succ' _ (m + 1),
        Finset.sum_range_succ' _ (m + 1), Finset.sum_range_succ' _ (m + 1),
        coefTerm_succ_succ_zero, mul_add, Finset.mul_sum, Finset.mul_sum,
        Finset.sum_congr rfl fun l _ => coefTerm_succ_succ_succ m k l A y, Finset.sum_add_distrib,
        Finset.sum_add_distrib]
      ring

/-- The formula for the coefficients that is used in Section 8 of the paper. -/
theorem coef_eq_sum (m k : ℕ) (A y : ℝ) : coef m k A y = ∑ l ∈ range (m + 1), if 2 * l + k ≤ m then
    (m.factorial : ℝ) / ((l.factorial : ℝ) * ((l + k).factorial : ℝ) * ((m - 2 * l - k).factorial : ℝ)) *
      y ^ l * A ^ (m - 2 * l - k) else 0 :=
  coef_eq_sum_coefTerm A y m k

/-- The formula for the coefficients with the summation range `0 ≤ l ≤ (m-k)/2` of the paper. -/
theorem coef_eq_sum' {m k : ℕ} (hk : k ≤ m) (A y : ℝ) : coef m k A y = ∑ l ∈ range ((m - k) / 2 + 1),
    (m.factorial : ℝ) / ((l.factorial : ℝ) * ((l + k).factorial : ℝ) * ((m - 2 * l - k).factorial : ℝ)) *
      y ^ l * A ^ (m - 2 * l - k) := by
  rw [coef_eq_sum, ← Finset.sum_filter]
  refine Finset.sum_congr ?_ fun _ _ => rfl
  ext l
  rw [Finset.mem_filter, Finset.mem_range, Finset.mem_range]
  omega

/-! ### Part C. The Fourier expansion of the potential -/

/-- One factor `a + b` in the expansion of `(A + a + b)^m`, where `a b = y`. -/
theorem coef_step (a b y : ℂ) (h : a * b = y) (g : ℕ → ℂ) (N : ℕ) :
    (a + b) * (g 0 + ∑ k ∈ range N, g (k + 1) * (a ^ (k + 1) + b ^ (k + 1))) =
      2 * y * g 1 + ∑ k ∈ range N, (g k + y * g (k + 2)) * (a ^ (k + 1) + b ^ (k + 1))
        + g N * (a ^ (N + 1) + b ^ (N + 1)) - y * g (N + 1) * (a ^ N + b ^ N) := by
  induction N with
  | zero =>
    rw [Finset.sum_range_zero, Finset.sum_range_zero]
    ring
  | succ N ih =>
    rw [Finset.sum_range_succ, Finset.sum_range_succ]
    linear_combination ih + g (N + 1) * (a ^ N + b ^ N) * h

/-- The expansion of `(A + a + b)^m`, with any number `N ≥ m` of terms. -/
theorem coef_expand_range (a b : ℂ) (A y : ℝ) (h : a * b = y) (m : ℕ) : ∀ N : ℕ, m ≤ N →
    ((A : ℂ) + a + b) ^ m = (coef m 0 A y : ℂ) +
      ∑ k ∈ range N, (coef m (k + 1) A y : ℂ) * (a ^ (k + 1) + b ^ (k + 1)) := by
  induction m with
  | zero =>
    intro N _
    have h0 : ∑ k ∈ range N, (coef 0 (k + 1) A y : ℂ) * (a ^ (k + 1) + b ^ (k + 1)) = 0 :=
      Finset.sum_eq_zero fun k _ => by rw [coef_zero_succ, Complex.ofReal_zero, zero_mul]
    rw [h0, coef_zero_zero, pow_zero, Complex.ofReal_one, add_zero]
  | succ m ih =>
    intro N hN
    have h1 := coef_step a b y h (fun k => (coef m k A y : ℂ)) N
    have h2 : coef m N A y = 0 := coef_eq_zero A y m N (by omega)
    have h3 : coef m (N + 1) A y = 0 := coef_eq_zero A y m (N + 1) (by omega)
    simp only [h2, h3, Complex.ofReal_zero, zero_mul, mul_zero, add_zero, sub_zero] at h1
    have h4 : ∑ k ∈ range N, (coef (m + 1) (k + 1) A y : ℂ) * (a ^ (k + 1) + b ^ (k + 1)) =
        (A : ℂ) * ∑ k ∈ range N, (coef m (k + 1) A y : ℂ) * (a ^ (k + 1) + b ^ (k + 1)) +
        ∑ k ∈ range N, ((coef m k A y : ℂ) + y * (coef m (k + 2) A y : ℂ)) *
          (a ^ (k + 1) + b ^ (k + 1)) := by
      rw [Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [coef_succ_succ]; push_cast; ring
    rw [pow_succ, ih N (by omega), h4, coef_succ_zero]
    push_cast
    linear_combination h1

/-- **The meaning of `coef`.**  If `a b = y`, then
`(A + a + b)^m = coef m 0 A y + ∑_{k=1}^m coef m k A y (a^k + b^k)`. -/
theorem coef_expand (a b : ℂ) (A y : ℝ) (h : a * b = y) (m : ℕ) :
    ((A : ℂ) + a + b) ^ m = (coef m 0 A y : ℂ) +
      ∑ k ∈ Icc 1 m, (coef m k A y : ℂ) * (a ^ k + b ^ k) := by
  rw [coef_expand_range a b A y h m m le_rfl, Finset.range_eq_Ico,
    Finset.sum_Ico_add' (fun k => (coef m k A y : ℂ) * (a ^ k + b ^ k)) 0 m 1]
  rfl

/-- The Fourier expansion of the potential on the unit circle, for every real `H` and all points `x_j`. -/
theorem potential_expansion (n : ℕ) (H : ℝ) (x : Fin n → ℂ) {z : ℂ} (hz : Complex.normSq z = 1) :
    ((potential n H x z : ℝ) : ℂ) = E n H 0 x + ∑ k ∈ Icc 1 (n - 1),
      (-1) ^ k * (E n H k x * conj z ^ k + conj (E n H k x) * z ^ k) := by
  have hz' : z * conj z = 1 := by rw [Complex.mul_conj, hz, Complex.ofReal_one]
  -- one point: `H + |z - x|² = (H + 1 + |x|²) + a + b` with `a = -x z̄`, `b = -x̄ z`, `a b = |x|²`
  have h1 : ∀ j, (((H + Complex.normSq (z - x j)) ^ (n - 1) : ℝ) : ℂ) =
      (Gk n H 0 (Complex.normSq (x j)) : ℂ) + ∑ k ∈ Icc 1 (n - 1), (Gk n H k (Complex.normSq (x j)) : ℂ) *
        ((-(x j * conj z)) ^ k + (-(conj (x j) * z)) ^ k) := by
    intro j
    have hab : -(x j * conj z) * -(conj (x j) * z) = (Complex.normSq (x j) : ℂ) := by
      rw [← Complex.mul_conj]; linear_combination (x j * conj (x j)) * hz'
    have hb : ((H + Complex.normSq (z - x j) : ℝ) : ℂ) =
        ((H + 1 + Complex.normSq (x j) : ℝ) : ℂ) + -(x j * conj z) + -(conj (x j) * z) := by
      push_cast
      rw [← Complex.mul_conj, ← Complex.mul_conj, map_sub]
      linear_combination hz'
    rw [Complex.ofReal_pow, hb, coef_expand _ _ _ _ hab]
    rfl
  rw [potential, Complex.ofReal_sum, Finset.sum_congr rfl fun j _ => h1 j, Finset.sum_add_distrib,
    Finset.sum_comm]
  congr 1
  · simp [E, sys]
  · refine Finset.sum_congr rfl fun k _ => ?_
    simp only [E, sys, map_sum, Finset.sum_mul, ← Finset.sum_add_distrib, Finset.mul_sum, map_mul, map_pow,
      Complex.conj_ofReal]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [neg_pow (x j * conj z), neg_pow (conj (x j) * z), mul_pow, mul_pow]
    ring

/-- For every real `H` the potential is constant on the unit circle if and only if
`E_1 = … = E_{n-1} = 0`. -/
theorem constOnCircle_iff_E (n : ℕ) (H : ℝ) (x : Fin n → ℂ) :
    ConstOnCircle n H x ↔ ∀ k, 1 ≤ k → k ≤ n - 1 → E n H k x = 0 := by
  constructor
  · rintro ⟨c, hc⟩ k hk hkn
    have key := trig_coeff_eq_zero (n - 1) (fun k => (-1) ^ (k + 1) * conj (E n H (k + 1) x))
      (fun k => (-1) ^ (k + 1) * E n H (k + 1) x) (c - E n H 0 x) ?_ (k - 1) (by omega)
    · rw [show k - 1 + 1 = k by omega] at key
      exact (mul_eq_zero.1 key).resolve_left (pow_ne_zero _ (neg_ne_zero.2 one_ne_zero))
    · intro z hz
      have hz1 : Complex.normSq z = 1 := by
        rw [Complex.mul_conj] at hz
        exact_mod_cast hz
      have h1 := potential_expansion n H x hz1
      rw [hc z hz1] at h1
      rw [h1, add_sub_cancel_left, Finset.range_eq_Ico]
      have h2 := Finset.sum_Ico_add' (fun k => (-1) ^ k * (E n H k x * conj z ^ k + conj (E n H k x) * z ^ k))
        0 (n - 1) 1
      refine Eq.trans ?_ h2
      exact Finset.sum_congr rfl fun k _ => by ring
  · intro h
    refine ⟨(E n H 0 x).re, fun z hz => ?_⟩
    have h1 := potential_expansion n H x hz
    rw [Finset.sum_eq_zero, add_zero] at h1
    · rw [← h1, Complex.ofReal_re]
    · intro k hk
      rw [Finset.mem_Icc] at hk
      rw [h k hk.1 hk.2, map_zero, zero_mul, zero_mul, add_zero, mul_zero]

/-- Equivariance: a rotation by `u` multiplies the `k`-th component by `u^k`. -/
theorem sys_rotate {n : ℕ} (g : ℕ → ℝ → ℝ) (k : ℕ) (x : Fin n → ℂ) {u : ℂ} (hu : Complex.normSq u = 1) :
    sys g k (fun j => u * x j) = u ^ k * sys g k x := by
  rw [sys, sys, Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Complex.normSq_mul, hu, one_mul, mul_pow, mul_assoc]

/-- Scaling: for `x = ρ a` and any `s ≠ 0` we have
`E_k(x; H) = ρ^k s^(n-1-k) ∑_j a_j^k coef (n-1) k ((H+1)/s + (ρ²/s) |a_j|²) ((ρ/s)² |a_j|²)`.  With
`s = 1 + H + ρ²` this is the formula `eq:EPhi` of the paper. -/
theorem E_scale {n k : ℕ} (hk : k ≤ n - 1) (H ρ : ℝ) {s : ℝ} (hs : s ≠ 0) (a : Fin n → ℂ) :
    E n H k (fun j => (ρ : ℂ) * a j) = (ρ : ℂ) ^ k * (s : ℂ) ^ (n - 1 - k) *
      sys (fun k y => coef (n - 1) k ((H + 1) / s + ρ ^ 2 / s * y) ((ρ / s) ^ 2 * y)) k a := by
  rw [E, sys, sys, Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  have h1 : Complex.normSq ((ρ : ℂ) * a j) = ρ ^ 2 * Complex.normSq (a j) := by
    rw [Complex.normSq_mul, Complex.normSq_ofReal, sq]
  have h2 : Gk n H k (Complex.normSq ((ρ : ℂ) * a j)) = s ^ (n - 1 - k) *
      coef (n - 1) k ((H + 1) / s + ρ ^ 2 / s * Complex.normSq (a j)) ((ρ / s) ^ 2 * Complex.normSq (a j)) := by
    rw [← coef_homog s _ _ _ _ hk, Gk, h1]
    congr 1 <;> field_simp
  rw [h2]
  push_cast
  ring

/-- The order of the points does not matter. -/
theorem sys_perm {n : ℕ} (g : ℕ → ℝ → ℝ) (k : ℕ) (x : Fin n → ℂ) (σ : Equiv.Perm (Fin n)) :
    sys g k (fun j => x (σ j)) = sys g k x :=
  Equiv.sum_comp σ fun j => x j ^ k * ((g k (Complex.normSq (x j)) : ℝ) : ℂ)

/-! ### Part D. The functions `G_k` as polynomials -/

open Polynomial in
/-- The recursion of `coef` with polynomials: `(coefPoly m k a b)(y) = coef m k (a(y)) (b(y))`. -/
noncomputable def coefPoly : ℕ → ℕ → ℝ[X] → ℝ[X] → ℝ[X]
  | 0, 0, _, _ => 1
  | 0, _ + 1, _, _ => 0
  | m + 1, 0, a, b => a * coefPoly m 0 a b + 2 * b * coefPoly m 1 a b
  | m + 1, k + 1, a, b => a * coefPoly m (k + 1) a b + coefPoly m k a b + b * coefPoly m (k + 2) a b

open Polynomial in
theorem coefPoly_eval (a b : ℝ[X]) (y : ℝ) (m : ℕ) : ∀ k, (coefPoly m k a b).eval y =
    coef m k (a.eval y) (b.eval y) := by
  induction m with
  | zero =>
    intro k
    cases k with
    | zero => rw [coef_zero_zero]; exact eval_one
    | succ k => rw [coef_zero_succ]; exact eval_zero
  | succ m ih =>
    intro k
    cases k with
    | zero =>
      rw [coef_succ_zero, ← ih 0, ← ih 1]
      simp only [coefPoly, eval_add, eval_mul, eval_ofNat]
    | succ k =>
      rw [coef_succ_succ, ← ih (k + 1), ← ih k, ← ih (k + 2)]
      simp only [coefPoly, eval_add, eval_mul]

open Polynomial in
theorem coefPoly_mul_coeff_nonneg {p q : ℝ[X]} (hp : ∀ i, 0 ≤ p.coeff i) (hq : ∀ i, 0 ≤ q.coeff i) (i : ℕ) :
    0 ≤ (p * q).coeff i := by
  rw [coeff_mul]
  exact Finset.sum_nonneg fun u _ => mul_nonneg (hp _) (hq _)

open Polynomial in
theorem coefPoly_coeff_nonneg {a b : ℝ[X]} (ha : ∀ i, 0 ≤ a.coeff i) (hb : ∀ i, 0 ≤ b.coeff i) (m : ℕ) :
    ∀ k i, 0 ≤ (coefPoly m k a b).coeff i := by
  induction m with
  | zero =>
    intro k i
    cases k with
    | zero =>
      show 0 ≤ (1 : ℝ[X]).coeff i
      rw [coeff_one]; split <;> norm_num
    | succ k => exact (coeff_zero i).ge
  | succ m ih =>
    intro k i
    cases k with
    | zero =>
      have h1 := coefPoly_mul_coeff_nonneg ha (ih 0) i
      have h2 := coefPoly_mul_coeff_nonneg hb (ih 1) i
      simp only [coefPoly]
      rw [coeff_add, mul_assoc, coeff_ofNat_mul]
      positivity
    | succ k =>
      have h1 := coefPoly_mul_coeff_nonneg ha (ih (k + 1)) i
      have h2 := ih k i
      have h3 := coefPoly_mul_coeff_nonneg hb (ih (k + 2)) i
      simp only [coefPoly]
      rw [coeff_add, coeff_add]
      positivity

open Polynomial in
theorem coefPoly_eq_zero (a b : ℝ[X]) (m : ℕ) : ∀ k, m < k → coefPoly m k a b = 0 := by
  induction m with
  | zero =>
    intro k hk
    cases k with
    | zero => omega
    | succ k => rfl
  | succ m ih =>
    intro k hk
    cases k with
    | zero => omega
    | succ k =>
      rw [coefPoly, ih (k + 1) (by omega), ih k (by omega), ih (k + 2) (by omega)]
      ring

open Polynomial in
/-- `deg (coefPoly m k a b) ≤ m - k` if `deg a ≤ 1` and `deg b ≤ 2`. -/
theorem coefPoly_natDegree_le {a b : ℝ[X]} (ha : a.natDegree ≤ 1) (hb : b.natDegree ≤ 2) (m : ℕ) :
    ∀ k, (coefPoly m k a b).natDegree ≤ m - k := by
  induction m with
  | zero =>
    intro k
    cases k with
    | zero => exact natDegree_one.le
    | succ k => exact natDegree_zero.le.trans (Nat.zero_le _)
  | succ m ih =>
    have key : ∀ (c : ℝ[X]) (e k d : ℕ), c.natDegree ≤ e → (k ≤ m → e + (m - k) ≤ d) →
        (c * coefPoly m k a b).natDegree ≤ d := by
      intro c e k d hc hd
      rcases le_or_gt k m with h | h
      · exact (natDegree_mul_le_of_le hc (ih k)).trans (hd h)
      · rw [coefPoly_eq_zero a b m k h, mul_zero, natDegree_zero]
        exact Nat.zero_le d
    have hb' : (2 * b).natDegree ≤ 2 := by
      have h := natDegree_mul_le_of_le (natDegree_ofNat (R := ℝ) 2).le hb
      simpa using h
    intro k
    cases k with
    | zero =>
      rw [coefPoly]
      exact natDegree_add_le_of_degree_le (key a 1 0 _ ha (by omega)) (key (2 * b) 2 1 _ hb' (by omega))
    | succ k =>
      rw [coefPoly]
      exact natDegree_add_le_of_degree_le (natDegree_add_le_of_degree_le (key a 1 (k + 1) _ ha (by omega))
        ((ih k).trans (by omega))) (key b 2 (k + 2) _ hb (by omega))

/-- For `H > -1` they are positive at `0`. -/
theorem Gk_zero_pos {n : ℕ} {H : ℝ} (hH : -1 < H) {k : ℕ} (hk : k ≤ n - 1) : 0 < Gk n H k 0 :=
  coef_pos (by linarith) le_rfl _ _ hk

/-- For `H ≥ -1` they are positive on `(0, ∞)`. -/
theorem Gk_pos {n : ℕ} {H : ℝ} (hH : -1 ≤ H) {k : ℕ} (hk : k ≤ n - 1) {y : ℝ} (hy : 0 < y) :
    0 < Gk n H k y :=
  coef_pos (by linarith) hy.le _ _ hk

open Polynomial in
/-- For `H ≥ -1` the functions `G_k` are nonzero polynomials with nonnegative coefficients and
degree at most `n - 1 - k`. -/
theorem exists_polynomial_Gk {n : ℕ} {H : ℝ} (hH : -1 ≤ H) {k : ℕ} (hk : k ≤ n - 1) :
    ∃ P : Polynomial ℝ, (∀ i, 0 ≤ P.coeff i) ∧ P ≠ 0 ∧ P.natDegree ≤ n - 1 - k ∧
      ∀ y, P.eval y = Gk n H k y := by
  have he : ∀ y, (coefPoly (n - 1) k (X + C (H + 1)) X).eval y = Gk n H k y := by
    intro y
    rw [coefPoly_eval, eval_add, eval_X, eval_C, Gk, add_comm y]
  refine ⟨coefPoly (n - 1) k (X + C (H + 1)) X, ?_, ?_, ?_, he⟩
  · refine coefPoly_coeff_nonneg (fun i => ?_) (fun i => ?_) (n - 1) k
    · rw [coeff_add, coeff_X, coeff_C]
      have : 0 ≤ H + 1 := by linarith
      split_ifs <;> linarith
    · rw [coeff_X]; split_ifs <;> norm_num
  · intro h0
    have h1 := he 1
    rw [h0, eval_zero] at h1
    exact (Gk_pos hH hk one_pos).ne h1
  · exact coefPoly_natDegree_le (natDegree_X_add_C _).le (natDegree_X.le.trans one_le_two) _ _

open Polynomial in
theorem coefPoly_coeff_eq_zero (s : ℝ) {m k e : ℕ} (h : m < k + e) :
    (coefPoly m k (X + C s) X).coeff e = 0 := by
  rcases le_or_gt k m with hk | hk
  · refine coeff_eq_zero_of_natDegree_lt (lt_of_le_of_lt (coefPoly_natDegree_le (natDegree_X_add_C _).le
      (natDegree_X.le.trans one_le_two) m k) (by omega))
  · rw [coefPoly_eq_zero _ _ _ _ hk, coeff_zero]

open Polynomial in
/-- The coefficient of `y^(m-k)` in `coef m k (s + y) y` is `m.choose k`. -/
theorem coefPoly_coeff_top (s : ℝ) (m : ℕ) : ∀ k d : ℕ, m = k + d →
    (coefPoly m k (X + C s) X).coeff d = m.choose k := by
  induction m with
  | zero =>
    intro k d h
    obtain rfl : k = 0 := by omega
    obtain rfl : d = 0 := by omega
    show (1 : ℝ[X]).coeff 0 = _
    simp
  | succ m ih =>
    intro k d h
    cases k with
    | zero =>
      obtain rfl : d = m + 1 := by omega
      rw [coefPoly, coeff_add, add_mul, coeff_add, coeff_X_mul, coeff_C_mul, ih 0 m (by omega),
        coefPoly_coeff_eq_zero s (by omega), mul_assoc, coeff_ofNat_mul, coeff_X_mul,
        coefPoly_coeff_eq_zero s (by omega)]
      simp
    | succ k =>
      rw [coefPoly, coeff_add, coeff_add, add_mul, coeff_add, coeff_C_mul, ih k d (by omega),
        coefPoly_coeff_eq_zero s (by omega), Nat.choose_succ_succ]
      cases d with
      | zero =>
        rw [mul_coeff_zero, mul_coeff_zero, coeff_X_zero, Nat.choose_eq_zero_of_lt (show m < k + 1 by omega)]
        simp
      | succ d =>
        rw [coeff_X_mul, coeff_X_mul, ih (k + 1) d (by omega), coefPoly_coeff_eq_zero s (by omega)]
        push_cast; ring

open Polynomial in
/-- The precise form of `exists_polynomial_Gk`, as it is stated in the introduction of the paper: for `H ≥ -1` the
function `G_k` is a polynomial of degree `n - 1 - k` with nonnegative coefficients.  Its leading coefficient is
`(n-1).choose k`. -/
theorem exists_polynomial_Gk' {n : ℕ} {H : ℝ} (hH : -1 ≤ H) {k : ℕ} (hk : k ≤ n - 1) :
    ∃ P : Polynomial ℝ, (∀ i, 0 ≤ P.coeff i) ∧ P.natDegree = n - 1 - k ∧
      P.leadingCoeff = ((n - 1).choose k : ℝ) ∧ ∀ y, P.eval y = Gk n H k y := by
  have h1 := coefPoly_coeff_top (H + 1) (n - 1) k (n - 1 - k) (by omega)
  have h2 : ((n - 1).choose k : ℝ) ≠ 0 := Nat.cast_ne_zero.2 (Nat.choose_pos hk).ne'
  have h3 : (coefPoly (n - 1) k (X + C (H + 1)) X).natDegree = n - 1 - k :=
    natDegree_eq_of_le_of_coeff_ne_zero (coefPoly_natDegree_le (natDegree_X_add_C _).le
      (natDegree_X.le.trans one_le_two) _ _) (by rw [h1]; exact h2)
  refine ⟨coefPoly (n - 1) k (X + C (H + 1)) X, ?_, h3, by rw [leadingCoeff, h3, h1], fun y => ?_⟩
  · refine coefPoly_coeff_nonneg (fun i => ?_) (fun i => ?_) (n - 1) k
    · rw [coeff_add, coeff_X, coeff_C]
      have : 0 ≤ H + 1 := by linarith
      split_ifs <;> linarith
    · rw [coeff_X]; split_ifs <;> norm_num
  · rw [coefPoly_eval, eval_add, eval_X, eval_C, Gk, add_comm y]

/-! ### Part E. Smoothness and derivatives -/

/-- `(A, y) ↦ coef m k A y` is a polynomial, hence continuous. -/
theorem coef_continuous (m : ℕ) : ∀ k, Continuous fun p : ℝ × ℝ => coef m k p.1 p.2 := by
  induction m with
  | zero =>
    intro k
    cases k with
    | zero => exact continuous_const
    | succ k => exact continuous_const
  | succ m ih =>
    intro k
    cases k with
    | zero =>
      exact (continuous_fst.mul (ih 0)).add ((continuous_const.mul continuous_snd).mul (ih 1))
    | succ k =>
      exact ((continuous_fst.mul (ih (k + 1))).add (ih k)).add (continuous_snd.mul (ih (k + 2)))

/-- `(A, y) ↦ coef m k A y` is a polynomial, hence infinitely differentiable. -/
theorem coef_contDiff {N : WithTop ℕ∞} (m : ℕ) : ∀ k, ContDiff ℝ N fun p : ℝ × ℝ => coef m k p.1 p.2 := by
  induction m with
  | zero =>
    intro k
    cases k with
    | zero => exact contDiff_const
    | succ k => exact contDiff_const
  | succ m ih =>
    intro k
    cases k with
    | zero =>
      exact (contDiff_fst.mul (ih 0)).add ((contDiff_const.mul contDiff_snd).mul (ih 1))
    | succ k =>
      exact ((contDiff_fst.mul (ih (k + 1))).add (ih k)).add (contDiff_snd.mul (ih (k + 2)))

/-- The identity `a d/da (A + a + y/a)^(m+1) = (m+1) (a - y/a) (A + a + y/a)^m`, coefficient of `a^(k+1)`. -/
theorem coef_succ_mul (A y : ℝ) (m : ℕ) : ∀ k : ℕ,
    ((k : ℝ) + 1) * coef (m + 1) (k + 1) A y = ((m : ℝ) + 1) * (coef m k A y - y * coef m (k + 2) A y) := by
  induction m with
  | zero =>
    intro k
    rw [coef_succ_succ]
    cases k with
    | zero => rw [coef_zero_succ, coef_zero_succ, coef_zero_zero]; push_cast; ring
    | succ k => rw [coef_zero_succ, coef_zero_succ, coef_zero_succ]; ring
  | succ m ih =>
    intro k
    rw [coef_succ_succ]
    have h1 := ih k
    have h2 := ih (k + 1)
    rw [coef_succ_succ m (k + 1), coef_succ_succ m k] at *
    cases k with
    | zero =>
      rw [coef_succ_zero] at *
      push_cast at *
      linear_combination A * h1 + y * h2
    | succ k =>
      have h0 := ih k
      rw [coef_succ_succ m k] at *
      push_cast at *
      linear_combination A * h1 + h0 + y * h2

/-- Chain rule: `∂/∂A coef (m+1) k = (m+1) coef m k` and `∂/∂y coef (m+1) k = (m+1) coef m (k+1)`. -/
theorem coef_hasDerivAt {A Y : ℝ → ℝ} {A' Y' t : ℝ} (hA : HasDerivAt A A' t) (hY : HasDerivAt Y Y' t) (m : ℕ) :
    ∀ k : ℕ, HasDerivAt (fun t => coef (m + 1) k (A t) (Y t))
      (((m : ℝ) + 1) * (A' * coef m k (A t) (Y t) + Y' * coef m (k + 1) (A t) (Y t))) t := by
  induction m with
  | zero =>
    intro k
    cases k with
    | zero =>
      have h : (fun t => coef (0 + 1) 0 (A t) (Y t)) = A := by
        funext t; rw [coef_succ_zero, coef_zero_zero, coef_zero_succ]; ring
      rw [h, coef_zero_zero, coef_zero_succ]
      convert hA using 1
      push_cast; ring
    | succ k =>
      have h : (fun t => coef (0 + 1) (k + 1) (A t) (Y t)) = fun _ => coef 0 k 0 0 := by
        funext t; rw [coef_succ_succ, coef_zero_succ, coef_zero_succ]
        cases k with
        | zero => rw [coef_zero_zero, coef_zero_zero]; ring
        | succ k => rw [coef_zero_succ, coef_zero_succ]; ring
      rw [h, coef_zero_succ, coef_zero_succ]
      convert hasDerivAt_const t (coef 0 k 0 0) using 1
      ring
  | succ m ih =>
    intro k
    cases k with
    | zero =>
      refine ((hA.mul (ih 0)).add ((hY.const_mul 2).mul (ih 1))).congr_deriv ?_
      have h1 := coef_succ_mul (A t) (Y t) m 0
      rw [coef_succ_succ] at h1 ⊢
      rw [coef_succ_zero]
      push_cast at h1 ⊢
      linear_combination Y' * h1
    | succ k =>
      refine (((hA.mul (ih (k + 1))).add (ih k)).add (hY.mul (ih (k + 2)))).congr_deriv ?_
      rw [coef_succ_succ m k, coef_succ_succ m (k + 1)]
      push_cast
      ring

/-- The derivative of `G_k`; it is nonnegative on `[0, ∞)` if `H ≥ -1`, see `Gk_deriv_nonneg`. -/
theorem Gk_hasDerivAt (n : ℕ) (H : ℝ) (k : ℕ) (y : ℝ) : HasDerivAt (Gk n H k)
    (((n - 1 : ℕ) : ℝ) * (coef (n - 2) k (H + 1 + y) y + coef (n - 2) (k + 1) (H + 1 + y) y)) y := by
  rcases Nat.lt_or_ge n 2 with h | h
  · have h0 : n - 1 = 0 := by omega
    have h1 : Gk n H k = fun _ => coef 0 k 0 0 := by
      funext y
      rw [Gk, h0]
      cases k with
      | zero => rw [coef_zero_zero, coef_zero_zero]
      | succ k => rw [coef_zero_succ, coef_zero_succ]
    rw [h1, h0, Nat.cast_zero, zero_mul]
    exact hasDerivAt_const y _
  · obtain ⟨m, rfl⟩ : ∃ m, n = m + 2 := ⟨n - 2, by omega⟩
    refine (coef_hasDerivAt ((hasDerivAt_id y).const_add (H + 1)) (hasDerivAt_id y) m k).congr_deriv ?_
    rw [show m + 2 - 1 = m + 1 by omega, show m + 2 - 2 = m by omega, one_mul, one_mul]
    push_cast
    rfl

theorem Gk_deriv_nonneg {n : ℕ} {H : ℝ} (hH : -1 ≤ H) (k : ℕ) {y : ℝ} (hy : 0 ≤ y) :
    0 ≤ ((n - 1 : ℕ) : ℝ) * (coef (n - 2) k (H + 1 + y) y + coef (n - 2) (k + 1) (H + 1 + y) y) :=
  mul_nonneg (Nat.cast_nonneg _)
    (add_nonneg (coef_nonneg (by linarith) hy _ _) (coef_nonneg (by linarith) hy _ _))

/-- For `H ≥ -1` the functions `G_k` are nondecreasing on `[0, ∞)`. -/
theorem Gk_monotoneOn (n : ℕ) {H : ℝ} (hH : -1 ≤ H) (k : ℕ) : MonotoneOn (Gk n H k) (Set.Ici 0) := by
  refine monotoneOn_of_deriv_nonneg (convex_Ici 0)
    (fun y _ => (Gk_hasDerivAt n H k y).continuousAt.continuousWithinAt)
    (fun y _ => (Gk_hasDerivAt n H k y).differentiableAt.differentiableWithinAt) fun y hy => ?_
  rw [interior_Ici] at hy
  rw [(Gk_hasDerivAt n H k y).deriv]
  exact Gk_deriv_nonneg hH k (le_of_lt hy)

/-! ### Part F. The integral formula of Section 2 of the paper -/

/-- `(A - 2 r cos ψ)^m` as a cosine polynomial, for all real `A`, `r`. -/
theorem coef_expand_cos (A r ψ : ℝ) (m : ℕ) : (A - 2 * r * Real.cos ψ) ^ m =
    coef m 0 A (r ^ 2) + ∑ k ∈ Icc 1 m, coef m k A (r ^ 2) * ((-r) ^ k * (2 * Real.cos (k * ψ))) := by
  have hpow : ∀ (k : ℕ) (s : ℂ), (-(r : ℂ) * Complex.exp (s * Complex.I)) ^ k =
      (-(r : ℂ)) ^ k * Complex.exp (k * s * Complex.I) := by
    intro k s
    rw [mul_pow, ← Complex.exp_natCast_mul]
    congr 2; ring
  have hab : -(r : ℂ) * Complex.exp (ψ * Complex.I) * (-(r : ℂ) * Complex.exp (-ψ * Complex.I)) =
      ((r ^ 2 : ℝ) : ℂ) := by
    have h : Complex.exp (ψ * Complex.I) * Complex.exp (-ψ * Complex.I) = 1 := by
      rw [← Complex.exp_add, ← Complex.exp_zero]; congr 1; ring
    push_cast
    linear_combination (r : ℂ) ^ 2 * h
  have hcos : ∀ s : ℂ, Complex.exp (s * Complex.I) + Complex.exp (-s * Complex.I) = 2 * Complex.cos s := by
    intro s; rw [Complex.two_cos]
  have h1 := coef_expand _ _ A _ hab m
  have h2 : (A : ℂ) + -(r : ℂ) * Complex.exp (ψ * Complex.I) + -(r : ℂ) * Complex.exp (-ψ * Complex.I) =
      ((A - 2 * r * Real.cos ψ : ℝ) : ℂ) := by
    push_cast
    linear_combination (-(r : ℂ)) * hcos ψ
  rw [h2] at h1
  apply Complex.ofReal_injective
  rw [Complex.ofReal_pow, h1]
  push_cast
  congr 1
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [hpow, hpow, ← mul_add, show (k : ℂ) * -(ψ : ℂ) * Complex.I = -((k : ℂ) * ψ) * Complex.I by ring, hcos]

theorem coef_integral_cos {l : ℤ} (hl : l ≠ 0) : ∫ ψ in (0 : ℝ)..(2 * Real.pi), Real.cos (l * ψ) = 0 := by
  have hl' : (l : ℝ) ≠ 0 := Int.cast_ne_zero.2 hl
  have h1 : ∀ ψ ∈ Set.uIcc (0 : ℝ) (2 * Real.pi), HasDerivAt (fun ψ => Real.sin (l * ψ) / l) (Real.cos (l * ψ)) ψ := by
    intro ψ _
    have h := (((hasDerivAt_id ψ).const_mul (l : ℝ)).sin).div_const (l : ℝ)
    refine h.congr_deriv ?_
    simp only [id]
    field_simp
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt h1 (Continuous.intervalIntegrable (by fun_prop) _ _)]
  have h2 : Real.sin (l * (2 * Real.pi)) = 0 := by
    rw [show (l : ℝ) * (2 * Real.pi) = ((2 * l : ℤ) : ℝ) * Real.pi by push_cast; ring]
    exact Real.sin_int_mul_pi _
  rw [h2]
  simp

/-- Orthogonality of the cosines. -/
theorem coef_integral_cos_mul_cos {j : ℕ} (hj : 1 ≤ j) (k : ℕ) :
    ∫ ψ in (0 : ℝ)..(2 * Real.pi), Real.cos (j * ψ) * Real.cos (k * ψ) = if j = k then Real.pi else 0 := by
  have h1 : ∀ ψ : ℝ, Real.cos (j * ψ) * Real.cos (k * ψ) =
      1 / 2 * Real.cos (((j - k : ℤ) : ℝ) * ψ) + 1 / 2 * Real.cos (((j + k : ℤ) : ℝ) * ψ) := by
    intro ψ
    push_cast
    rw [sub_mul, add_mul, Real.cos_sub, Real.cos_add]
    ring
  rw [intervalIntegral.integral_congr fun ψ _ => h1 ψ,
    intervalIntegral.integral_add (Continuous.intervalIntegrable (by fun_prop) _ _)
      (Continuous.intervalIntegrable (by fun_prop) _ _),
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
    coef_integral_cos (l := j + k) (by omega)]
  split_ifs with h
  · subst h
    simp
  · rw [coef_integral_cos (l := j - k) (by omega)]
    simp

/-- `coef m k A (r²)` as a Fourier coefficient. -/
theorem coef_integral (A r : ℝ) (m k : ℕ) :
    ∫ ψ in (0 : ℝ)..(2 * Real.pi), (A - 2 * r * Real.cos ψ) ^ m * Real.cos (k * ψ) =
      2 * Real.pi * ((-r) ^ k * coef m k A (r ^ 2)) := by
  have h1 : ∀ ψ : ℝ, (A - 2 * r * Real.cos ψ) ^ m * Real.cos (k * ψ) = coef m 0 A (r ^ 2) * Real.cos (k * ψ) +
      ∑ j ∈ Icc 1 m, (coef m j A (r ^ 2) * ((-r) ^ j * 2)) * (Real.cos (j * ψ) * Real.cos (k * ψ)) := by
    intro ψ
    rw [coef_expand_cos, add_mul, Finset.sum_mul]
    congr 1
    exact Finset.sum_congr rfl fun j _ => by ring
  rw [intervalIntegral.integral_congr fun ψ _ => h1 ψ,
    intervalIntegral.integral_add (Continuous.intervalIntegrable (by fun_prop) _ _)
      (Continuous.intervalIntegrable (by fun_prop) _ _),
    intervalIntegral.integral_finsetSum fun j _ => Continuous.intervalIntegrable (by fun_prop) _ _,
    intervalIntegral.integral_const_mul]
  have h2 : ∀ j ∈ Icc 1 m, ∫ ψ in (0 : ℝ)..(2 * Real.pi), (coef m j A (r ^ 2) * ((-r) ^ j * 2)) *
      (Real.cos (j * ψ) * Real.cos (k * ψ)) =
      if j = k then (coef m j A (r ^ 2) * ((-r) ^ j * 2)) * Real.pi else 0 := by
    intro j hj
    rw [intervalIntegral.integral_const_mul, coef_integral_cos_mul_cos (Finset.mem_Icc.1 hj).1]
    split_ifs <;> simp
  rw [Finset.sum_congr rfl h2, Finset.sum_ite_eq']
  rcases Nat.eq_zero_or_pos k with rfl | hk
  · simp
    ring
  · have h3 : ∫ ψ in (0 : ℝ)..(2 * Real.pi), Real.cos (k * ψ) = 0 := by
      have := coef_integral_cos (l := (k : ℤ)) (by omega)
      simpa using this
    rw [h3]
    by_cases hkm : k ≤ m
    · rw [ite_eq_left (Finset.mem_Icc.2 ⟨hk, hkm⟩)]; ring
    · rw [ite_eq_right (fun h => hkm (Finset.mem_Icc.1 h).2), coef_eq_zero A (r ^ 2) m k (by omega)]; ring

/-- `r^k G_k(r²)` is the radial function `f_k(r)` of the paper (formula `eq:fk` with `p = n - 1`), for every real `H`
and every real `r`. -/
theorem Gk_integral (n : ℕ) (H r : ℝ) (k : ℕ) : r ^ k * Gk n H k (r ^ 2) = (-1) ^ k / (2 * Real.pi) *
    ∫ ψ in (0 : ℝ)..(2 * Real.pi), (H + 1 + r ^ 2 - 2 * r * Real.cos ψ) ^ (n - 1) * Real.cos (k * ψ) := by
  rw [coef_integral, Gk, neg_pow r]
  have h1 : ((-1 : ℝ) ^ k) * (-1) ^ k = 1 := by rw [← mul_pow]; simp
  have h2 : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp
  linear_combination (-(r ^ k * coef (n - 1) k (H + 1 + r ^ 2) (r ^ 2))) * h1

end NR
