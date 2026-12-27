module

public import NRConjecture.Approx
public import NRConjecture.PosDef

@[expose] public section

/-!
# Fejér sums of products of the functions `κ`

`fsum_prod_nonneg`: let `m ≥ 8` and let `F(x)` be the product of at least two functions `κ_x(C) = kap m C x` with `0 < C ≤ 4`.  Then
`F(0) + 2 ∑_{k=1}^m (1 - k/(m+1)) F(k) cos (kθ) ≥ 0` for all real `θ`.

The criterion `posdef_of_deriv` is applied to `a(x) = (n - x) F(x)`, `n = m + 1`, and `μ = ∑ (1 + C/2)/(2 m²)` (sum over the factors).  There are
explicit functions with `F' = -2 x E`, `E' = -2 x D` (Part C), so that `a' = -φ - 2 μ x a` with `φ = F + 2 x (n - x) (E - μ F)`, and one has
to show that `P = -φ'/2 = x E - (n - 2x) (E - μ F) + 2 x² (n - x) (D - μ E)` is nonnegative on `(0, m)`.

Notation: `y = x/m`, `ξ = 1 - y²`, `ν = n/m ≤ 9/8`, and for each factor `r = C/2`, `S = Z/(2m) = √(1 - (1 - r²) y²)`, `σ = 1 + r/S`.  With the
sums `s`, `M`, `q` of the numbers `σ`, `1 + r`, `σ² (3 - σ)` over all factors one gets `P = F/(2 m ξ) · Ω`,
`Ω = y s - (ν - 2y) (s - M ξ) + y² (ν - y) ((s² - q)/ξ - M s)`.

This is the sum of the forms `Ω₁` of the single factors and of nonnegative mixed terms.  Every factor satisfies (Part A)
`0 ≤ σ - (1 + r) ξ ≤ (9/8) y² σ`, `1 + r ≤ (3/2) σ`, and for `A = (1 - (r/S)²)/ξ + 1 + r` one has `A ≤ 8/3` if `y² ≤ 1/3`, and
`A ≤ 1/ξ + 3/2` if `y² ≥ 1/3`.  Since `Ω₁ = y σ - (ν - 2y) (σ - (1 + r) ξ) - y² (ν - y) σ A`, this gives (Part B)
* for `y² ≤ 1/3`: `Ω₁ ≥ y σ (1 - (9/8) (ν - 2y)⁺ y - (8/3) y (ν - y)) ≥ 0`;
* for `y² ≥ 1/3`, where `2y ≥ ν` and `1/ξ ≥ 3/2`: `Ω₁` and half of the mixed terms with the other factors are together at least
  `y σ (1 - 3 y (ν - y)) ≥ 0`.
A single factor is not sufficient in the second case: there `Ω₁` is negative for small `C` near `x = m`.
-/

open Finset

namespace NR

/-! ### Part A. One factor -/

/-- The position of `S = √(1 - (1 - r²) y²)` with respect to `1` and `r`. -/
theorem prod_rS_cases {y r S : ℝ} (hy1 : y ^ 2 < 1) (hr : 0 < r) (hS : 0 < S)
    (hS2 : S ^ 2 = 1 - (1 - r ^ 2) * y ^ 2) :
    r ≤ 1 ∧ r ≤ S ∧ S ≤ 1 ∨ 1 ≤ r ∧ 1 ≤ S ∧ S ≤ r := by
  have hy : 0 ≤ y ^ 2 := sq_nonneg y
  rcases le_total r 1 with h | h
  · have h1 : 0 ≤ 1 - r ^ 2 := by nlinarith
    refine Or.inl ⟨h, ?_, ?_⟩
    · refine le_of_sq_le_sq ?_ hS.le
      nlinarith [mul_nonneg h1 (sub_nonneg.2 hy1.le)]
    · refine le_of_sq_le_sq ?_ zero_le_one
      nlinarith [mul_nonneg h1 hy]
  · have h1 : 0 ≤ r ^ 2 - 1 := by nlinarith
    refine Or.inr ⟨h, ?_, ?_⟩
    · refine le_of_sq_le_sq ?_ hS.le
      nlinarith [mul_nonneg h1 hy]
    · refine le_of_sq_le_sq ?_ hr.le
      nlinarith [mul_nonneg h1 (sub_nonneg.2 hy1.le)]

/-- `0 ≤ σ - (1 + r) (1 - y²) ≤ (9/8) y² σ`: the quotient by `y² σ` is `(1 + r) (1 + S - r)/(1 + S)`. -/
theorem prod_t_bounds {y r S : ℝ} (hy1 : y ^ 2 < 1) (hr : 0 < r) (hr2 : r ≤ 2) (hS : 0 < S)
    (hS2 : S ^ 2 = 1 - (1 - r ^ 2) * y ^ 2) :
    0 ≤ 1 + r / S - (1 + r) * (1 - y ^ 2) ∧ 1 + r / S - (1 + r) * (1 - y ^ 2) ≤ 9 / 8 * y ^ 2 * (1 + r / S) := by
  have hc : 0 < r / S := div_pos hr hS
  have hS1 : 0 < 1 + S := by linarith
  have ht : 1 + r / S - (1 + r) * (1 - y ^ 2) = y ^ 2 * (1 + r / S) * ((1 + r) * (1 + S - r) / (1 + S)) := by
    have h : (1 + r) * y ^ 2 * (1 - r) = 1 - S ^ 2 := by rw [hS2]; ring
    field_simp
    linear_combination -r * h
  have h0 : 0 ≤ y ^ 2 * (1 + r / S) := by positivity
  have hw : 0 ≤ (1 + r) * (1 + S - r) / (1 + S) ∧ (1 + r) * (1 + S - r) / (1 + S) ≤ 9 / 8 := by
    rw [div_le_iff₀ hS1]
    rcases prod_rS_cases hy1 hr hS hS2 with ⟨h1, h2, h3⟩ | ⟨h1, h2, h3⟩
    · refine ⟨div_nonneg (mul_nonneg (by linarith) (by linarith)) hS1.le, ?_⟩
      nlinarith [sq_nonneg (r - S / 2), mul_nonneg (sub_nonneg.2 h3) (show 0 ≤ 1 + 2 * S by linarith)]
    · refine ⟨div_nonneg (mul_nonneg (by linarith) (by linarith)) hS1.le, ?_⟩
      nlinarith [mul_nonneg hr.le (sub_nonneg.2 h3)]
  rw [ht]
  refine ⟨mul_nonneg h0 hw.1, ?_⟩
  calc y ^ 2 * (1 + r / S) * ((1 + r) * (1 + S - r) / (1 + S)) ≤ y ^ 2 * (1 + r / S) * (9 / 8) :=
        mul_le_mul_of_nonneg_left hw.2 h0
    _ = 9 / 8 * y ^ 2 * (1 + r / S) := by ring

/-- `1 + r ≤ (3/2) σ`. -/
theorem prod_M_le {y r S : ℝ} (hy1 : y ^ 2 < 1) (hr : 0 < r) (hr2 : r ≤ 2) (hS : 0 < S)
    (hS2 : S ^ 2 = 1 - (1 - r ^ 2) * y ^ 2) : 1 + r ≤ 3 / 2 * (1 + r / S) := by
  rcases prod_rS_cases hy1 hr hS hS2 with ⟨h1, h2, h3⟩ | ⟨h1, h2, h3⟩
  · have h : r ≤ r / S := by
      rw [le_div_iff₀ hS]
      nlinarith
    linarith
  · have h : 1 ≤ r / S := by rwa [le_div_iff₀ hS, one_mul]
    linarith

/-- `A = (1 - (r/S)²)/(1 - y²) + 1 + r` is at most `8/3` if `y² ≤ 1/3`. -/
theorem prod_A_le_const {y r S : ℝ} (hy : y ^ 2 ≤ 1 / 3) (hr : 0 < r) (hr2 : r ≤ 2) (hS : 0 < S)
    (hS2 : S ^ 2 = 1 - (1 - r ^ 2) * y ^ 2) : (1 - (r / S) ^ 2) / (1 - y ^ 2) + (1 + r) ≤ 8 / 3 := by
  have hξ : 0 < 1 - y ^ 2 := by linarith
  have hA : (1 - (r / S) ^ 2) / (1 - y ^ 2) = (1 - r ^ 2) / S ^ 2 := by
    rw [div_eq_div_iff hξ.ne' (by positivity)]
    field_simp
    rw [hS2]; ring
  have h : (1 - r ^ 2) / S ^ 2 ≤ 5 / 3 - r := by
    rw [div_le_iff₀ (by positivity), hS2]
    rcases le_total r 1 with h1 | h1
    · -- `9 ((5/3 - r) (1 - (1 - r²)/3) - (1 - r²)) = (1 - 3r)² + 2r² + 3r² (1 - r)`
      have h3 : 0 ≤ (5 / 3 - r) * (1 - r ^ 2) := mul_nonneg (by linarith) (by nlinarith)
      have h4 := mul_le_mul_of_nonneg_left hy h3
      linarith [sq_nonneg (1 - 3 * r), sq_nonneg r, mul_nonneg (sq_nonneg r) (sub_nonneg.2 h1)]
    · have h2 : 0 ≤ r ^ 2 - 1 := by nlinarith
      have h3 : 0 ≤ (2 - r) * ((r ^ 2 - 1) * y ^ 2) := mul_nonneg (by linarith) (mul_nonneg h2 (sq_nonneg y))
      have h4 := mul_le_mul_of_nonneg_left hy h2
      linarith [sq_nonneg (r - 1)]
  rw [hA]
  linarith

/-- `A = (1 - (r/S)²)/(1 - y²) + 1 + r` is at most `1/(1 - y²) + 3/2` if `y² ≥ 1/3`. -/
theorem prod_A_le {y r S : ℝ} (hy : 1 / 3 ≤ y ^ 2) (hy1 : y ^ 2 < 1) (hr : 0 < r) (hr2 : r ≤ 2) (hS : 0 < S)
    (hS2 : S ^ 2 = 1 - (1 - r ^ 2) * y ^ 2) :
    (1 - (r / S) ^ 2) / (1 - y ^ 2) + (1 + r) ≤ 1 / (1 - y ^ 2) + 3 / 2 := by
  have hξ : 0 < 1 - y ^ 2 := by linarith
  have h : r - 1 / 2 ≤ (r / S) ^ 2 / (1 - y ^ 2) := by
    rw [le_div_iff₀ hξ]
    rcases prod_rS_cases hy1 hr hS hS2 with ⟨h1, h2, h3⟩ | ⟨h1, h2, h3⟩
    · have h4 : r ≤ r / S := by
        rw [le_div_iff₀ hS]
        nlinarith
      nlinarith [sq_nonneg (r - 1 / 2), mul_nonneg (sq_nonneg (r / S)) (sq_nonneg y), pow_le_pow_left₀ hr.le h4 2]
    · have h4 : 1 ≤ r / S := by rwa [le_div_iff₀ hS, one_mul]
      nlinarith
  rw [sub_div]
  linarith

/-! ### Part B. The normalised form -/

/-- The form `Ω`, a function of the sums `s`, `M`, `q` over the factors. -/
noncomputable def prod_om (y ν s M q : ℝ) : ℝ :=
  y * s - (ν - 2 * y) * (s - M * (1 - y ^ 2)) + y ^ 2 * (ν - y) * ((s ^ 2 - q) / (1 - y ^ 2) - M * s)

/-- Half of the mixed term of `Ω`. -/
noncomputable def prod_mix (y ν s M s' M' : ℝ) : ℝ :=
  y ^ 2 * (ν - y) * (s * s' / (1 - y ^ 2) - (M * s' + M' * s) / 2)

theorem prod_om_add (y ν s M q s' M' q' : ℝ) :
    prod_om y ν (s + s') (M + M') (q + q') =
      prod_om y ν s M q + prod_om y ν s' M' q' + 2 * prod_mix y ν s M s' M' := by
  unfold prod_om prod_mix
  ring

theorem prod_mix_comm (y ν s M s' M' : ℝ) : prod_mix y ν s M s' M' = prod_mix y ν s' M' s M := by
  unfold prod_mix
  ring

theorem prod_mix_nonneg {y ν s M s' M' : ℝ} (hy1 : y ^ 2 < 1) (hν : y ≤ ν) (hs : 0 ≤ s) (hs' : 0 ≤ s')
    (h : M * (1 - y ^ 2) ≤ s) (h' : M' * (1 - y ^ 2) ≤ s') : 0 ≤ prod_mix y ν s M s' M' := by
  have hξ : 0 < 1 - y ^ 2 := by linarith
  refine mul_nonneg (mul_nonneg (sq_nonneg y) (by linarith)) ?_
  rw [sub_nonneg, le_div_iff₀ hξ]
  nlinarith [mul_le_mul_of_nonneg_right h hs', mul_le_mul_of_nonneg_right h' hs]

/-- The form `Ω₁` of one factor plus half of the mixed term with the other factors (sums `s`, `M`) is nonnegative. -/
theorem prod_om_half {y ν r S s M : ℝ} (hy0 : 0 ≤ y) (hy1 : y < 1) (hν1 : 1 ≤ ν) (hν : ν ≤ 9 / 8) (hr : 0 < r)
    (hr2 : r ≤ 2) (hS : 0 < S) (hS2 : S ^ 2 = 1 - (1 - r ^ 2) * y ^ 2) (hs : 1 ≤ s) (hsM : M * (1 - y ^ 2) ≤ s)
    (hMs : M ≤ 3 / 2 * s) :
    0 ≤ prod_om y ν (1 + r / S) (1 + r) ((1 + r / S) ^ 2 * (3 - (1 + r / S))) +
      prod_mix y ν (1 + r / S) (1 + r) s M := by
  have hy2 : y ^ 2 < 1 := by nlinarith
  have hξ : 0 < 1 - y ^ 2 := by linarith
  have hc : 0 < r / S := div_pos hr hS
  obtain ⟨ht0, ht1⟩ := prod_t_bounds hy2 hr hr2 hS hS2
  have hM := prod_M_le hy2 hr hr2 hS hS2
  have hA : 1 / 3 ≤ y ^ 2 → (1 - (r / S) ^ 2) / (1 - y ^ 2) + (1 + r) ≤ 1 / (1 - y ^ 2) + 3 / 2 := fun h =>
    prod_A_le h hy2 hr hr2 hS hS2
  have hA0 : y ^ 2 ≤ 1 / 3 → (1 - (r / S) ^ 2) / (1 - y ^ 2) + (1 + r) ≤ 8 / 3 := fun h =>
    prod_A_le_const h hr hr2 hS hS2
  have h1 : prod_om y ν (1 + r / S) (1 + r) ((1 + r / S) ^ 2 * (3 - (1 + r / S))) =
      y * (1 + r / S) - (ν - 2 * y) * (1 + r / S - (1 + r) * (1 - y ^ 2)) -
        y ^ 2 * (ν - y) * (1 + r / S) * ((1 - (r / S) ^ 2) / (1 - y ^ 2) + (1 + r)) := by
    unfold prod_om
    ring
  generalize (1 - (r / S) ^ 2) / (1 - y ^ 2) + (1 + r) = A at hA hA0 h1
  generalize ht : 1 + r / S - (1 + r) * (1 - y ^ 2) = t at ht0 ht1 h1
  have hσ : 0 < 1 + r / S := by linarith
  have hyσ : 0 ≤ y * (1 + r / S) := mul_nonneg hy0 hσ.le
  have hB : 0 ≤ y ^ 2 * (ν - y) := mul_nonneg (sq_nonneg y) (by linarith)
  -- `y (ν - y) ≤ (ν/2)² ≤ 81/256 < 1/3`
  have hq : 0 ≤ y * (1 + r / S) * (1 - 3 * (y * (ν - y))) :=
    mul_nonneg hyσ (by linarith [sq_nonneg (ν - 2 * y), mul_nonneg (sub_nonneg.2 hν) (sub_nonneg.2 hν1)])
  rcases le_total (y ^ 2) (1 / 3) with hy | hy
  · -- the form of the single factor is nonnegative
    refine add_nonneg ?_ (prod_mix_nonneg hy2 (by linarith) hσ.le (by linarith) (by linarith) hsM)
    have h2 := mul_le_mul_of_nonneg_left (hA0 hy) (mul_nonneg hB hσ.le)
    rw [h1]
    rcases le_total (2 * y) ν with h | h
    · have h3 := mul_le_mul_of_nonneg_left ht1 (sub_nonneg.2 h)
      have h4 : 0 ≤ 1 - 91 / 24 * ν * y + 59 / 12 * y ^ 2 := by
        linarith [mul_nonneg hy0 (sub_nonneg.2 hν), sq_nonneg (y - 43 / 100)]
      linarith [mul_nonneg hyσ h4]
    · have h3 := mul_nonneg (sub_nonneg.2 h) ht0
      linarith [mul_nonneg hB hσ.le]
  · -- the mixed term is needed
    have h2y : ν ≤ 2 * y := by nlinarith
    have hi : 3 / 2 ≤ 1 / (1 - y ^ 2) := by
      rw [le_div_iff₀ hξ]
      linarith
    have h2 : prod_mix y ν (1 + r / S) (1 + r) s M =
        y ^ 2 * (ν - y) * ((1 + r / S) * s * (1 / (1 - y ^ 2)) - ((1 + r) * s + M * (1 + r / S)) / 2) := by
      unfold prod_mix
      ring
    have hA' := hA hy
    rw [h1, h2]
    generalize 1 / (1 - y ^ 2) = i at hA' hi
    generalize 1 + r / S = σ at *
    have h3 : σ * A - (σ * s * i - ((1 + r) * s + M * σ) / 2) ≤ 3 * σ := by
      nlinarith [mul_le_mul_of_nonneg_left hA' hσ.le, mul_le_mul_of_nonneg_right hM (show 0 ≤ s by linarith),
        mul_le_mul_of_nonneg_right hMs hσ.le,
        mul_nonneg hσ.le (mul_nonneg (sub_nonneg.2 hs) (sub_nonneg.2 hi))]
    have h5 := mul_le_mul_of_nonneg_left h3 hB
    have h6 : 0 ≤ (2 * y - ν) * t := mul_nonneg (by linarith) ht0
    linarith

/-- `σ = 1 + m C/Z`. -/
noncomputable def prod_sg (m x C : ℝ) : ℝ := 1 + m * C / zz m C x

/-- The sum `s` of the numbers `σ`. -/
noncomputable def prod_sumS (m x : ℝ) (l : List ℝ) : ℝ := (l.map (prod_sg m x)).sum

/-- The sum `M` of the numbers `1 + C/2`. -/
noncomputable def prod_sumM (l : List ℝ) : ℝ := (l.map fun C => 1 + C / 2).sum

/-- The sum `q` of the numbers `σ² (3 - σ)`. -/
noncomputable def prod_sumQ (m x : ℝ) (l : List ℝ) : ℝ :=
  (l.map fun C => prod_sg m x C ^ 2 * (3 - prod_sg m x C)).sum

theorem prod_sumS_cons (m x C : ℝ) (l : List ℝ) : prod_sumS m x (C :: l) = prod_sg m x C + prod_sumS m x l := by
  simp [prod_sumS]

theorem prod_sumM_cons (C : ℝ) (l : List ℝ) : prod_sumM (C :: l) = 1 + C / 2 + prod_sumM l := by
  simp [prod_sumM]

theorem prod_sumQ_cons (m x C : ℝ) (l : List ℝ) :
    prod_sumQ m x (C :: l) = prod_sg m x C ^ 2 * (3 - prod_sg m x C) + prod_sumQ m x l := by
  simp [prod_sumQ]

section list

variable {m x : ℝ}

theorem prod_y_mem (hm : 0 < m) (hx0 : 0 ≤ x) (hxm : x < m) : 0 ≤ x / m ∧ x / m < 1 ∧ (x / m) ^ 2 < 1 := by
  have h0 : 0 ≤ x / m := div_nonneg hx0 hm.le
  have h1 : x / m < 1 := (div_lt_one hm).2 hxm
  exact ⟨h0, h1, by nlinarith⟩

/-- The normalised value `S = Z/(2m)`. -/
theorem prod_normalize {C : ℝ} (hm : 0 < m) (hx0 : 0 ≤ x) (hxm : x < m) (hC : 0 < C) :
    0 < zz m C x / (2 * m) ∧ (zz m C x / (2 * m)) ^ 2 = 1 - (1 - (C / 2) ^ 2) * (x / m) ^ 2 ∧
      prod_sg m x C = 1 + C / 2 / (zz m C x / (2 * m)) := by
  have hZ := zz_pos hm hC hx0 hxm.le
  refine ⟨by positivity, ?_, ?_⟩
  · rw [div_pow, zz_sq hm hC hx0 hxm.le]
    field_simp
    ring
  · unfold prod_sg
    field_simp

theorem prod_sg_facts {C : ℝ} (hm : 0 < m) (hx0 : 0 ≤ x) (hxm : x < m) (hC : 0 < C) (hC4 : C ≤ 4) :
    1 ≤ prod_sg m x C ∧ (1 + C / 2) * (1 - (x / m) ^ 2) ≤ prod_sg m x C ∧ 1 + C / 2 ≤ 3 / 2 * prod_sg m x C := by
  obtain ⟨hS, hS2, h⟩ := prod_normalize hm hx0 hxm hC
  obtain ⟨_, _, hy2⟩ := prod_y_mem hm hx0 hxm
  rw [h]
  refine ⟨?_, ?_, prod_M_le hy2 (by linarith) (by linarith) hS hS2⟩
  · have : 0 < C / 2 / (zz m C x / (2 * m)) := div_pos (by linarith) hS
    linarith
  · have := (prod_t_bounds hy2 (by linarith) (by linarith) hS hS2).1
    linarith

/-- The bounds for the sums over a list of factors. -/
theorem prod_sum_facts (hm : 0 < m) (hx0 : 0 ≤ x) (hxm : x < m) (l : List ℝ) (hC : ∀ C ∈ l, 0 < C ∧ C ≤ 4) :
    0 ≤ prod_sumS m x l ∧ (l ≠ [] → 1 ≤ prod_sumS m x l) ∧
      prod_sumM l * (1 - (x / m) ^ 2) ≤ prod_sumS m x l ∧ prod_sumM l ≤ 3 / 2 * prod_sumS m x l := by
  induction l with
  | nil => simp [prod_sumS, prod_sumM]
  | cons C l ih =>
    obtain ⟨h1, h2, h3, h4⟩ := ih fun D hD => hC D (List.mem_cons_of_mem _ hD)
    obtain ⟨hC0, hC4⟩ := hC C List.mem_cons_self
    obtain ⟨g1, g2, g3⟩ := prod_sg_facts hm hx0 hxm hC0 hC4
    rw [prod_sumS_cons, prod_sumM_cons]
    refine ⟨by linarith, fun _ => by linarith, by linarith, by linarith⟩

/-- The form `Ω` is nonnegative for at least two factors. -/
theorem prod_om_nonneg (hm : 8 ≤ m) (hx0 : 0 ≤ x) (hxm : x < m) (l : List ℝ) (C C' : ℝ)
    (hC : ∀ D ∈ C :: C' :: l, 0 < D ∧ D ≤ 4) :
    0 ≤ prod_om (x / m) (1 + 1 / m) (prod_sumS m x (C :: C' :: l)) (prod_sumM (C :: C' :: l))
      (prod_sumQ m x (C :: C' :: l)) := by
  have hm0 : 0 < m := by linarith
  obtain ⟨hy0, hy1, hy2⟩ := prod_y_mem hm0 hx0 hxm
  have hν1 : 1 ≤ 1 + 1 / m := by
    have : 0 < 1 / m := by positivity
    linarith
  have hν : 1 + 1 / m ≤ 9 / 8 := by
    have : 1 / m ≤ 1 / 8 := one_div_le_one_div_of_le (by norm_num) hm
    linarith
  -- one factor and the sums `s`, `M` of the others
  have half : ∀ D s M : ℝ, 0 < D → D ≤ 4 → 1 ≤ s → M * (1 - (x / m) ^ 2) ≤ s → M ≤ 3 / 2 * s →
      0 ≤ prod_om (x / m) (1 + 1 / m) (prod_sg m x D) (1 + D / 2) (prod_sg m x D ^ 2 * (3 - prod_sg m x D)) +
        prod_mix (x / m) (1 + 1 / m) (prod_sg m x D) (1 + D / 2) s M := by
    intro D s M hD hD4 hs hsM hMs
    obtain ⟨hS, hS2, h⟩ := prod_normalize hm0 hx0 hxm hD
    rw [h]
    exact prod_om_half hy0 hy1 hν1 hν (by linarith) (by linarith) hS hS2 hs hsM hMs
  induction l generalizing C C' with
  | nil =>
    obtain ⟨hC0, hC4⟩ := hC C (by simp)
    obtain ⟨hC0', hC4'⟩ := hC C' (by simp)
    obtain ⟨g1, g2, g3⟩ := prod_sg_facts hm0 hx0 hxm hC0 hC4
    obtain ⟨g1', g2', g3'⟩ := prod_sg_facts hm0 hx0 hxm hC0' hC4'
    have h1 := half C _ _ hC0 hC4 g1' g2' g3'
    have h2 := half C' _ _ hC0' hC4' g1 g2 g3
    have hS : prod_sumS m x [C, C'] = prod_sg m x C + prod_sg m x C' := by simp [prod_sumS]
    have hM : prod_sumM [C, C'] = (1 + C / 2) + (1 + C' / 2) := by simp [prod_sumM]
    have hQ : prod_sumQ m x [C, C'] =
        prod_sg m x C ^ 2 * (3 - prod_sg m x C) + prod_sg m x C' ^ 2 * (3 - prod_sg m x C') := by simp [prod_sumQ]
    rw [hS, hM, hQ, prod_om_add]
    rw [prod_mix_comm] at h2
    linarith
  | cons C'' l ih =>
    obtain ⟨hC0, hC4⟩ := hC C (by simp)
    have hl : ∀ D ∈ C' :: C'' :: l, 0 < D ∧ D ≤ 4 := fun D hD => hC D (List.mem_cons_of_mem _ hD)
    obtain ⟨g1, g2, g3⟩ := prod_sg_facts hm0 hx0 hxm hC0 hC4
    obtain ⟨f0, f1, f2, f3⟩ := prod_sum_facts hm0 hx0 hxm _ hl
    have h1 := half C _ _ hC0 hC4 (f1 (by simp)) f2 f3
    have h2 := prod_mix_nonneg hy2 (by linarith : x / m ≤ 1 + 1 / m) (by linarith) f0 g2 f2
    have h3 := ih C' C'' hl
    rw [prod_sumS_cons, prod_sumM_cons, prod_sumQ_cons, prod_om_add]
    linarith

end list

/-! ### Part C. The derivatives of the product -/

section deriv

variable {m x C : ℝ}

/-- The derivative of `ε = C/(2 Z)` is `-2 x C (C² - 4)/(4 Z³)`. -/
theorem prod_hasDerivAt_eps (hm : 0 < m) (hC : 0 < C) (hx : 0 ≤ x) (hxm : x ≤ m) :
    HasDerivAt (fun x => C / (2 * zz m C x)) (-(2 * x * (C * (C ^ 2 - 4) / (4 * zz m C x ^ 3)))) x := by
  have hZ := (zz_pos hm hC hx hxm).ne'
  have h1 : HasDerivAt (fun x => 2 * zz m C x) (2 * ((C ^ 2 - 4) * x / zz m C x)) x :=
    (hasDerivAt_zz_x hm hC hx hxm).const_mul 2
  refine ((hasDerivAt_const x C).div h1 (mul_ne_zero two_ne_zero hZ)).congr_deriv ?_
  field_simp
  ring

/-- `2 (m² - x²) ε = κ σ`. -/
theorem prod_eps_eq (hm : 0 < m) (hC : 0 < C) (hx : 0 ≤ x) (hxm : x ≤ m) :
    C / (2 * zz m C x) * (2 * (m ^ 2 - x ^ 2)) = kap m C x * prod_sg m x C := by
  have hZ := (zz_pos hm hC hx hxm).ne'
  have h2 := (kap_denom_pos hm hC x).ne'
  have h3 : prod_sg m x C = (m * C + zz m C x) / zz m C x := by
    unfold prod_sg
    field_simp
    ring
  have h4 : kap m C x * (m * C + zz m C x) = C * (m ^ 2 - x ^ 2) := div_mul_cancel₀ _ h2
  rw [h3, ← mul_div_assoc, h4]
  field_simp

/-- `4 (m² - x²)² δ = κ σ² (σ - 2)` for `δ = C (C² - 4)/(4 Z³)`. -/
theorem prod_d_eq (hm : 0 < m) (hC : 0 < C) (hx : 0 ≤ x) (hxm : x ≤ m) :
    C * (C ^ 2 - 4) / (4 * zz m C x ^ 3) * (4 * (m ^ 2 - x ^ 2) ^ 2) =
      kap m C x * prod_sg m x C ^ 2 * (prod_sg m x C - 2) := by
  have hZ := (zz_pos hm hC hx hxm).ne'
  have h1 := zz_sq hm hC hx hxm
  have h2 : prod_sg m x C * (prod_sg m x C - 2) * zz m C x ^ 2 = (C ^ 2 - 4) * (m ^ 2 - x ^ 2) := by
    unfold prod_sg
    field_simp
    linear_combination -h1
  have h3 : kap m C x * prod_sg m x C = C * (m ^ 2 - x ^ 2) / zz m C x := by
    rw [← prod_eps_eq hm hC hx hxm]
    field_simp
  have h4 : prod_sg m x C * (prod_sg m x C - 2) = (C ^ 2 - 4) * (m ^ 2 - x ^ 2) / zz m C x ^ 2 := by
    rw [eq_div_iff (pow_ne_zero 2 hZ), h2]
  calc C * (C ^ 2 - 4) / (4 * zz m C x ^ 3) * (4 * (m ^ 2 - x ^ 2) ^ 2)
      = C * (m ^ 2 - x ^ 2) / zz m C x * ((C ^ 2 - 4) * (m ^ 2 - x ^ 2) / zz m C x ^ 2) := by field_simp
    _ = kap m C x * prod_sg m x C * (prod_sg m x C * (prod_sg m x C - 2)) := by rw [h3, h4]
    _ = kap m C x * prod_sg m x C ^ 2 * (prod_sg m x C - 2) := by ring

/-- The product `F` of the functions `κ` is nonnegative on `[0, m]`. -/
theorem prod_F_nonneg (hm : 0 < m) (hx : 0 ≤ x) (hxm : x ≤ m) (l : List ℝ) (hC : ∀ C ∈ l, 0 < C ∧ C ≤ 4) :
    0 ≤ (l.map fun C => kap m C x).prod := by
  refine List.prod_nonneg fun a ha => ?_
  obtain ⟨C, hCl, rfl⟩ := List.mem_map.1 ha
  exact kap_nonneg hm (hC C hCl).1 hx hxm

/-- The product `F` of the functions `κ` satisfies `F' = -2 x E`, `E' = -2 x D` with `E ≥ 0`, `2 (m² - x²) E = F s` and
`4 (m² - x²)² D = F (s² - q)`. -/
theorem prod_deriv (hm : 0 < m) (l : List ℝ) (hC : ∀ C ∈ l, 0 < C ∧ C ≤ 4) : ∃ E D : ℝ → ℝ,
    (∀ x ∈ Set.Icc 0 m, HasDerivAt (fun x => (l.map fun C => kap m C x).prod) (-(2 * x * E x)) x) ∧
    (∀ x ∈ Set.Icc 0 m, HasDerivAt E (-(2 * x * D x)) x) ∧ (∀ x ∈ Set.Icc 0 m, 0 ≤ E x) ∧
    ∀ x ∈ Set.Icc 0 m, E x * (2 * (m ^ 2 - x ^ 2)) = (l.map fun C => kap m C x).prod * prod_sumS m x l ∧
      D x * (4 * (m ^ 2 - x ^ 2) ^ 2) =
        (l.map fun C => kap m C x).prod * (prod_sumS m x l ^ 2 - prod_sumQ m x l) := by
  induction l with
  | nil =>
    refine ⟨fun _ => 0, fun _ => 0, fun x _ => ?_, fun x _ => ?_, fun _ _ => le_rfl, fun x _ => ?_⟩
    · simpa using hasDerivAt_const x (1 : ℝ)
    · simpa using hasDerivAt_const x (0 : ℝ)
    · simp [prod_sumS, prod_sumQ]
  | cons C l ih =>
    have hl : ∀ D ∈ l, 0 < D ∧ D ≤ 4 := fun D hD => hC D (List.mem_cons_of_mem _ hD)
    have hC0 := (hC C List.mem_cons_self).1
    obtain ⟨E, D, h1, h2, h3, h4⟩ := ih hl
    refine ⟨fun x => C / (2 * zz m C x) * (l.map fun C => kap m C x).prod + kap m C x * E x,
      fun x => C * (C ^ 2 - 4) / (4 * zz m C x ^ 3) * (l.map fun C => kap m C x).prod + kap m C x * D x +
        2 * (C / (2 * zz m C x)) * E x, fun x hx => ?_, fun x hx => ?_, fun x hx => ?_, fun x hx => ?_⟩
    · have h := (hasDerivAt_kap_x hm hC0 hx.1 hx.2).mul (h1 x hx)
      simp only [List.map_cons, List.prod_cons]
      refine h.congr_deriv ?_
      have hZ := (zz_pos hm hC0 hx.1 hx.2).ne'
      field_simp
      ring
    · have h := ((prod_hasDerivAt_eps hm hC0 hx.1 hx.2).mul (h1 x hx)).add
        ((hasDerivAt_kap_x hm hC0 hx.1 hx.2).mul (h2 x hx))
      refine h.congr_deriv ?_
      have hZ := (zz_pos hm hC0 hx.1 hx.2).ne'
      field_simp
      ring
    · have hZ := zz_pos hm hC0 hx.1 hx.2
      have hF := prod_F_nonneg hm hx.1 hx.2 l hl
      have hk := kap_nonneg hm hC0 hx.1 hx.2
      have hE := h3 x hx
      positivity
    · obtain ⟨e1, e2⟩ := h4 x hx
      have g1 := prod_eps_eq hm hC0 hx.1 hx.2
      have g2 := prod_d_eq hm hC0 hx.1 hx.2
      simp only [List.map_cons, List.prod_cons, prod_sumS_cons, prod_sumQ_cons]
      generalize (l.map fun C => kap m C x).prod = F at *
      constructor
      · linear_combination F * g1 + kap m C x * e1
      · linear_combination F * g2 + kap m C x * e2 + 2 * (E x * (2 * (m ^ 2 - x ^ 2))) * g1 +
          2 * (kap m C x * prod_sg m x C) * e1

end deriv

/-! ### Part D. The theorem -/

/-- The function `P = -φ'/2` is nonnegative on `[0, m)`. -/
theorem prod_P_nonneg {m x F E D : ℝ} {l : List ℝ} (hm : 8 ≤ m) (hx0 : 0 ≤ x) (hxm : x < m) (hl : 2 ≤ l.length)
    (hC : ∀ C ∈ l, 0 < C ∧ C ≤ 4) (hF : 0 ≤ F) (hE : E * (2 * (m ^ 2 - x ^ 2)) = F * prod_sumS m x l)
    (hD : D * (4 * (m ^ 2 - x ^ 2) ^ 2) = F * (prod_sumS m x l ^ 2 - prod_sumQ m x l)) :
    0 ≤ x * E - (m + 1 - 2 * x) * (E - prod_sumM l / (2 * m ^ 2) * F) +
      2 * x ^ 2 * (m + 1 - x) * (D - prod_sumM l / (2 * m ^ 2) * E) := by
  have hm0 : 0 < m := by linarith
  have hΔ : 0 < m ^ 2 - x ^ 2 := by nlinarith
  have hO : 0 ≤ prod_om (x / m) (1 + 1 / m) (prod_sumS m x l) (prod_sumM l) (prod_sumQ m x l) := by
    match l, hl, hC with
    | C :: C' :: l, _, hC => exact prod_om_nonneg hm hx0 hxm l C C' hC
  rw [← eq_div_iff (by positivity)] at hE hD
  have h : x * E - (m + 1 - 2 * x) * (E - prod_sumM l / (2 * m ^ 2) * F) +
      2 * x ^ 2 * (m + 1 - x) * (D - prod_sumM l / (2 * m ^ 2) * E) =
      F * m / (2 * (m ^ 2 - x ^ 2)) *
        prod_om (x / m) (1 + 1 / m) (prod_sumS m x l) (prod_sumM l) (prod_sumQ m x l) := by
    have h1 : 1 - (x / m) ^ 2 = (m ^ 2 - x ^ 2) / m ^ 2 := by field_simp
    unfold prod_om
    rw [h1, hE, hD]
    generalize hΔ' : m ^ 2 - x ^ 2 = Δ at *
    have hΔ0 := hΔ.ne'
    field_simp
    ring
  rw [h]
  positivity

/-- For `m ≥ 8` the Fejér sum of a product of at least two factors `κ_k(C)`, `0 < C ≤ 4`, is nonnegative. -/
theorem fsum_prod_nonneg {m : ℕ} (hm : 8 ≤ m) {l : List ℝ} (hl : 2 ≤ l.length) (hC : ∀ C ∈ l, 0 < C ∧ C ≤ 4) (θ : ℝ) :
    0 ≤ fsum m (fun k => (l.map fun C => kap m C k).prod) θ := by
  have hm8 : (8 : ℝ) ≤ m := by exact_mod_cast hm
  have hm0 : (0 : ℝ) < m := by linarith
  obtain ⟨E, D, h1, h2, h3, h4⟩ := prod_deriv hm0 l hC
  have hFm : (l.map fun C => kap m C (m : ℝ)).prod = 0 := by
    match l, hl with
    | C :: l, _ => rw [List.map_cons, List.prod_cons, kap_top, zero_mul]
  have hμ : 0 ≤ prod_sumM l / (2 * (m : ℝ) ^ 2) := by
    refine div_nonneg (List.sum_nonneg fun a ha => ?_) (by positivity)
    obtain ⟨C, hCl, rfl⟩ := List.mem_map.1 ha
    linarith [(hC C hCl).1]
  have hfs : ((m : ℝ) + 1) * fsum m (fun k => (l.map fun C => kap m C k).prod) θ =
      ((m : ℝ) + 1 - 0) * (l.map fun C => kap m C 0).prod +
        2 * ∑ k ∈ Icc 1 m, ((m : ℝ) + 1 - k) * (l.map fun C => kap m C k).prod * Real.cos (k * θ) := by
    unfold fsum
    beta_reduce
    rw [mul_add, ← mul_assoc, mul_comm ((m : ℝ) + 1) 2, mul_assoc, mul_sum, Nat.cast_zero, sub_zero]
    congr 2
    refine sum_congr rfl fun k _ => ?_
    field_simp
  have hP : ∀ x ∈ Set.Ioo (0 : ℝ) m, 0 ≤ x * E x - (m + 1 - 2 * x) *
      (E x - prod_sumM l / (2 * (m : ℝ) ^ 2) * (l.map fun C => kap m C x).prod) +
      2 * x ^ 2 * (m + 1 - x) * (D x - prod_sumM l / (2 * (m : ℝ) ^ 2) * E x) := fun x hx => by
    have hx' : x ∈ Set.Icc (0 : ℝ) m := ⟨hx.1.le, hx.2.le⟩
    exact prod_P_nonneg hm8 hx.1.le hx.2 hl hC (prod_F_nonneg hm0 hx'.1 hx'.2 l hC) (h4 x hx').1 (h4 x hx').2
  generalize prod_sumM l / (2 * (m : ℝ) ^ 2) = μ at *
  generalize hF : (fun x : ℝ => (l.map fun C => kap m C x).prod) = F at *
  have hFx : ∀ x : ℝ, (l.map fun C => kap m C x).prod = F x := fun x => by rw [← hF]
  simp only [hFx] at hP hFm hfs ⊢
  have key := posdef_of_deriv (m := m) (by omega) (a := fun x => ((m : ℝ) + 1 - x) * F x)
    (φ := fun x => F x + 2 * x * ((m : ℝ) + 1 - x) * (E x - μ * F x))
    (φ' := fun x => -(2 * (x * E x - (m + 1 - 2 * x) * (E x - μ * F x) + 2 * x ^ 2 * (m + 1 - x) * (D x - μ * E x))))
    hμ (fun x hx => ?_) (fun x hx => ?_) (fun x hx => ?_) ?_ ?_ θ
  · rw [← hfs] at key
    exact nonneg_of_mul_nonneg_right key (by linarith)
  · refine (((hasDerivAt_id x).const_sub ((m : ℝ) + 1)).mul (h1 x hx)).congr_deriv ?_
    simp only [id_eq]
    ring
  · have g1 : HasDerivAt (fun x => 2 * x * ((m : ℝ) + 1 - x)) (2 * (m + 1 - 2 * x)) x := by
      refine (((hasDerivAt_id x).const_mul 2).mul ((hasDerivAt_id x).const_sub ((m : ℝ) + 1))).congr_deriv ?_
      simp only [id_eq]
      ring
    have g2 : HasDerivAt (fun x => E x - μ * F x) (-(2 * x * D x) - μ * -(2 * x * E x)) x :=
      (h2 x hx).sub ((h1 x hx).const_mul μ)
    refine ((h1 x hx).add (g1.mul g2)).congr_deriv ?_
    ring
  · have := hP x hx
    linarith
  · simp only [hFm, mul_zero]
  · have g1 := h3 m ⟨hm0.le, le_rfl⟩
    have g2 : F m + 2 * m * ((m : ℝ) + 1 - m) * (E m - μ * F m) = 2 * m * E m := by
      rw [hFm]
      ring
    rw [g2]
    positivity

end NR
