module

public import NRConjecture.Criterion
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

@[expose] public section

/-!
# An explicit approximation of the logarithmic derivatives of the radial polynomials

For `g_k(C) = G m k C` let `β_k(C) = C g_k'(C)/g_k(C)`.  For `C < 2` these numbers do not lie in the cone of `Cone.lean`.  This file
introduces the explicit function `κ_x(C) = C (m² - x²)/(m C + Z)`, `Z = √(4(m² - x²) + C² x²)`, of the real variables `x` and `C`,
which approximates `β_k(C)` at `x = k` (for `C ≤ 2` with an error of at most `2/(C + 2)`, see `Bet.lean`).  It is the nonnegative root of
`(4 - C²) κ² + 2 m C² κ = C² (m² - x²)`.
-/

open Finset

namespace NR

/-- `Z = √(4 (m² - x²) + C² x²)`. -/
noncomputable def zz (m C x : ℝ) : ℝ := √(4 * (m ^ 2 - x ^ 2) + C ^ 2 * x ^ 2)

/-- `κ_x(C) = C (m² - x²)/(m C + Z)`. -/
noncomputable def kap (m C x : ℝ) : ℝ := C * (m ^ 2 - x ^ 2) / (m * C + zz m C x)

/-- `β_k(C) = C g_k'(C)/g_k(C)` for `g_k(C) = G m k C`; note `g_k' = m G (m-1) k`. -/
noncomputable def bet (m k : ℕ) (C : ℝ) : ℝ := C * ((m : ℝ) * G (m - 1) k C) / G m k C

/-- The Fejér type sum `φ 0 + 2 ∑_{k=1}^m (1 - k/(m+1)) φ k cos (k θ)`. -/
noncomputable def fsum (m : ℕ) (φ : ℕ → ℝ) (θ : ℝ) : ℝ :=
  φ 0 + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * φ k * Real.cos (k * θ)

/-- `K_k(C) = ∫_D^C κ_k(t) dt/t`. -/
noncomputable def kk (m : ℕ) (D : ℝ) (k : ℕ) (C : ℝ) : ℝ := ∫ t in D..C, kap m t k / t

section zz

variable {m C x : ℝ}

theorem zz_arg_pos (hm : 0 < m) (hC : 0 < C) (hx : 0 ≤ x) (hxm : x ≤ m) : 0 < 4 * (m ^ 2 - x ^ 2) + C ^ 2 * x ^ 2 := by
  rcases hx.eq_or_lt with h | h
  · rw [← h]
    have := pow_pos hm 2
    nlinarith
  · have h1 : 0 < C ^ 2 * x ^ 2 := by positivity
    nlinarith

theorem zz_nonneg (m C x : ℝ) : 0 ≤ zz m C x := Real.sqrt_nonneg _

theorem zz_sq (hm : 0 < m) (hC : 0 < C) (hx : 0 ≤ x) (hxm : x ≤ m) :
    zz m C x ^ 2 = 4 * (m ^ 2 - x ^ 2) + C ^ 2 * x ^ 2 := Real.sq_sqrt (zz_arg_pos hm hC hx hxm).le

theorem zz_pos (hm : 0 < m) (hC : 0 < C) (hx : 0 ≤ x) (hxm : x ≤ m) : 0 < zz m C x :=
  Real.sqrt_pos.2 (zz_arg_pos hm hC hx hxm)

theorem zz_top (hm : 0 ≤ m) (hC : 0 ≤ C) : zz m C m = C * m := by
  unfold zz
  rw [show 4 * (m ^ 2 - m ^ 2) + C ^ 2 * m ^ 2 = (C * m) ^ 2 by ring, Real.sqrt_sq (mul_nonneg hC hm)]

theorem zz_zero (hm : 0 ≤ m) (C : ℝ) : zz m C 0 = 2 * m := by
  unfold zz
  rw [show 4 * (m ^ 2 - 0 ^ 2) + C ^ 2 * 0 ^ 2 = (2 * m) ^ 2 by ring, Real.sqrt_sq (by linarith)]

/-- For `C ≥ 2` the value `Z` lies between `2 m` and `C m`. -/
theorem zz_mem_of_two_le (hm : 0 < m) (hC : 2 ≤ C) (hx : 0 ≤ x) (hxm : x ≤ m) :
    2 * m ≤ zz m C x ∧ zz m C x ≤ C * m := by
  have h1 : x ^ 2 ≤ m ^ 2 := pow_le_pow_left₀ hx hxm 2
  have h2 : 4 ≤ C ^ 2 := by nlinarith
  constructor
  · refine Real.le_sqrt_of_sq_le ?_
    nlinarith [mul_nonneg (sub_nonneg.2 h2) (sq_nonneg x)]
  · refine Real.sqrt_le_iff.2 ⟨by positivity, ?_⟩
    nlinarith [mul_nonneg (sub_nonneg.2 h2) (sub_nonneg.2 h1)]

theorem kap_denom_pos (hm : 0 < m) (hC : 0 < C) (x : ℝ) : 0 < m * C + zz m C x :=
  add_pos_of_pos_of_nonneg (mul_pos hm hC) (zz_nonneg _ _ _)

theorem kap_nonneg (hm : 0 < m) (hC : 0 < C) (hx : 0 ≤ x) (hxm : x ≤ m) : 0 ≤ kap m C x := by
  have h1 : x ^ 2 ≤ m ^ 2 := pow_le_pow_left₀ hx hxm 2
  exact div_nonneg (mul_nonneg hC.le (by linarith)) (kap_denom_pos hm hC x).le

theorem kap_top (m C : ℝ) : kap m C m = 0 := by
  simp [kap]

theorem kap_zero (hm : 0 < m) (hC : 0 < C) : kap m C 0 = m * C / (C + 2) := by
  have h1 : C + 2 ≠ 0 := by linarith
  have h2 : m * C + 2 * m ≠ 0 := by positivity
  rw [kap, zz_zero hm.le]
  field_simp
  ring

/-- `(4 - C²) κ = C (Z - m C)`. -/
theorem kap_mul (hm : 0 < m) (hC : 0 < C) (hx : 0 ≤ x) (hxm : x ≤ m) :
    (4 - C ^ 2) * kap m C x = C * (zz m C x - m * C) := by
  have h1 := kap_denom_pos hm hC x
  have h2 := zz_sq hm hC hx hxm
  rw [kap, mul_div_assoc', div_eq_iff h1.ne']
  linear_combination -C * h2

/-- `κ` solves the quadratic equation `(4 - C²) κ² + 2 m C² κ = C² (m² - x²)`. -/
theorem kap_quad (hm : 0 < m) (hC : 0 < C) (hx : 0 ≤ x) (hxm : x ≤ m) :
    (4 - C ^ 2) * kap m C x ^ 2 + 2 * m * C ^ 2 * kap m C x = C ^ 2 * (m ^ 2 - x ^ 2) := by
  have h1 := kap_denom_pos hm hC x
  have h3 : kap m C x * (m * C + zz m C x) = C * (m ^ 2 - x ^ 2) := div_mul_cancel₀ _ h1.ne'
  linear_combination kap m C x * kap_mul hm hC hx hxm + C * h3

/-- The derivative of `Z` with respect to `x`. -/
theorem hasDerivAt_zz_x (hm : 0 < m) (hC : 0 < C) (hx : 0 ≤ x) (hxm : x ≤ m) :
    HasDerivAt (fun x => zz m C x) ((C ^ 2 - 4) * x / zz m C x) x := by
  have h1 : HasDerivAt (fun x : ℝ => 4 * (m ^ 2 - x ^ 2) + C ^ 2 * x ^ 2) (2 * (C ^ 2 - 4) * x) x := by
    have h := (((hasDerivAt_pow 2 x).const_sub (m ^ 2)).const_mul 4).add ((hasDerivAt_pow 2 x).const_mul (C ^ 2))
    refine h.congr_deriv ?_
    push_cast
    ring
  refine (h1.sqrt (zz_arg_pos hm hC hx hxm).ne').congr_deriv ?_
  have h2 : √(4 * (m ^ 2 - x ^ 2) + C ^ 2 * x ^ 2) = zz m C x := rfl
  have h3 := (zz_pos hm hC hx hxm).ne'
  rw [h2]
  field_simp

/-- The derivative of `Z` with respect to `C`. -/
theorem hasDerivAt_zz_C (hm : 0 < m) (hC : 0 < C) (hx : 0 ≤ x) (hxm : x ≤ m) :
    HasDerivAt (fun C => zz m C x) (C * x ^ 2 / zz m C x) C := by
  have h1 : HasDerivAt (fun C : ℝ => 4 * (m ^ 2 - x ^ 2) + C ^ 2 * x ^ 2) (2 * C * x ^ 2) C := by
    have h := ((hasDerivAt_pow 2 C).mul_const (x ^ 2)).const_add (4 * (m ^ 2 - x ^ 2))
    refine h.congr_deriv ?_
    push_cast
    ring
  refine (h1.sqrt (zz_arg_pos hm hC hx hxm).ne').congr_deriv ?_
  have h2 : √(4 * (m ^ 2 - x ^ 2) + C ^ 2 * x ^ 2) = zz m C x := rfl
  have h3 := (zz_pos hm hC hx hxm).ne'
  rw [h2]
  field_simp

/-- `∂κ/∂x = - x C/Z`. -/
theorem hasDerivAt_kap_x (hm : 0 < m) (hC : 0 < C) (hx : 0 ≤ x) (hxm : x ≤ m) :
    HasDerivAt (fun x => kap m C x) (-(x * C / zz m C x)) x := by
  have h1 : HasDerivAt (fun x : ℝ => C * (m ^ 2 - x ^ 2)) (-(2 * C * x)) x := by
    refine (((hasDerivAt_pow 2 x).const_sub (m ^ 2)).const_mul C).congr_deriv ?_
    push_cast
    ring
  have h2 := kap_denom_pos hm hC x
  have h3 := (zz_pos hm hC hx hxm).ne'
  have h4 := zz_sq hm hC hx hxm
  have h6 : HasDerivAt (fun x => m * C + zz m C x) ((C ^ 2 - 4) * x / zz m C x) x :=
    (hasDerivAt_zz_x hm hC hx hxm).const_add (m * C)
  refine (h1.div h6 h2.ne').congr_deriv ?_
  rw [div_eq_iff (pow_ne_zero 2 h2.ne'), ← sub_eq_zero]
  have h7 : -(2 * C * x) * (m * C + zz m C x) - C * (m ^ 2 - x ^ 2) * ((C ^ 2 - 4) * x / zz m C x) -
      -(x * C / zz m C x) * (m * C + zz m C x) ^ 2 =
      (C * x * (4 * (m ^ 2 - x ^ 2) + C ^ 2 * x ^ 2 - zz m C x ^ 2)) / zz m C x := by
    field_simp
    ring
  rw [h7, h4, sub_self, mul_zero, zero_div]

/-- `∂κ/∂C = 4 κ²/(C² Z)`. -/
theorem hasDerivAt_kap_C (hm : 0 < m) (hC : 0 < C) (hx : 0 ≤ x) (hxm : x ≤ m) :
    HasDerivAt (fun C => kap m C x) (4 * kap m C x ^ 2 / (C ^ 2 * zz m C x)) C := by
  have h1 : HasDerivAt (fun C : ℝ => C * (m ^ 2 - x ^ 2)) (m ^ 2 - x ^ 2) C := by
    simpa using (hasDerivAt_id C).mul_const (m ^ 2 - x ^ 2)
  have h1' : HasDerivAt (fun C : ℝ => m * C) m C := by simpa using (hasDerivAt_id C).const_mul m
  have h2 := kap_denom_pos hm hC x
  have h3 := (zz_pos hm hC hx hxm).ne'
  have h4 := zz_sq hm hC hx hxm
  have h6 : HasDerivAt (fun C => m * C + zz m C x) (m + C * x ^ 2 / zz m C x) C :=
    h1'.add (hasDerivAt_zz_C hm hC hx hxm)
  refine (h1.div h6 h2.ne').congr_deriv ?_
  have h7 : 4 * kap m C x ^ 2 / (C ^ 2 * zz m C x) =
      4 * (m ^ 2 - x ^ 2) ^ 2 / zz m C x / (m * C + zz m C x) ^ 2 := by
    have h5 := h2.ne'
    have h8 := hC.ne'
    rw [kap]
    field_simp
  rw [h7]
  congr 1
  have h9 : (m ^ 2 - x ^ 2) * (m * C + zz m C x) - C * (m ^ 2 - x ^ 2) * (m + C * x ^ 2 / zz m C x) =
      (m ^ 2 - x ^ 2) * (zz m C x ^ 2 - C ^ 2 * x ^ 2) / zz m C x := by
    field_simp
    ring
  rw [h9, h4]
  ring

end zz

section kk

variable {m k : ℕ} {C D : ℝ}

theorem kk_self (m : ℕ) (D : ℝ) (k : ℕ) : kk m D k D = 0 := intervalIntegral.integral_same

/-- `K_k' = κ_k/C`. -/
theorem hasDerivAt_kk (hm : 0 < m) (hk : k ≤ m) (hD : 0 < D) (hC : 0 < C) :
    HasDerivAt (kk m D k) (kap m C k / C) C := by
  have hm' : (0 : ℝ) < m := Nat.cast_pos.2 hm
  have hc : ContinuousOn (fun t : ℝ => kap m t k / t) (Set.Ioi 0) := fun t ht =>
    ((hasDerivAt_kap_C hm' ht k.cast_nonneg (Nat.cast_le.2 hk)).continuousAt.div continuousAt_id
      (ne_of_gt ht)).continuousWithinAt
  have hsub : Set.uIcc D C ⊆ Set.Ioi 0 := fun t ht => lt_of_lt_of_le (lt_min hD hC) ht.1
  exact intervalIntegral.integral_hasDerivAt_right ((hc.mono hsub).intervalIntegrable)
    (hc.stronglyMeasurableAtFilter isOpen_Ioi C hC) (hc.continuousAt (isOpen_Ioi.mem_nhds hC))

end kk

end NR
