module

public import Mathlib.Analysis.Calculus.LocalExtr.Basic
public import Mathlib.Analysis.SpecialFunctions.Complex.Arg
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

@[expose] public section

/-!
# The cosine sums `T_{n,j}` are nonnegative

`n = m + 1`.  `n * T_{n,j}(θ) = cosPoly (kerCoeff m j) m θ`, where
`kerCoeff m j k = (m + 1 - k) * ∏_{i<j} ((m - i)^2 - k^2)`.

Part A: a criterion for the nonnegativity of cosine sums (evaluate a first order differential identity at a minimum).
Part B: the coefficients `kerCoeff m j k` satisfy the hypotheses of the criterion.
Part C: the theorem.
Part D: the forms in which the theorem is used.
-/

open Finset

namespace NR

/-! ### Part A. A criterion for cosine sums -/

/-- `cosPoly a M θ = a_0 + 2 ∑_{k=1}^{M} a_k cos (k θ)`. -/
noncomputable def cosPoly (a : ℕ → ℝ) (M : ℕ) (θ : ℝ) : ℝ :=
  a 0 + 2 * ∑ k ∈ range M, a (k + 1) * Real.cos (((k + 1 : ℕ) : ℝ) * θ)

/-- `sinPoly a M θ = 2 ∑_{k=1}^{M} k a_k sin (k θ)`, minus the derivative of `cosPoly a M`. -/
noncomputable def sinPoly (a : ℕ → ℝ) (M : ℕ) (θ : ℝ) : ℝ :=
  2 * ∑ k ∈ range M, ((k + 1 : ℕ) : ℝ) * a (k + 1) * Real.sin (((k + 1 : ℕ) : ℝ) * θ)

/-- A1. -/
theorem cosPoly_zero (a : ℕ → ℝ) (θ : ℝ) : cosPoly a 0 θ = a 0 := by
  simp [cosPoly]

/-- A1. -/
theorem cosPoly_succ (a : ℕ → ℝ) (M : ℕ) (θ : ℝ) :
    cosPoly a (M + 1) θ =
      cosPoly a M θ + 2 * a (M + 1) * Real.cos (((M + 1 : ℕ) : ℝ) * θ) := by
  simp only [cosPoly, Finset.sum_range_succ]
  ring

/-- A1. -/
theorem sinPoly_zero (a : ℕ → ℝ) (θ : ℝ) : sinPoly a 0 θ = 0 := by
  simp [sinPoly]

/-- A1. -/
theorem sinPoly_succ (a : ℕ → ℝ) (M : ℕ) (θ : ℝ) :
    sinPoly a (M + 1) θ =
      sinPoly a M θ + 2 * a (M + 1) * ((M + 1 : ℕ) : ℝ) * Real.sin (((M + 1 : ℕ) : ℝ) * θ) := by
  simp only [sinPoly, Finset.sum_range_succ]
  ring

/-- A2. -/
theorem hasDerivAt_cosPoly (a : ℕ → ℝ) (M : ℕ) (θ : ℝ) :
    HasDerivAt (cosPoly a M) (-sinPoly a M θ) θ := by
  induction M with
  | zero =>
    have e1 : cosPoly a 0 = fun _ => a 0 := by
      funext x
      exact cosPoly_zero a x
    rw [e1, sinPoly_zero, neg_zero]
    exact hasDerivAt_const θ (a 0)
  | succ M ih =>
    have h1 : HasDerivAt (fun x : ℝ => ((M + 1 : ℕ) : ℝ) * x) ((M + 1 : ℕ) : ℝ) θ :=
      hasDerivAt_const_mul ((M + 1 : ℕ) : ℝ)
    have e1 : cosPoly a (M + 1) =
        fun x => cosPoly a M x + 2 * a (M + 1) * Real.cos (((M + 1 : ℕ) : ℝ) * x) := by
      funext x
      exact cosPoly_succ a M x
    have e2 : -sinPoly a (M + 1) θ = -sinPoly a M θ +
        2 * a (M + 1) * (-Real.sin (((M + 1 : ℕ) : ℝ) * θ) * ((M + 1 : ℕ) : ℝ)) := by
      rw [sinPoly_succ]
      ring
    rw [e1, e2]
    exact ih.add (h1.cos.const_mul (2 * a (M + 1)))

/-- A3. -/
theorem cosPoly_periodic (a : ℕ → ℝ) (M : ℕ) :
    Function.Periodic (cosPoly a M) (2 * Real.pi) := by
  intro x
  induction M with
  | zero => rw [cosPoly_zero, cosPoly_zero]
  | succ M ih =>
    rw [cosPoly_succ, cosPoly_succ, ih, mul_add ((M + 1 : ℕ) : ℝ) x (2 * Real.pi),
      Real.cos_add_nat_mul_two_pi]

/-- A4. -/
theorem exists_min_cosPoly (a : ℕ → ℝ) (M : ℕ) :
    ∃ θ₀ : ℝ, ∀ θ : ℝ, cosPoly a M θ₀ ≤ cosPoly a M θ := by
  have hcont : Continuous (cosPoly a M) :=
    continuous_iff_continuousAt.2 fun x => (hasDerivAt_cosPoly a M x).continuousAt
  have hne : (Set.Icc (0 : ℝ) (2 * Real.pi)).Nonempty :=
    Set.nonempty_Icc.2 Real.two_pi_pos.le
  obtain ⟨θ₀, -, hmin⟩ :=
    (isCompact_Icc : IsCompact (Set.Icc (0 : ℝ) (2 * Real.pi))).exists_isMinOn hne
      hcont.continuousOn
  refine ⟨θ₀, fun θ => ?_⟩
  obtain ⟨y, hy, hxy⟩ := (cosPoly_periodic a M).exists_mem_Ico₀ Real.two_pi_pos θ
  rw [hxy]
  exact isMinOn_iff.1 hmin y (Set.Ico_subset_Icc_self hy)

/-- A5. -/
theorem two_sin_mul_sin (θ : ℝ) (k : ℕ) :
    2 * Real.sin θ * Real.sin (((k + 1 : ℕ) : ℝ) * θ) =
      Real.cos ((k : ℝ) * θ) - Real.cos (((k + 1 + 1 : ℕ) : ℝ) * θ) := by
  have e1 : (k : ℝ) * θ = ((k + 1 : ℕ) : ℝ) * θ - θ := by push_cast; ring
  have e2 : ((k + 1 + 1 : ℕ) : ℝ) * θ = ((k + 1 : ℕ) : ℝ) * θ + θ := by push_cast; ring
  rw [e1, e2, Real.cos_sub, Real.cos_add]
  ring

/-- A5. -/
theorem two_cos_mul_cos (θ : ℝ) (k : ℕ) :
    2 * Real.cos θ * Real.cos (((k + 1 : ℕ) : ℝ) * θ) =
      Real.cos ((k : ℝ) * θ) + Real.cos (((k + 1 + 1 : ℕ) : ℝ) * θ) := by
  have e1 : (k : ℝ) * θ = ((k + 1 : ℕ) : ℝ) * θ - θ := by push_cast; ring
  have e2 : ((k + 1 + 1 : ℕ) : ℝ) * θ = ((k + 1 : ℕ) : ℝ) * θ + θ := by push_cast; ring
  rw [e1, e2, Real.cos_sub, Real.cos_add]
  ring

/-- A5. -/
theorem cos_nat_mul_eq_one {θ : ℝ} (h : Real.cos θ = 1) (k : ℕ) :
    Real.cos ((k : ℝ) * θ) = 1 := by
  have hs : Real.sin θ = 0 := by
    have h2 := Real.sin_sq_add_cos_sq θ
    rw [h] at h2
    have h3 : Real.sin θ ^ 2 = 0 := by linarith
    exact pow_eq_zero_iff two_ne_zero |>.1 h3
  induction k with
  | zero => simp
  | succ k ih =>
    have e : ((k + 1 : ℕ) : ℝ) * θ = (k : ℝ) * θ + θ := by push_cast; ring
    rw [e, Real.cos_add, ih, h, hs]
    ring

/-- A6.  Summation by parts, purely algebraic: `C k` stands for `cos (kθ)`, `S k` for `sin (kθ)`. -/
theorem cos_sum_identity (a C S : ℕ → ℝ) (c s D J : ℝ) (hC0 : C 0 = 1) (hC1 : C 1 = c)
    (hS : ∀ k, 2 * s * S (k + 1) = C k - C (k + 1 + 1))
    (hC : ∀ k, 2 * c * C (k + 1) = C k + C (k + 1 + 1)) (M : ℕ) :
    D * (1 - c) * (a 0 + 2 * ∑ k ∈ range M, a (k + 1) * C (k + 1))
        - J * s * (2 * ∑ k ∈ range M, ((k + 1 : ℕ) : ℝ) * a (k + 1) * S (k + 1)) =
      ∑ k ∈ range M, ((D - J * k) * a k - 2 * D * a (k + 1)
            + (D + J * (k + 2)) * a (k + 1 + 1)) * (1 - C (k + 1))
        + ((D - J * M) * a M - (D + J * (M + 1)) * a (M + 1)) * (1 - C (M + 1))
        + (D + J * (M + 1)) * a (M + 1) * (C M - C (M + 1)) := by
  induction M with
  | zero =>
    simp only [Finset.range_zero, Finset.sum_empty, Nat.cast_zero, zero_add, hC0, hC1]
    ring
  | succ M ih =>
    simp only [Finset.sum_range_succ]
    push_cast at ih ⊢
    linear_combination ih - J * ((M : ℝ) + 1) * a (M + 1) * hS M - D * a (M + 1) * hC M

/-- A7.  The criterion. -/
theorem cosPoly_nonneg (a : ℕ → ℝ) (M : ℕ) (D J : ℝ) (hD : 0 < D)
    (ha : ∀ k, k ≤ M → 0 ≤ a k) (haM : a (M + 1) = 0)
    (h2 : ∀ k, k < M → 0 ≤ (D - J * k) * a k - 2 * D * a (k + 1)
      + (D + J * (k + 2)) * a (k + 1 + 1))
    (hM : 0 ≤ (D - J * M) * a M) (θ : ℝ) : 0 ≤ cosPoly a M θ := by
  obtain ⟨θ₀, hmin⟩ := exists_min_cosPoly a M
  have hder : -sinPoly a M θ₀ = 0 :=
    IsLocalMin.hasDerivAt_eq_zero (Filter.Eventually.of_forall hmin) (hasDerivAt_cosPoly a M θ₀)
  have hs0 : sinPoly a M θ₀ = 0 := neg_eq_zero.1 hder
  refine le_trans ?_ (hmin θ)
  by_cases hc : Real.cos θ₀ = 1
  · have h3 : 0 ≤ ∑ k ∈ range M, a (k + 1) * Real.cos (((k + 1 : ℕ) : ℝ) * θ₀) := by
      refine Finset.sum_nonneg fun k hk => ?_
      rw [cos_nat_mul_eq_one hc (k + 1), mul_one]
      exact ha (k + 1) (Finset.mem_range.1 hk)
    have h4 := ha 0 (Nat.zero_le M)
    unfold cosPoly
    linarith
  · have hid : D * (1 - Real.cos θ₀) * cosPoly a M θ₀ - J * Real.sin θ₀ * sinPoly a M θ₀ =
        ∑ k ∈ range M, ((D - J * k) * a k - 2 * D * a (k + 1)
              + (D + J * (k + 2)) * a (k + 1 + 1)) * (1 - Real.cos (((k + 1 : ℕ) : ℝ) * θ₀))
          + ((D - J * M) * a M - (D + J * (M + 1)) * a (M + 1))
              * (1 - Real.cos (((M + 1 : ℕ) : ℝ) * θ₀))
          + (D + J * (M + 1)) * a (M + 1)
              * (Real.cos ((M : ℝ) * θ₀) - Real.cos (((M + 1 : ℕ) : ℝ) * θ₀)) :=
      cos_sum_identity a (fun k => Real.cos ((k : ℝ) * θ₀)) (fun k => Real.sin ((k : ℝ) * θ₀))
        (Real.cos θ₀) (Real.sin θ₀) D J (by simp) (by simp)
        (two_sin_mul_sin θ₀) (two_cos_mul_cos θ₀) M
    have h5 : 0 ≤ ∑ k ∈ range M, ((D - J * k) * a k - 2 * D * a (k + 1)
              + (D + J * (k + 2)) * a (k + 1 + 1)) * (1 - Real.cos (((k + 1 : ℕ) : ℝ) * θ₀)) :=
      Finset.sum_nonneg fun k hk =>
        mul_nonneg (h2 k (Finset.mem_range.1 hk)) (sub_nonneg.2 (Real.cos_le_one _))
    have h6 : 0 ≤ (D - J * M) * a M * (1 - Real.cos (((M + 1 : ℕ) : ℝ) * θ₀)) :=
      mul_nonneg hM (sub_nonneg.2 (Real.cos_le_one _))
    have h7 : 0 < D * (1 - Real.cos θ₀) :=
      mul_pos hD (sub_pos.2 (lt_of_le_of_ne (Real.cos_le_one θ₀) hc))
    have h8 : D * (1 - Real.cos θ₀) * cosPoly a M θ₀ =
        ∑ k ∈ range M, ((D - J * k) * a k - 2 * D * a (k + 1)
              + (D + J * (k + 2)) * a (k + 1 + 1)) * (1 - Real.cos (((k + 1 : ℕ) : ℝ) * θ₀))
          + (D - J * M) * a M * (1 - Real.cos (((M + 1 : ℕ) : ℝ) * θ₀)) := by
      rw [hs0, haM] at hid
      linear_combination hid
    by_contra hneg
    have h9 : D * (1 - Real.cos θ₀) * cosPoly a M θ₀ < 0 :=
      mul_neg_of_pos_of_neg h7 (not_le.1 hneg)
    rw [h8] at h9
    linarith

/-! ### Part B. The coefficients -/

/-- `nodeProd m j k = ∏_{i<j} ((m-i)^2 - k^2)`: the `j`-th Newton polynomial for the nodes
`m^2, (m-1)^2, …`, up to the sign `(-1)^j`, at the node `k^2`. -/
noncomputable def nodeProd (m j k : ℕ) : ℝ :=
  ∏ i ∈ range j, (((m : ℝ) - i) ^ 2 - (k : ℝ) ^ 2)

/-- `kerCoeff m j k = (m + 1 - k) * nodeProd m j k`. -/
noncomputable def kerCoeff (m j k : ℕ) : ℝ := ((m : ℝ) + 1 - k) * nodeProd m j k

/-- B1. -/
theorem nodeProd_zero (m k : ℕ) : nodeProd m 0 k = 1 := by
  simp [nodeProd]

/-- B1. -/
theorem nodeProd_succ (m j k : ℕ) :
    nodeProd m (j + 1) k = nodeProd m j k * (((m : ℝ) - j) ^ 2 - (k : ℝ) ^ 2) := by
  simp only [nodeProd, Finset.prod_range_succ]

/-- B2.  Shift of `k`, by induction on `j`. -/
theorem nodeProd_shift (m j k : ℕ) :
    nodeProd m j (k + 1) * (((m : ℝ) - k) * ((m : ℝ) - j + k + 1)) =
      nodeProd m j k * (((m : ℝ) - j - k) * ((m : ℝ) + k + 1)) := by
  induction j with
  | zero =>
    rw [nodeProd_zero, nodeProd_zero]
    push_cast
    ring
  | succ j ih =>
    rw [nodeProd_succ, nodeProd_succ]
    push_cast
    linear_combination (((m : ℝ) - j - k - 1) * ((m : ℝ) - j + k)) * ih

/-- B3. -/
theorem kerCoeff_shift (m j k : ℕ) :
    kerCoeff m j (k + 1) * (((m : ℝ) - j + k + 1) * ((m : ℝ) + 1 - k)) =
      kerCoeff m j k * (((m : ℝ) - j - k) * ((m : ℝ) + k + 1)) := by
  unfold kerCoeff
  push_cast
  linear_combination ((m : ℝ) + 1 - k) * nodeProd_shift m j k

/-- B4. -/
theorem nodeProd_nonneg (m j k : ℕ) (h : j + k ≤ m) : 0 ≤ nodeProd m j k := by
  unfold nodeProd
  refine Finset.prod_nonneg fun i hi => ?_
  have hi' : i < j := Finset.mem_range.1 hi
  have h1 : (i : ℝ) + k ≤ m := by exact_mod_cast (by omega : i + k ≤ m)
  have h2 : (0 : ℝ) ≤ k := Nat.cast_nonneg k
  have h3 : ((m : ℝ) - i) ^ 2 - (k : ℝ) ^ 2 = ((m : ℝ) - i - k) * ((m : ℝ) - i + k) := by ring
  rw [h3]
  exact mul_nonneg (by linarith) (by linarith)

/-- B4. -/
theorem nodeProd_eq_zero (m j k : ℕ) (h1 : m < j + k) (h2 : k ≤ m) : nodeProd m j k = 0 := by
  unfold nodeProd
  refine Finset.prod_eq_zero (Finset.mem_range.2 (show m - k < j by omega)) ?_
  rw [Nat.cast_sub h2]
  ring

/-- B5. -/
theorem kerCoeff_nonneg (m j k : ℕ) (h : j + k ≤ m) : 0 ≤ kerCoeff m j k := by
  have hk : (k : ℝ) ≤ m := by exact_mod_cast (by omega : k ≤ m)
  exact mul_nonneg (by linarith) (nodeProd_nonneg m j k h)

/-- B5. -/
theorem kerCoeff_eq_zero (m j k : ℕ) (h1 : m < j + k) (h2 : k ≤ m + 1) : kerCoeff m j k = 0 := by
  unfold kerCoeff
  rcases Nat.lt_or_ge m k with h | h
  · obtain rfl : k = m + 1 := by omega
    push_cast
    ring
  · rw [nodeProd_eq_zero m j k h1 h, mul_zero]

/-- B6.  The second difference inequality, pure algebra (`A, B, C` stand for three consecutive
coefficients, `l = m - j - k`). -/
theorem second_diff_nonneg (j k l A B C : ℝ) (hj : 0 ≤ j) (hk : 0 ≤ k) (hl : 0 ≤ l)
    (hjl : 0 < j + l) (hA : 0 ≤ A)
    (h1 : B * ((2 * k + l + 1) * (j + l + 1)) = A * (l * (j + 2 * k + l + 1)))
    (h2 : C * ((2 * k + l + 2) * (j + l)) = B * ((l - 1) * (j + 2 * k + l + 2))) :
    0 ≤ ((k + l) * (j + k + l + 2) - j * k) * A - 2 * ((k + l) * (j + k + l + 2)) * B
        + ((k + l) * (j + k + l + 2) + j * (k + 2)) * C := by
  have hE : 0 < ((2 * k + l + 1) * (j + l + 1)) * ((2 * k + l + 2) * (j + l)) := by positivity
  have hid : ((2 * k + l + 1) * (j + l + 1)) * ((2 * k + l + 2) * (j + l)) *
      (((k + l) * (j + k + l + 2) - j * k) * A - 2 * ((k + l) * (j + k + l + 2)) * B
        + ((k + l) * (j + k + l + 2) + j * (k + 2)) * C) =
      2 * j * k * A * (2 * j * k ^ 3 + 7 * j * k ^ 2 + j * k * l + 7 * j * k + j * l ^ 2 + 2 * j
        + 2 * k ^ 3 + 7 * k ^ 2 + k * l ^ 2 + 7 * k + l ^ 3 + 2) := by
    linear_combination
      (-(2 * ((k + l) * (j + k + l + 2))) * ((2 * k + l + 2) * (j + l))
        + ((k + l) * (j + k + l + 2) + j * (k + 2)) * ((l - 1) * (j + 2 * k + l + 2))) * h1
      + (((k + l) * (j + k + l + 2) + j * (k + 2)) * ((2 * k + l + 1) * (j + l + 1))) * h2
  have hR : 0 ≤ 2 * j * k * A * (2 * j * k ^ 3 + 7 * j * k ^ 2 + j * k * l + 7 * j * k
        + j * l ^ 2 + 2 * j + 2 * k ^ 3 + 7 * k ^ 2 + k * l ^ 2 + 7 * k + l ^ 3 + 2) := by
    positivity
  rw [← hid] at hR
  exact (mul_nonneg_iff_of_pos_left hE).1 hR

/-- B7.  The second difference inequality for the coefficients `kerCoeff m j k`, with
`D = (m - j) (m + 2)` and `J = j`. -/
theorem kerCoeff_second_diff (m j k : ℕ) (hk : k < m) :
    0 ≤ (((m : ℝ) - j) * (m + 2) - j * k) * kerCoeff m j k
        - 2 * (((m : ℝ) - j) * (m + 2)) * kerCoeff m j (k + 1)
        + (((m : ℝ) - j) * (m + 2) + j * (k + 2)) * kerCoeff m j (k + 1 + 1) := by
  rcases Nat.lt_or_ge m (j + k) with h | h
  · rw [kerCoeff_eq_zero m j k h (by omega), kerCoeff_eq_zero m j (k + 1) (by omega) (by omega),
      kerCoeff_eq_zero m j (k + 1 + 1) (by omega) (by omega)]
    simp
  · obtain ⟨l, rfl⟩ := Nat.exists_eq_add_of_le h
    have hjl : (0 : ℝ) < (j : ℝ) + l := by exact_mod_cast (by omega : 0 < j + l)
    have h1 := kerCoeff_shift (j + k + l) j k
    have h2 := kerCoeff_shift (j + k + l) j (k + 1)
    push_cast at h1 h2
    have key := second_diff_nonneg (j : ℝ) k l (kerCoeff (j + k + l) j k)
      (kerCoeff (j + k + l) j (k + 1)) (kerCoeff (j + k + l) j (k + 1 + 1))
      (Nat.cast_nonneg j) (Nat.cast_nonneg k) (Nat.cast_nonneg l)
      hjl (kerCoeff_nonneg (j + k + l) j k (by omega))
      (by linear_combination h1) (by linear_combination h2)
    refine key.trans_eq ?_
    push_cast
    ring

/-! ### Part C. The theorem -/

/-- C1.  The case `j < m`. -/
theorem cosPoly_kerCoeff_nonneg_of_lt (m j : ℕ) (hj : j < m) (θ : ℝ) :
    0 ≤ cosPoly (kerCoeff m j) m θ := by
  have hjm : (j : ℝ) < m := by exact_mod_cast hj
  have hj0 : (0 : ℝ) ≤ j := Nat.cast_nonneg j
  refine cosPoly_nonneg (kerCoeff m j) m (((m : ℝ) - j) * (m + 2)) (j : ℝ)
    (mul_pos (by linarith) (by linarith)) ?_ (kerCoeff_eq_zero m j (m + 1) (by omega) le_rfl)
    (fun k hk => kerCoeff_second_diff m j k hk) ?_ θ
  · intro k hk
    rcases Nat.lt_or_ge m (j + k) with h | h
    · rw [kerCoeff_eq_zero m j k h (by omega)]
    · exact kerCoeff_nonneg m j k h
  · rcases Nat.eq_zero_or_pos j with h | h
    · subst h
      have h1 : 0 ≤ kerCoeff m 0 m := kerCoeff_nonneg m 0 m (by omega)
      refine mul_nonneg ?_ h1
      push_cast
      nlinarith
    · rw [kerCoeff_eq_zero m j m (by omega) (by omega), mul_zero]

/-- C2.  The case `j = m`: the polynomial is a positive constant. -/
theorem cosPoly_kerCoeff_top (m : ℕ) (θ : ℝ) :
    cosPoly (kerCoeff m m) m θ = ((m : ℝ) + 1) * nodeProd m m 0 := by
  have h : ∑ k ∈ range m, kerCoeff m m (k + 1) * Real.cos (((k + 1 : ℕ) : ℝ) * θ) = 0 := by
    refine Finset.sum_eq_zero fun k hk => ?_
    have hk' : k < m := Finset.mem_range.1 hk
    rw [kerCoeff_eq_zero m m (k + 1) (by omega) (by omega), zero_mul]
  unfold cosPoly
  rw [h]
  unfold kerCoeff
  push_cast
  ring

/-- C2.  `nodeProd m j 0 = ∏_{i<j} (m-i)^2 > 0` for `j ≤ m`. -/
theorem nodeProd_pos_at_zero (m j : ℕ) (hj : j ≤ m) : 0 < nodeProd m j 0 := by
  unfold nodeProd
  refine Finset.prod_pos fun i hi => ?_
  have hi' : i < j := Finset.mem_range.1 hi
  have h1 : (i : ℝ) < m := by exact_mod_cast (by omega : i < m)
  have h2 : 0 < (m : ℝ) - i := by linarith
  have h3 : ((m : ℝ) - i) ^ 2 - ((0 : ℕ) : ℝ) ^ 2 = ((m : ℝ) - i) ^ 2 := by push_cast; ring
  rw [h3]
  positivity

/-- C3.  **Step (5).**  `n * T_{n,j}(θ) ≥ 0` for `n = m + 1`, `0 ≤ j ≤ m` and all real `θ`. -/
theorem cosPoly_kerCoeff_nonneg (m j : ℕ) (hj : j ≤ m) (θ : ℝ) :
    0 ≤ cosPoly (kerCoeff m j) m θ := by
  rcases Nat.lt_or_ge j m with h | h
  · exact cosPoly_kerCoeff_nonneg_of_lt m j h θ
  · obtain rfl : j = m := le_antisymm hj h
    rw [cosPoly_kerCoeff_top]
    have h1 := nodeProd_pos_at_zero j j le_rfl
    positivity

/-! ### Part D. The forms in which the theorem is used -/

/-- D1. -/
theorem cosPoly_congr {a b : ℕ → ℝ} {M : ℕ} (h : ∀ k, k ≤ M → a k = b k) (θ : ℝ) :
    cosPoly a M θ = cosPoly b M θ := by
  unfold cosPoly
  rw [h 0 (Nat.zero_le M)]
  congr 2
  refine Finset.sum_congr rfl fun k hk => ?_
  rw [h (k + 1) (Finset.mem_range.1 hk)]

/-- D1. -/
theorem cosPoly_add_smul (a b : ℕ → ℝ) (t : ℝ) (M : ℕ) (θ : ℝ) :
    cosPoly (fun k => a k + t * b k) M θ = cosPoly a M θ + t * cosPoly b M θ := by
  induction M with
  | zero => simp only [cosPoly_zero]
  | succ M ih =>
    rw [cosPoly_succ, cosPoly_succ, cosPoly_succ, ih]
    ring

/-- D2.  Nonnegative combinations of the `T_{n,j}`, with the coefficient of the constant
polynomial `T_{n,m}` made explicit. -/
theorem newton_cosPoly_ge (m : ℕ) (A φ : ℕ → ℝ) (hA : ∀ j, j ≤ m → 0 ≤ A j)
    (hφ : ∀ k, k ≤ m → φ k = ∑ j ∈ range (m + 1), A j * nodeProd m j k) (θ : ℝ) :
    A m * (((m : ℝ) + 1) * nodeProd m m 0) ≤ cosPoly (fun k => ((m : ℝ) + 1 - k) * φ k) m θ := by
  have h0 : ∀ J, J ≤ m → 0 ≤ cosPoly (fun k => ∑ j ∈ range J, A j * kerCoeff m j k) m θ := by
    intro J
    induction J with
    | zero =>
      intro _
      have e : cosPoly (fun k => ∑ j ∈ range 0, A j * kerCoeff m j k) m θ = 0 := by
        unfold cosPoly
        simp
      rw [e]
    | succ J ih =>
      intro hJ
      have e : (fun k => ∑ j ∈ range (J + 1), A j * kerCoeff m j k) =
          fun k => (∑ j ∈ range J, A j * kerCoeff m j k) + A J * kerCoeff m J k := by
        funext k
        rw [Finset.sum_range_succ]
      rw [e, cosPoly_add_smul (fun k => ∑ j ∈ range J, A j * kerCoeff m j k) (kerCoeff m J)
        (A J) m θ]
      exact add_nonneg (ih (by omega)) (mul_nonneg (hA J (by omega))
        (cosPoly_kerCoeff_nonneg m J (by omega) θ))
  have h1 : ∀ k, k ≤ m → ((m : ℝ) + 1 - k) * φ k =
      (∑ j ∈ range m, A j * kerCoeff m j k) + A m * kerCoeff m m k := by
    intro k hk
    rw [hφ k hk, ← Finset.sum_range_succ (fun j => A j * kerCoeff m j k), Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    unfold kerCoeff
    ring
  rw [cosPoly_congr h1 θ,
    cosPoly_add_smul (fun k => ∑ j ∈ range m, A j * kerCoeff m j k) (kerCoeff m m) (A m) m θ,
    cosPoly_kerCoeff_top]
  have h2 := h0 m le_rfl
  linarith

/-- D3.  Discrete form of the theorem on cosine sums: if `φ` has nonnegative Newton coefficients
for the nodes `m^2, (m-1)^2, …, 0`, then `∑_{|k|≤m} (m+1-|k|) φ(k) e^{ikθ} ≥ 0`. -/
theorem newton_cosPoly_nonneg (m : ℕ) (A φ : ℕ → ℝ) (hA : ∀ j, j ≤ m → 0 ≤ A j)
    (hφ : ∀ k, k ≤ m → φ k = ∑ j ∈ range (m + 1), A j * nodeProd m j k) (θ : ℝ) :
    0 ≤ cosPoly (fun k => ((m : ℝ) + 1 - k) * φ k) m θ := by
  refine le_trans ?_ (newton_cosPoly_ge m A φ hA hφ θ)
  have h1 := nodeProd_pos_at_zero m m le_rfl
  have h2 := hA m le_rfl
  positivity

/-- D4.  Powers of a complex number of modulus one. -/
theorem exists_angle {u : ℂ} (hu : Complex.normSq u = 1) :
    ∃ θ : ℝ, ∀ k : ℕ,
      (u ^ k).re = Real.cos ((k : ℝ) * θ) ∧ (u ^ k).im = Real.sin ((k : ℝ) * θ) := by
  have hn : ‖u‖ = 1 := by
    have h := Complex.normSq_eq_norm_sq u
    rw [hu] at h
    exact (pow_eq_one_iff_of_nonneg (norm_nonneg u) two_ne_zero).1 h.symm
  have hu0 : u ≠ 0 := by
    rintro rfl
    simp at hn
  have hc : Real.cos (Complex.arg u) = u.re := by rw [Complex.cos_arg hu0, hn, div_one]
  have hs : Real.sin (Complex.arg u) = u.im := by rw [Complex.sin_arg, hn, div_one]
  refine ⟨Complex.arg u, fun k => ?_⟩
  induction k with
  | zero => simp
  | succ k ih =>
    have e : ((k + 1 : ℕ) : ℝ) * Complex.arg u = (k : ℝ) * Complex.arg u + Complex.arg u := by
      push_cast
      ring
    rw [e, Real.cos_add, Real.sin_add, hc, hs, pow_succ, Complex.mul_re, Complex.mul_im,
      ih.1, ih.2]
    exact ⟨rfl, by ring⟩

/-- D5.  D3 for a complex number `u` of modulus one, with the weights `1 - k/n`, `n = m + 1`. -/
theorem newton_re_pow_nonneg (m : ℕ) (A φ : ℕ → ℝ) (hA : ∀ j, j ≤ m → 0 ≤ A j)
    (hφ : ∀ k, k ≤ m → φ k = ∑ j ∈ range (m + 1), A j * nodeProd m j k)
    {u : ℂ} (hu : Complex.normSq u = 1) :
    0 ≤ φ 0 + 2 * ∑ k ∈ range m,
      (1 - ((k + 1 : ℕ) : ℝ) / ((m : ℝ) + 1)) * φ (k + 1) * (u ^ (k + 1)).re := by
  obtain ⟨θ, hθ⟩ := exists_angle hu
  have h := newton_cosPoly_nonneg m A φ hA hφ θ
  have hm : (0 : ℝ) < (m : ℝ) + 1 := by positivity
  have e : cosPoly (fun k => ((m : ℝ) + 1 - k) * φ k) m θ = ((m : ℝ) + 1) *
      (φ 0 + 2 * ∑ k ∈ range m,
        (1 - ((k + 1 : ℕ) : ℝ) / ((m : ℝ) + 1)) * φ (k + 1) * (u ^ (k + 1)).re) := by
    have e1 : ∀ k ∈ range m, ((m : ℝ) + 1 - ((k + 1 : ℕ) : ℝ)) * φ (k + 1)
          * Real.cos (((k + 1 : ℕ) : ℝ) * θ) =
        ((m : ℝ) + 1) * ((1 - ((k + 1 : ℕ) : ℝ) / ((m : ℝ) + 1)) * φ (k + 1)
          * (u ^ (k + 1)).re) := by
      intro k _
      rw [(hθ (k + 1)).1]
      field_simp
    simp only [cosPoly]
    rw [Finset.sum_congr rfl e1, ← Finset.mul_sum, Nat.cast_zero]
    ring
  rw [e] at h
  exact (mul_nonneg_iff_of_pos_left hm).1 h

/-- D6.  Strict form: a constant term `E > φ 0` makes the kernel strictly positive. -/
theorem newton_re_pow_pos (m : ℕ) (A φ : ℕ → ℝ) (hA : ∀ j, j ≤ m → 0 ≤ A j)
    (hφ : ∀ k, k ≤ m → φ k = ∑ j ∈ range (m + 1), A j * nodeProd m j k)
    {u : ℂ} (hu : Complex.normSq u = 1) {E : ℝ} (hE : φ 0 < E) :
    0 < E + 2 * ∑ k ∈ range m,
      (1 - ((k + 1 : ℕ) : ℝ) / ((m : ℝ) + 1)) * φ (k + 1) * (u ^ (k + 1)).re := by
  have h := newton_re_pow_nonneg m A φ hA hφ hu
  linarith

/-- D7.  The Fejér kernel (`φ = 1`, the case of equal moduli). -/
theorem fejer_re_pow_nonneg (m : ℕ) {u : ℂ} (hu : Complex.normSq u = 1) :
    0 ≤ 1 + 2 * ∑ k ∈ range m,
      (1 - ((k + 1 : ℕ) : ℝ) / ((m : ℝ) + 1)) * (u ^ (k + 1)).re := by
  have h := newton_re_pow_nonneg m (fun j => if j = 0 then 1 else 0) (fun _ => 1)
    (fun j _ => by split_ifs <;> norm_num)
    (fun k _ => by
      rw [Finset.sum_eq_single 0]
      · simp [nodeProd_zero]
      · intro j _ hj
        simp [hj]
      · simp) hu
  simpa only [mul_one] using h

/-- D8.  The value of the Fejér kernel at `u = 1` (the diagonal terms of the paired test). -/
theorem fejer_at_one (m : ℕ) :
    1 + 2 * ∑ k ∈ range m, (1 - ((k + 1 : ℕ) : ℝ) / ((m : ℝ) + 1)) = (m : ℝ) + 1 := by
  have hm : (m : ℝ) + 1 ≠ 0 := by positivity
  have h : ∀ M : ℕ, ∑ k ∈ range M, (1 - ((k + 1 : ℕ) : ℝ) / ((m : ℝ) + 1)) =
      M - (M : ℝ) * (M + 1) / (2 * ((m : ℝ) + 1)) := by
    intro M
    induction M with
    | zero => simp
    | succ M ih =>
      rw [Finset.sum_range_succ, ih]
      push_cast
      field_simp
      ring
  rw [h m]
  field_simp
  ring

/-- D9.  The polynomials `T_{n,j}(θ) = ∑_{|k|<n} (1 - |k|/n) ∏_{i<j} ((n-1-i)^2 - k^2) e^{ikθ}`
literally as in the plan (`k` and `-k` taken together). -/
noncomputable def kernelT (n j : ℕ) (θ : ℝ) : ℝ :=
  ∏ i ∈ range j, ((n : ℝ) - 1 - i) ^ 2 +
    2 * ∑ k ∈ range (n - 1), (1 - ((k + 1 : ℕ) : ℝ) / n) *
      (∏ i ∈ range j, (((n : ℝ) - 1 - i) ^ 2 - ((k + 1 : ℕ) : ℝ) ^ 2)) *
        Real.cos (((k + 1 : ℕ) : ℝ) * θ)

/-- D9. -/
theorem kernelT_eq (m j : ℕ) (θ : ℝ) :
    ((m : ℝ) + 1) * kernelT (m + 1) j θ = cosPoly (kerCoeff m j) m θ := by
  have hm : (m : ℝ) + 1 ≠ 0 := by positivity
  have e0 : ∏ i ∈ range j, (((m + 1 : ℕ) : ℝ) - 1 - i) ^ 2 = nodeProd m j 0 := by
    unfold nodeProd
    refine Finset.prod_congr rfl fun i _ => ?_
    push_cast
    ring
  have e1 : ∀ k : ℕ, ∏ i ∈ range j, ((((m + 1 : ℕ) : ℝ) - 1 - i) ^ 2 - ((k + 1 : ℕ) : ℝ) ^ 2) =
      nodeProd m j (k + 1) := by
    intro k
    unfold nodeProd
    refine Finset.prod_congr rfl fun i _ => ?_
    push_cast
    ring
  unfold kernelT cosPoly
  rw [e0, Nat.add_sub_cancel, mul_add, mul_left_comm, Finset.mul_sum]
  congr 1
  · unfold kerCoeff
    push_cast
    ring
  · congr 1
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [e1 k]
    unfold kerCoeff
    push_cast
    field_simp

/-- D9.  **Step (5) in the notation of the plan.** -/
theorem kernelT_nonneg (n j : ℕ) (hj : j < n) (θ : ℝ) : 0 ≤ kernelT n j θ := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have hm : (0 : ℝ) < (m : ℝ) + 1 := by positivity
  have h := cosPoly_kerCoeff_nonneg m j (by omega) θ
  rw [← kernelT_eq] at h
  exact (mul_nonneg_iff_of_pos_left hm).1 h

/-- D9.  The top polynomial is a positive constant. -/
theorem kernelT_top (m : ℕ) (θ : ℝ) : kernelT (m + 1) m θ = nodeProd m m 0 := by
  have hm : (m : ℝ) + 1 ≠ 0 := by positivity
  have h := kernelT_eq m m θ
  rw [cosPoly_kerCoeff_top] at h
  exact mul_left_cancel₀ hm h

/-- D10.  The single polynomials at a point `w` of the unit circle, as a sum over `0 ≤ k ≤ m` with
the weights `1, 2, 2, …`: the form that the assembly of the proof uses. -/
theorem kernel_sum_nonneg (m j : ℕ) (hj : j ≤ m) {w : ℂ} (hw : Complex.normSq w = 1) :
    0 ≤ ∑ k ∈ range (m + 1), (if k = 0 then (1 : ℝ) else 2) * (1 - (k : ℝ) / ((m : ℝ) + 1)) *
      (w ^ k).re * nodeProd m j k := by
  obtain ⟨θ, hθ⟩ := exists_angle hw
  have hm : (0 : ℝ) < (m : ℝ) + 1 := by positivity
  have h := cosPoly_kerCoeff_nonneg m j hj θ
  have e : cosPoly (kerCoeff m j) m θ = ((m : ℝ) + 1) *
      ∑ k ∈ range (m + 1), (if k = 0 then (1 : ℝ) else 2) * (1 - (k : ℝ) / ((m : ℝ) + 1)) *
        (w ^ k).re * nodeProd m j k := by
    rw [Finset.sum_range_succ', mul_add, Finset.mul_sum, add_comm]
    unfold cosPoly
    rw [Finset.mul_sum]
    congr 1
    · unfold kerCoeff
      simp
    · refine Finset.sum_congr rfl fun k _ => ?_
      rw [(hθ (k + 1)).1, ite_eq_right (Nat.succ_ne_zero k)]
      unfold kerCoeff
      field_simp
  rw [e] at h
  exact (mul_nonneg_iff_of_pos_left hm).1 h

/-- E1 (optional).  Symmetric sums over the integers `|k| ≤ M`. -/
theorem sum_Ioo_int (f : ℤ → ℂ) (M : ℕ) :
    ∑ k ∈ Finset.Ioo (-((M + 1 : ℕ) : ℤ)) ((M + 1 : ℕ) : ℤ), f k =
      f 0 + ∑ k ∈ range M, (f ((k + 1 : ℕ) : ℤ) + f (-((k + 1 : ℕ) : ℤ))) := by
  induction M with
  | zero =>
    have h : Finset.Ioo (-((0 + 1 : ℕ) : ℤ)) ((0 + 1 : ℕ) : ℤ) = {0} := by
      ext x
      simp only [Finset.mem_Ioo, Finset.mem_singleton]
      omega
    rw [h]
    simp
  | succ M ih =>
    have h : Finset.Ioo (-((M + 1 + 1 : ℕ) : ℤ)) ((M + 1 + 1 : ℕ) : ℤ) =
        insert ((M + 1 : ℕ) : ℤ) (insert (-((M + 1 : ℕ) : ℤ))
          (Finset.Ioo (-((M + 1 : ℕ) : ℤ)) ((M + 1 : ℕ) : ℤ))) := by
      ext x
      simp only [Finset.mem_Ioo, Finset.mem_insert]
      omega
    rw [h, Finset.sum_insert, Finset.sum_insert, ih, Finset.sum_range_succ]
    · ring
    · simp
    · simp only [Finset.mem_insert, Finset.mem_Ioo]
      omega

/-- E2 (optional).  `kernelT n j θ` is literally
`∑_{|k|<n} (1 - |k|/n) ∏_{i<j} ((n-1-i)^2 - k^2) e^{ikθ}`. -/
theorem kernelT_eq_sum_exp (n j : ℕ) (hn : 0 < n) (θ : ℝ) :
    ∑ k ∈ Finset.Ioo (-(n : ℤ)) (n : ℤ),
      (((1 - |(k : ℝ)| / n) * ∏ i ∈ range j, (((n : ℝ) - 1 - i) ^ 2 - (k : ℝ) ^ 2) : ℝ) : ℂ) *
        Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I) = ((kernelT n j θ : ℝ) : ℂ) := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have hc : ∀ x : ℝ, Complex.exp ((x : ℂ) * Complex.I) + Complex.exp (((-x : ℝ) : ℂ) * Complex.I) =
      ((2 * Real.cos x : ℝ) : ℂ) := by
    intro x
    rw [Complex.ofReal_neg, Complex.exp_mul_I, Complex.exp_mul_I, Complex.cos_neg, Complex.sin_neg]
    push_cast
    ring
  rw [sum_Ioo_int]
  have h0 : (((1 - |((0 : ℤ) : ℝ)| / ((m + 1 : ℕ) : ℝ)) *
      ∏ i ∈ range j, ((((m + 1 : ℕ) : ℝ) - 1 - i) ^ 2 - ((0 : ℤ) : ℝ) ^ 2) : ℝ) : ℂ) *
        Complex.exp (((((0 : ℤ) : ℝ) * θ : ℝ) : ℂ) * Complex.I) =
      ((∏ i ∈ range j, (((m + 1 : ℕ) : ℝ) - 1 - i) ^ 2 : ℝ) : ℂ) := by
    simp
  rw [h0]
  unfold kernelT
  rw [Nat.add_sub_cancel, Complex.ofReal_add, Finset.mul_sum, Complex.ofReal_sum]
  congr 1
  refine Finset.sum_congr rfl fun k _ => ?_
  have hk : |(((k + 1 : ℕ) : ℤ) : ℝ)| = ((k + 1 : ℕ) : ℝ) := by
    rw [Int.cast_natCast]
    exact abs_of_nonneg (Nat.cast_nonneg _)
  have hk' : |((-((k + 1 : ℕ) : ℤ) : ℤ) : ℝ)| = ((k + 1 : ℕ) : ℝ) := by
    rw [Int.cast_neg, abs_neg, hk]
  have hneg : ((-((k + 1 : ℕ) : ℤ) : ℤ) : ℝ) = -((k + 1 : ℕ) : ℝ) := by
    rw [Int.cast_neg, Int.cast_natCast]
  rw [hk, hk', hneg, Int.cast_natCast, neg_sq, neg_mul, ← mul_add, hc, ← Complex.ofReal_mul]
  congr 1
  ring

end NR
