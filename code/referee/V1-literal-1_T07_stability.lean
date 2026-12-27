import NRConjecture.Literal

/-! Test 7: the stability estimate `theorem_1_5_i_stability`.

(a) the set of regular `n`-gons is not empty, so `Metric.infDist` is the usual distance;
(b) the denominators are positive, so there is no division by zero;
(c) every constant `C` for which the estimate holds (already for `H = 0` only) is positive; so `∃ C : ℝ` is the same as `∃ C > 0`;
(d) the integral in the statement is the coefficient of `e^{-ikt}`, whatever the trigonometric polynomial is;
(e) the wording of the paper, with numbers `E_k` such that `(-1)^k E_k` is the coefficient of `e^{-ikt}`, and with `C > 0`. -/

open Finset

noncomputable section

/-- the labelled regular `n`-gons, as in the statement -/
def Rn (n : ℕ) : Set (EuclideanSpace ℂ (Fin n)) := {y : EuclideanSpace ℂ (Fin n) | ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
  y j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)}

/-- the sum under the root in the statement -/
def Sg (n : ℕ) (H : ℝ) (x : EuclideanSpace ℂ (Fin n)) : ℝ :=
  ∑ k ∈ Icc 1 (n - 1), ‖(1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi),
          ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ (n - 1) : ℝ) : ℂ) * Complex.exp (k * t * Complex.I)‖ ^ 2 /
        (‖x‖ ^ (2 * k) * (1 + H + ‖x‖ ^ 2) ^ (2 * (n - 1 - k)))

/-- the statement of the file, with these abbreviations -/
theorem stab {n : ℕ} (hn : 2 ≤ n) : ∃ C : ℝ, ∀ H : ℝ, -1 ≤ H → ∀ x : EuclideanSpace ℂ (Fin n), x ≠ 0 →
    Metric.infDist x (Rn n) ≤ C * ‖x‖ * √(Sg n H x) := NR.Literal.theorem_1_5_i_stability hn

/-- (a) -/
theorem Rn_nonempty (n : ℕ) : (Rn n).Nonempty :=
  ⟨WithLp.toLp 2 fun j => ((1 : ℝ) : ℂ) * Complex.exp (((0 + 2 * Real.pi * ((j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I),
    1, 0, 1, one_pos, fun _ => rfl⟩

/-- (a) for every `ε > 0` there is a regular `n`-gon whose Euclidean distance from `x` is less than the infimum plus `ε` -/
example {n : ℕ} (x : EuclideanSpace ℂ (Fin n)) {ε : ℝ} (hε : 0 < ε) :
    ∃ y ∈ Rn n, √(∑ j, ‖x j - y j‖ ^ 2) < Metric.infDist x (Rn n) + ε := by
  obtain ⟨y, hy, h⟩ := (Metric.infDist_lt_iff (Rn_nonempty n)).1 (lt_add_of_pos_right (Metric.infDist x (Rn n)) hε)
  refine ⟨y, hy, ?_⟩
  rw [EuclideanSpace.dist_eq] at h
  simpa only [dist_eq_norm] using h

/-- (b) -/
theorem den_pos {n : ℕ} {H : ℝ} (hH : -1 ≤ H) {x : EuclideanSpace ℂ (Fin n)} (hx : x ≠ 0) (k : ℕ) :
    0 < ‖x‖ ^ (2 * k) * (1 + H + ‖x‖ ^ 2) ^ (2 * (n - 1 - k)) := by
  have h1 : 0 < ‖x‖ := norm_pos_iff.2 hx
  have h2 : 0 < 1 + H + ‖x‖ ^ 2 := by nlinarith [pow_pos h1 2]
  positivity

/-- the natural number subtractions in the exponent are exact, `2 (n - 1 - k)` is the number of the paper -/
example {n k : ℕ} (hn : 2 ≤ n) (hk : k ∈ Icc 1 (n - 1)) : ((2 * (n - 1 - k) : ℕ) : ℤ) = 2 * ((n : ℤ) - 1 - k) := by
  rw [Finset.mem_Icc] at hk; omega

/-- the coordinates of a regular `n`-gon have the sum `0` -/
theorem sum_zero {n : ℕ} (hn : 2 ≤ n) {y : EuclideanSpace ℂ (Fin n)} (hy : y ∈ Rn n) : ∑ j, y j = 0 := by
  obtain ⟨r, t, σ, -, h⟩ := hy
  have hn0 : (n : ℂ) ≠ 0 := by exact_mod_cast (by omega : n ≠ 0)
  have e : ∀ j, y j = (r : ℂ) * Complex.exp (t * Complex.I) * Complex.exp (2 * Real.pi * Complex.I / n) ^ (σ j : ℕ) := by
    intro j
    rw [h, ← Complex.exp_natCast_mul, mul_assoc (r : ℂ), ← Complex.exp_add]
    congr 2; push_cast; field_simp
  simp only [e]
  rw [← Finset.mul_sum, Equiv.sum_comp σ (fun j : Fin n => Complex.exp (2 * Real.pi * Complex.I / n) ^ (j : ℕ)),
    Fin.sum_univ_eq_sum_range (fun j => Complex.exp (2 * Real.pi * Complex.I / n) ^ j) n,
    (Complex.isPrimitiveRoot_exp n (by omega)).geom_sum_eq_zero (by omega), mul_zero]

/-- (c) a constant for which the estimate holds, even if only for `H = 0`, is positive.  So a "negative or zero `C`" cannot occur. -/
theorem C_pos {n : ℕ} (hn : 2 ≤ n) {C : ℝ} (h : ∀ x : EuclideanSpace ℂ (Fin n), x ≠ 0 →
    Metric.infDist x (Rn n) ≤ C * ‖x‖ * √(Sg n 0 x)) : 0 < C := by
  by_contra! hC
  let i0 : Fin n := ⟨0, by omega⟩
  let x : EuclideanSpace ℂ (Fin n) := EuclideanSpace.single i0 1
  have hx1 : ∑ j, x j = 1 := by simp [x]
  have hx : x ≠ 0 := fun h0 => by rw [h0] at hx1; simp at hx1
  have h1 : Metric.infDist x (Rn n) ≤ 0 :=
    (h x hx).trans (mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonpos_of_nonneg hC (norm_nonneg x)) (Real.sqrt_nonneg _))
  have h2 : x ∈ closure (Rn n) := (Metric.mem_closure_iff_infDist_zero (Rn_nonempty n)).2 (le_antisymm h1 Metric.infDist_nonneg)
  have h3 : IsClosed {y : EuclideanSpace ℂ (Fin n) | ∑ j, y j = 0} := isClosed_eq (by fun_prop) continuous_const
  have h4 : x ∈ {y : EuclideanSpace ℂ (Fin n) | ∑ j, y j = 0} := closure_minimal (fun y hy => sum_zero hn hy) h3 h2
  have h5 : ∑ j, x j = 0 := h4
  rw [hx1] at h5; exact one_ne_zero h5

/-- (d) the integral is the coefficient of `e^{-ikt}` of every trigonometric polynomial -/
theorem coeff {m : ℕ} {c : ℤ → ℂ} {f : ℝ → ℂ} (hf : ∀ t : ℝ, f t = ∑ l ∈ Icc (-(m : ℤ)) m, c l * Complex.exp (l * t * Complex.I))
    {k : ℕ} (hk : k ≤ m) :
    (1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi), f t * Complex.exp (k * t * Complex.I) = c (-(k : ℤ)) := by
  have h1 : ∀ t : ℝ, f t * Complex.exp (k * t * Complex.I) =
      ∑ l ∈ Icc (-(m : ℤ)) m, c l * Complex.exp ((((l + k : ℤ) : ℂ) * Complex.I) * t) := by
    intro t
    rw [hf, Finset.sum_mul]
    refine Finset.sum_congr rfl fun l _ => ?_
    rw [mul_assoc, ← Complex.exp_add]; congr 2; push_cast; ring
  rw [intervalIntegral.integral_congr fun t _ => h1 t,
    intervalIntegral.integral_finsetSum fun l _ => (by fun_prop : Continuous fun t : ℝ =>
      c l * Complex.exp ((((l + k : ℤ) : ℂ) * Complex.I) * t)).intervalIntegrable _ _]
  simp only [intervalIntegral.integral_const_mul, NR.Literal.integral_exp]
  rw [Finset.sum_eq_single (-(k : ℤ))]
  · have hpi : (Real.pi : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 Real.pi_ne_zero
    rw [neg_add_cancel, ite_eq_left rfl]; field_simp
  · intro l _ hl; rw [ite_eq_right (by omega), mul_zero]
  · intro h; exact absurd (Finset.mem_Icc.2 ⟨by omega, by omega⟩) h

/-- (e) **Theorems 1.3(ii) and 1.5(i)** in the words of the paper: there is a constant `C > 0`, which depends on `n` only, such that for all
`H ≥ -1` and `x ≠ 0` the estimate holds, where `(-1)^k E_k` is the coefficient of `e^{-ikt}` in `∑_j (H + |e^{it} - x_j|²)^(n-1)`. -/
theorem paper_form {n : ℕ} (hn : 2 ≤ n) : ∃ C : ℝ, 0 < C ∧ ∀ H : ℝ, -1 ≤ H → ∀ x : EuclideanSpace ℂ (Fin n), x ≠ 0 →
    ∀ (c : ℤ → ℂ) (E : ℕ → ℂ), (∀ t : ℝ, ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ (n - 1) : ℝ) : ℂ) =
        ∑ l ∈ Icc (-((n - 1 : ℕ) : ℤ)) ((n - 1 : ℕ) : ℤ), c l * Complex.exp (l * t * Complex.I)) →
      (∀ k, 1 ≤ k → k ≤ n - 1 → (-1) ^ k * E k = c (-(k : ℤ))) →
      Metric.infDist x (Rn n) ≤ C * ‖x‖ * √(∑ k ∈ Icc 1 (n - 1), ‖E k‖ ^ 2 / (‖x‖ ^ (2 * k) * (1 + H + ‖x‖ ^ 2) ^ (2 * (n - 1 - k)))) := by
  obtain ⟨C, hC⟩ := stab hn
  refine ⟨C, C_pos hn fun x hx => hC 0 (by norm_num) x hx, fun H hH x hx c E hc hE => (hC H hH x hx).trans (le_of_eq ?_)⟩
  congr 2
  refine Finset.sum_congr rfl fun k hk => ?_
  rw [coeff hc (Finset.mem_Icc.1 hk).2, ← hE k (Finset.mem_Icc.1 hk).1 (Finset.mem_Icc.1 hk).2, norm_mul, norm_pow, norm_neg, norm_one,
    one_pow, one_mul]

#print axioms C_pos
#print axioms coeff
#print axioms paper_form

end
