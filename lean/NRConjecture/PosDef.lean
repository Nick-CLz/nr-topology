module

public import NRConjecture.Kernel
public import Mathlib.Analysis.Calculus.Deriv.MeanValue
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Topology.UniformSpace.HeineCantor

@[expose] public section

/-!
# A criterion for cosine sums with coefficients from a function of a real variable

`posdef_of_deriv`: let `a' = -φ - 2μ x a` on `[0, m]` with `μ ≥ 0`, `φ' ≤ 0`, `φ(m) ≥ 0` and `a(m) = 0`.  Then
`a(0) + 2 ∑_{k=1}^m a(k) cos (kθ) ≥ 0` for all real `θ`.

Part A: the mean of a cosine sum over the points `(θ + 2πl)/q`, `0 ≤ l < q`, keeps the coefficients whose index is a multiple of `q`.
Part B: if `φ' ≤ -ε < 0`, then the coefficients `a(i/q)` satisfy the hypotheses of the criterion `cosPoly_nonneg` for large `q`.
Part C: the general case follows with the perturbation `a + η (e^{-λx} - e^{-λm})`, `λ = 2μm + 1`, `η → 0`.
-/

open Finset

namespace NR

/-! ### Part A. Averaging -/

/-- The sum of `cos (i t)` over the `q` points `t = (θ + 2πl)/q`. -/
theorem posdef_sum_cos {q : ℕ} (hq : 0 < q) (i : ℕ) (θ : ℝ) :
    ∑ l ∈ range q, Real.cos ((i : ℝ) * ((θ + 2 * Real.pi * l) / q)) =
      if q ∣ i then (q : ℝ) * Real.cos ((i : ℝ) * (θ / q)) else 0 := by
  have hq0 : (q : ℝ) ≠ 0 := Nat.cast_ne_zero.2 hq.ne'
  split_ifs with h
  · obtain ⟨j, rfl⟩ := h
    have h1 : ∀ l ∈ range q, Real.cos (((q * j : ℕ) : ℝ) * ((θ + 2 * Real.pi * l) / q)) =
        Real.cos (((q * j : ℕ) : ℝ) * (θ / q)) := by
      intro l _
      rw [← Real.cos_add_nat_mul_two_pi (((q * j : ℕ) : ℝ) * (θ / q)) (j * l)]
      congr 1
      push_cast
      field_simp
    rw [Finset.sum_congr rfl h1, Finset.sum_const, card_range, nsmul_eq_mul]
  · have hs : Real.sin (Real.pi * i / q) ≠ 0 := by
      intro h0
      obtain ⟨n, hn⟩ := Real.sin_eq_zero_iff.1 h0
      refine h ?_
      have h1 : ((n * q : ℤ) : ℝ) = ((i : ℤ) : ℝ) := by
        push_cast
        refine mul_left_cancel₀ Real.pi_ne_zero ?_
        rw [eq_div_iff hq0] at hn
        linear_combination hn
      have h2 : n * q = (i : ℤ) := Int.cast_injective h1
      exact Int.natCast_dvd_natCast.1 ⟨n, by rw [← h2, mul_comm]⟩
    -- the sum telescopes after multiplication by `2 sin (πi/q)`
    have h1 : ∀ l ∈ range q, 2 * Real.sin (Real.pi * i / q) * Real.cos ((i : ℝ) * ((θ + 2 * Real.pi * l) / q)) =
        Real.sin ((i : ℝ) * (θ / q) - Real.pi * i / q + ((l + 1 : ℕ) : ℝ) * (2 * (Real.pi * i / q))) -
          Real.sin ((i : ℝ) * (θ / q) - Real.pi * i / q + (l : ℝ) * (2 * (Real.pi * i / q))) := by
      intro l _
      have e1 : (i : ℝ) * (θ / q) - Real.pi * i / q + ((l + 1 : ℕ) : ℝ) * (2 * (Real.pi * i / q)) =
          (i : ℝ) * ((θ + 2 * Real.pi * l) / q) + Real.pi * i / q := by
        push_cast
        ring
      have e2 : (i : ℝ) * (θ / q) - Real.pi * i / q + (l : ℝ) * (2 * (Real.pi * i / q)) =
          (i : ℝ) * ((θ + 2 * Real.pi * l) / q) - Real.pi * i / q := by
        ring
      rw [e1, e2, Real.sin_add, Real.sin_sub]
      ring
    have h2 := Finset.sum_congr rfl h1
    rw [← Finset.mul_sum, Finset.sum_range_sub (fun l : ℕ =>
      Real.sin ((i : ℝ) * (θ / q) - Real.pi * i / q + (l : ℝ) * (2 * (Real.pi * i / q)))) q] at h2
    have e3 : (i : ℝ) * (θ / q) - Real.pi * i / q + (q : ℝ) * (2 * (Real.pi * i / q)) =
        (i : ℝ) * (θ / q) - Real.pi * i / q + (i : ℝ) * (2 * Real.pi) := by
      field_simp
    rw [e3, Real.sin_add_nat_mul_two_pi, Nat.cast_zero, zero_mul, add_zero, sub_self] at h2
    exact (mul_eq_zero.1 h2).resolve_left (mul_ne_zero two_ne_zero hs)

/-- A sum over the multiples of `q` in `[1, q m]`. -/
theorem posdef_sum_multiples {q : ℕ} (hq : 0 < q) (f : ℕ → ℝ) (m : ℕ) :
    ∑ i ∈ range (q * m), (if q ∣ i + 1 then f (i + 1) else 0) = ∑ k ∈ range m, f (q * (k + 1)) := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [Nat.mul_succ, Finset.sum_range_add, ih, Finset.sum_range_succ]
    congr 1
    rw [Finset.sum_eq_single (q - 1)]
    · have e : q * m + (q - 1) + 1 = q * (m + 1) := by
        rw [Nat.mul_succ]
        omega
      rw [e, ite_eq_left (Dvd.intro _ rfl)]
    · intro j hj hj1
      refine ite_eq_right fun hd => hj1 ?_
      have h1 : q ∣ j + 1 := (Nat.dvd_add_right (Dvd.intro m rfl : q ∣ q * m)).1 (by rwa [← add_assoc])
      have h2 := Nat.le_of_dvd (Nat.succ_pos j) h1
      have h3 := mem_range.1 hj
      omega
    · intro h
      exact absurd (mem_range.2 (Nat.sub_lt hq one_pos)) h

/-- The mean over the `q` points `(θ + 2πl)/q` keeps the coefficients whose index is a multiple of `q`. -/
theorem posdef_average {q : ℕ} (hq : 0 < q) (b : ℕ → ℝ) (m : ℕ) (θ : ℝ) :
    ∑ l ∈ range q, cosPoly b (q * m) ((θ + 2 * Real.pi * l) / q) = q * cosPoly (fun k => b (q * k)) m θ := by
  have hq0 : (q : ℝ) ≠ 0 := Nat.cast_ne_zero.2 hq.ne'
  have h1 : ∑ l ∈ range q, ∑ i ∈ range (q * m), b (i + 1) *
      Real.cos (((i + 1 : ℕ) : ℝ) * ((θ + 2 * Real.pi * l) / q)) =
      q * ∑ k ∈ range m, b (q * (k + 1)) * Real.cos (((k + 1 : ℕ) : ℝ) * θ) := by
    have h2 : ∀ i ∈ range (q * m), ∑ l ∈ range q, b (i + 1) *
        Real.cos (((i + 1 : ℕ) : ℝ) * ((θ + 2 * Real.pi * l) / q)) =
        if q ∣ i + 1 then b (i + 1) * ((q : ℝ) * Real.cos (((i + 1 : ℕ) : ℝ) * (θ / q))) else 0 := by
      intro i _
      rw [← Finset.mul_sum, posdef_sum_cos hq (i + 1) θ, mul_ite, mul_zero]
    rw [Finset.sum_comm, Finset.sum_congr rfl h2,
      posdef_sum_multiples hq (fun i => b i * ((q : ℝ) * Real.cos ((i : ℝ) * (θ / q)))) m, Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    have e : ((q * (k + 1) : ℕ) : ℝ) * (θ / q) = ((k + 1 : ℕ) : ℝ) * θ := by
      push_cast
      field_simp
    rw [e]
    ring
  unfold cosPoly
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, h1, Finset.sum_const, card_range, nsmul_eq_mul]
  simp only [mul_zero]
  ring

/-! ### Part B. The strict case, on a fine lattice

Here `b' = ψ - 2μ x b` with `ψ' ≥ ε > 0`. -/

/-- The second difference inequality.  By the mean value theorem the expression is `h² (ψ'(ξ) + 2μ (w(ζ) - w(ξ)))` with
`w = (x b)'` and `ξ, ζ` in `(x, x + 2h)`. -/
theorem posdef_second_diff {R μ ε h x : ℝ} {b ψ ψ' : ℝ → ℝ} (hμ : 0 ≤ μ)
    (hb : ∀ y ∈ Set.Icc 0 R, HasDerivAt b (ψ y - 2 * μ * y * b y) y)
    (hψ : ∀ y ∈ Set.Icc 0 R, HasDerivAt ψ (ψ' y) y)
    (hε : ∀ y ∈ Set.Ioo 0 R, ε ≤ ψ' y)
    (hw : ∀ y ∈ Set.Icc 0 R, ∀ z ∈ Set.Icc 0 R, |y - z| ≤ 2 * h →
      2 * μ * |(b y + y * (ψ y - 2 * μ * y * b y)) - (b z + z * (ψ z - 2 * μ * z * b z))| ≤ ε)
    (hh : 0 < h) (hx : 0 ≤ x) (hxR : x + 2 * h ≤ R) :
    0 ≤ b x - 2 * b (x + h) + b (x + 2 * h) + μ * h * ((x + 2 * h) * b (x + 2 * h) - x * b x) := by
  -- the derivative of `x b`
  have hxb : ∀ y ∈ Set.Icc 0 R, HasDerivAt (fun y => y * b y) (b y + y * (ψ y - 2 * μ * y * b y)) y := by
    intro y hy
    refine ((hasDerivAt_id y).mul (hb y hy)).congr_deriv ?_
    simp only [id_eq]
    ring
  -- the derivative of `b'`
  have hB : ∀ y ∈ Set.Icc 0 R, HasDerivAt (fun y => ψ y - 2 * μ * y * b y)
      (ψ' y - 2 * μ * (b y + y * (ψ y - 2 * μ * y * b y))) y := by
    intro y hy
    have h1 := (hψ y hy).sub ((hxb y hy).const_mul (2 * μ))
    refine h1.congr_of_eventuallyEq (Filter.Eventually.of_forall fun z => ?_)
    simp only [Pi.sub_apply]
    ring
  -- the mean value theorem for `b (t + h) - b t`
  obtain ⟨t, ht, ht1⟩ := exists_hasDerivAt_eq_slope (fun t => b (t + h) - b t)
    (fun t => (ψ (t + h) - 2 * μ * (t + h) * b (t + h)) - (ψ t - 2 * μ * t * b t)) (show x < x + h by linarith)
    (fun y hy => by
      have h1 : y ∈ Set.Icc 0 R := ⟨by linarith [hy.1], by linarith [hy.2]⟩
      have h2 : y + h ∈ Set.Icc 0 R := ⟨by linarith [hy.1], by linarith [hy.2]⟩
      exact (((hb _ h2).comp_add_const y h).sub (hb _ h1)).continuousAt.continuousWithinAt)
    (fun y hy => by
      have h1 : y ∈ Set.Icc 0 R := ⟨by linarith [hy.1], by linarith [hy.2]⟩
      have h2 : y + h ∈ Set.Icc 0 R := ⟨by linarith [hy.1], by linarith [hy.2]⟩
      exact ((hb _ h2).comp_add_const y h).sub (hb _ h1))
  -- the mean value theorem for `b'`
  obtain ⟨ξ, hξ, hξ1⟩ := exists_hasDerivAt_eq_slope (fun y => ψ y - 2 * μ * y * b y)
    (fun y => ψ' y - 2 * μ * (b y + y * (ψ y - 2 * μ * y * b y))) (show t < t + h by linarith)
    (fun y hy => (hB y ⟨by linarith [hy.1, ht.1], by linarith [hy.2, ht.2]⟩).continuousAt.continuousWithinAt)
    (fun y hy => hB y ⟨by linarith [hy.1, ht.1], by linarith [hy.2, ht.2]⟩)
  -- the mean value theorem for `x b`
  obtain ⟨ζ, hζ, hζ1⟩ := exists_hasDerivAt_eq_slope (fun y => y * b y)
    (fun y => b y + y * (ψ y - 2 * μ * y * b y)) (show x < x + 2 * h by linarith)
    (fun y hy => (hxb y ⟨by linarith [hy.1], by linarith [hy.2]⟩).continuousAt.continuousWithinAt)
    (fun y hy => hxb y ⟨by linarith [hy.1], by linarith [hy.2]⟩)
  have h1 := hε ξ ⟨by linarith [hξ.1, ht.1], by linarith [hξ.2, ht.2]⟩
  have h2 := hw ζ ⟨by linarith [hζ.1], by linarith [hζ.2]⟩ ξ
    ⟨by linarith [hξ.1, ht.1], by linarith [hξ.2, ht.2]⟩
    (abs_le.2 ⟨by linarith [hζ.1, hξ.2, ht.2], by linarith [hζ.2, hξ.1, ht.1]⟩)
  rw [add_sub_cancel_left, eq_div_iff hh.ne'] at ht1 hξ1
  rw [add_sub_cancel_left, eq_div_iff (by linarith)] at hζ1
  set u := b ξ + ξ * (ψ ξ - 2 * μ * ξ * b ξ) with hu
  set v := b ζ + ζ * (ψ ζ - 2 * μ * ζ * b ζ) with hv
  have h3 : 0 ≤ ψ' ξ + 2 * μ * (v - u) := by
    have h4 : -|v - u| ≤ v - u := neg_abs_le _
    have h5 : 2 * μ * (-|v - u|) ≤ 2 * μ * (v - u) := mul_le_mul_of_nonneg_left h4 (by linarith)
    linarith
  have h6 : x + h + h = x + 2 * h := by ring
  rw [h6] at ht1
  have h7 : b x - 2 * b (x + h) + b (x + 2 * h) + μ * h * ((x + 2 * h) * b (x + 2 * h) - x * b x) =
      h ^ 2 * (ψ' ξ + 2 * μ * (v - u)) := by
    linear_combination (-1 : ℝ) * ht1 - h * hξ1 - μ * h * hζ1
  rw [h7]
  exact mul_nonneg (sq_nonneg h) h3

/-- The oscillation of `w = (x b)'` on short intervals is small (uniform continuity). -/
theorem posdef_exists_step {R μ ε : ℝ} {b ψ ψ' : ℝ → ℝ} (hμ : 0 ≤ μ) (hε : 0 < ε)
    (hb : ∀ y ∈ Set.Icc 0 R, HasDerivAt b (ψ y - 2 * μ * y * b y) y)
    (hψ : ∀ y ∈ Set.Icc 0 R, HasDerivAt ψ (ψ' y) y) :
    ∃ δ > 0, ∀ y ∈ Set.Icc 0 R, ∀ z ∈ Set.Icc 0 R, |y - z| ≤ δ →
      2 * μ * |(b y + y * (ψ y - 2 * μ * y * b y)) - (b z + z * (ψ z - 2 * μ * z * b z))| ≤ ε := by
  have hbc : ContinuousOn b (Set.Icc 0 R) := fun y hy => (hb y hy).continuousAt.continuousWithinAt
  have hψc : ContinuousOn ψ (Set.Icc 0 R) := fun y hy => (hψ y hy).continuousAt.continuousWithinAt
  have hw : ContinuousOn (fun y => b y + y * (ψ y - 2 * μ * y * b y)) (Set.Icc 0 R) :=
    hbc.add (continuousOn_id.mul (hψc.sub ((continuousOn_const.mul continuousOn_id).mul hbc)))
  have hμ1 : 0 < 2 * μ + 1 := by linarith
  obtain ⟨δ, hδ, h⟩ := Metric.uniformContinuousOn_iff_le.1 (isCompact_Icc.uniformContinuousOn_of_continuous hw)
    (ε / (2 * μ + 1)) (div_pos hε hμ1)
  refine ⟨δ, hδ, fun y hy z hz hyz => ?_⟩
  have h1 := h y hy z hz (by rwa [Real.dist_eq])
  rw [Real.dist_eq, le_div_iff₀ hμ1] at h1
  refine le_trans ?_ h1
  have h2 := abs_nonneg ((b y + y * (ψ y - 2 * μ * y * b y)) - (b z + z * (ψ z - 2 * μ * z * b z)))
  linarith

/-- The theorem for `ψ' ≥ ε > 0`: the criterion `cosPoly_nonneg` with `D = 1`, `J = μ/q²` for the coefficients `b(i/q)`. -/
theorem posdef_strict {m : ℕ} (hm : 1 ≤ m) {b ψ ψ' : ℝ → ℝ} {μ ε : ℝ} (hμ : 0 ≤ μ) (hε : 0 < ε)
    (hb : ∀ x ∈ Set.Icc (0 : ℝ) m, HasDerivAt b (ψ x - 2 * μ * x * b x) x)
    (hψ : ∀ x ∈ Set.Icc (0 : ℝ) m, HasDerivAt ψ (ψ' x) x)
    (hψε : ∀ x ∈ Set.Ioo (0 : ℝ) m, ε ≤ ψ' x)
    (hb0 : ∀ x ∈ Set.Icc (0 : ℝ) m, 0 ≤ b x) (hbm : b m = 0) (θ : ℝ) :
    0 ≤ cosPoly (fun k => b k) m θ := by
  obtain ⟨δ, hδ, hw⟩ := posdef_exists_step hμ hε hb hψ
  have hm0 : (0 : ℝ) < m := Nat.cast_pos.2 hm
  obtain ⟨q, hq⟩ := exists_nat_gt (max (2 / δ) (μ * m))
  have hq1 : 2 / δ < q := (le_max_left _ _).trans_lt hq
  have hq2 : μ * m < q := (le_max_right _ _).trans_lt hq
  have hq0 : (0 : ℝ) < q := (mul_nonneg hμ hm0.le).trans_lt hq2
  have hqn : 0 < q := Nat.cast_pos.1 hq0
  have hne := hq0.ne'
  obtain ⟨M, hM⟩ : ∃ M, q * m = M + 1 := ⟨q * m - 1, (Nat.succ_pred_eq_of_pos (Nat.mul_pos hqn hm)).symm⟩
  have hM' : (q : ℝ) * m = M + 1 := by exact_mod_cast hM
  -- the points of the lattice
  have hmem : ∀ i : ℕ, i ≤ M + 1 → (i : ℝ) / q ∈ Set.Icc (0 : ℝ) m := by
    intro i hi
    refine ⟨by positivity, ?_⟩
    rw [div_le_iff₀ hq0, mul_comm, hM']
    exact_mod_cast hi
  have hend : b (((M + 1 : ℕ) : ℝ) / q) = 0 := by
    have e : ((M + 1 : ℕ) : ℝ) / q = m := by
      rw [div_eq_iff hne]
      push_cast
      linarith
    rw [e, hbm]
  have hstep : 2 * (1 / (q : ℝ)) ≤ δ := by
    rw [div_lt_iff₀ hδ] at hq1
    rw [mul_one_div, div_le_iff₀ hq0]
    linarith
  -- the criterion on the fine lattice
  have key : ∀ t : ℝ, 0 ≤ cosPoly (fun i => b ((i : ℝ) / q)) (q * m) t := by
    intro t
    rw [hM, cosPoly_succ, hend, mul_zero, zero_mul, add_zero]
    refine cosPoly_nonneg (fun i => b ((i : ℝ) / q)) M 1 (μ * (1 / q) ^ 2) one_pos
      (fun k hk => hb0 _ (hmem k (by omega))) hend (fun k hk => ?_) ?_ t
    · have h1 := hmem (k + 1 + 1) (by omega)
      have h2 : ((k + 1 + 1 : ℕ) : ℝ) / q = (k : ℝ) / q + 2 * (1 / q) := by
        push_cast
        ring
      have h3 : ((k + 1 : ℕ) : ℝ) / q = (k : ℝ) / q + 1 / q := by
        push_cast
        ring
      have h4 := posdef_second_diff hμ hb hψ hψε (fun y hy z hz hyz => hw y hy z hz (hyz.trans hstep))
        (one_div_pos.2 hq0) (hmem k (by omega)).1 (h2 ▸ h1.2)
      rw [h2, h3]
      refine h4.trans_eq ?_
      field_simp
      ring
    · refine mul_nonneg ?_ (hb0 _ (hmem M (by omega)))
      have h1 : μ * (1 / (q : ℝ)) ^ 2 * M ≤ 1 := by
        have h2 : μ * (1 / (q : ℝ)) ^ 2 * M = μ * M / (q : ℝ) ^ 2 := by
          field_simp
        rw [h2, div_le_one (by positivity)]
        nlinarith
      linarith
  have h1 := posdef_average hqn (fun i => b ((i : ℝ) / q)) m θ
  have h2 : (fun k : ℕ => b (((q * k : ℕ) : ℝ) / q)) = fun k : ℕ => b k := by
    funext k
    congr 1
    push_cast
    field_simp
  rw [h2] at h1
  have h3 := Finset.sum_nonneg fun l (_ : l ∈ range q) => key ((θ + 2 * Real.pi * l) / q)
  rw [h1] at h3
  exact (mul_nonneg_iff_of_pos_left hq0).1 h3

/-! ### Part C. The theorem -/

/-- `φ` decreases to `φ(R) ≥ 0`, so `(a e^{μx²})' = -φ e^{μx²} ≤ 0`, and `a ≥ 0` because `a(R) = 0`. -/
theorem posdef_nonneg {R μ : ℝ} {a φ φ' : ℝ → ℝ}
    (ha : ∀ x ∈ Set.Icc 0 R, HasDerivAt a (-(φ x) - 2 * μ * x * a x) x)
    (hφ : ∀ x ∈ Set.Icc 0 R, HasDerivAt φ (φ' x) x)
    (hneg : ∀ x ∈ Set.Ioo 0 R, φ' x ≤ 0) (haR : a R = 0) (hφR : 0 ≤ φ R) :
    ∀ x ∈ Set.Icc 0 R, 0 ≤ a x := by
  intro x hx
  have hR : R ∈ Set.Icc 0 R := ⟨hx.1.trans hx.2, le_rfl⟩
  have h1 : AntitoneOn φ (Set.Icc 0 R) := by
    refine antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc 0 R) (f' := φ')
      (fun y hy => (hφ y hy).continuousAt.continuousWithinAt) ?_ ?_
    · intro y hy
      exact (hφ y (interior_subset hy)).hasDerivWithinAt
    · intro y hy
      rw [interior_Icc] at hy
      exact hneg y hy
  have hφ0 : ∀ y ∈ Set.Icc 0 R, 0 ≤ φ y := fun y hy => hφR.trans (h1 hy hR hy.2)
  have h2 : ∀ y ∈ Set.Icc 0 R,
      HasDerivAt (fun y => a y * Real.exp (μ * y ^ 2)) (-(φ y) * Real.exp (μ * y ^ 2)) y := by
    intro y hy
    have h3 : HasDerivAt (fun y : ℝ => Real.exp (μ * y ^ 2)) (Real.exp (μ * y ^ 2) * (μ * (2 * y))) y := by
      refine (((hasDerivAt_pow 2 y).const_mul μ).exp).congr_deriv ?_
      push_cast
      ring
    refine ((ha y hy).mul h3).congr_deriv ?_
    ring
  have h4 : AntitoneOn (fun y => a y * Real.exp (μ * y ^ 2)) (Set.Icc 0 R) := by
    refine antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc 0 R) (f' := fun y => -(φ y) * Real.exp (μ * y ^ 2))
      (fun y hy => (h2 y hy).continuousAt.continuousWithinAt) ?_ ?_
    · intro y hy
      exact (h2 y (interior_subset hy)).hasDerivWithinAt
    · intro y hy
      exact mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.2 (hφ0 y (interior_subset hy))) (Real.exp_pos _).le
  have h5 := h4 hx hR hx.2
  dsimp only at h5
  rw [haR, zero_mul] at h5
  exact (mul_nonneg_iff_of_pos_right (Real.exp_pos _)).1 h5

/-- The limit `η → 0`. -/
theorem posdef_nonneg_of_forall {A B : ℝ} (h : ∀ η : ℝ, 0 < η → 0 ≤ A + η * B) : 0 ≤ A := by
  by_contra hA
  have hA' : A < 0 := not_le.1 hA
  rcases le_or_gt B 0 with hB | hB
  · linarith [h 1 one_pos]
  · have h1 := h (-A / (2 * B)) (div_pos (by linarith) (by linarith))
    have h2 : -A / (2 * B) * B = -A / 2 := by
      field_simp
    linarith

/-- The sum over `1 ≤ k ≤ m` written with `cosPoly`. -/
theorem posdef_eq_cosPoly (a : ℝ → ℝ) (m : ℕ) (θ : ℝ) :
    a 0 + 2 * ∑ k ∈ Icc 1 m, a k * Real.cos (k * θ) = cosPoly (fun k => a k) m θ := by
  unfold cosPoly
  simp only [Nat.cast_zero]
  congr 2
  refine Finset.sum_nbij' (fun k => k - 1) (fun k => k + 1) ?_ ?_ ?_ ?_ ?_
  · intro k hk; simp only [mem_Icc, mem_range] at *; omega
  · intro k hk; simp only [mem_Icc, mem_range] at *; omega
  · intro k hk; simp only [mem_Icc] at *; omega
  · intro k hk; simp only [mem_range] at *; omega
  · intro k hk; simp only [mem_Icc] at hk; rw [Nat.sub_add_cancel hk.1]

/-- The theorem for the perturbed function `a + η (e^{-λx} - e^{-λm})`, `λ = 2μm + 1`, `η > 0`; here `ψ' ≥ η λ e^{-λm}`. -/
theorem posdef_perturbed {m : ℕ} (hm : 1 ≤ m) {a φ φ' : ℝ → ℝ} {μ η : ℝ} (hμ : 0 ≤ μ) (hη : 0 < η)
    (ha : ∀ x ∈ Set.Icc (0 : ℝ) m, HasDerivAt a (-(φ x) - 2 * μ * x * a x) x)
    (hφ : ∀ x ∈ Set.Icc (0 : ℝ) m, HasDerivAt φ (φ' x) x)
    (hneg : ∀ x ∈ Set.Ioo (0 : ℝ) m, φ' x ≤ 0) (ham : a m = 0) (hφm : 0 ≤ φ m) (θ : ℝ) :
    0 ≤ cosPoly (fun k => a k + η * (Real.exp (-(2 * μ * m + 1) * k) - Real.exp (-(2 * μ * m + 1) * m))) m θ := by
  have hm0 : (0 : ℝ) < m := Nat.cast_pos.2 hm
  have hl : 0 < 2 * μ * m + 1 := by positivity
  set c := 2 * μ * m + 1 with hc
  have ha0 := posdef_nonneg ha hφ hneg ham hφm
  have hexp : ∀ x : ℝ, HasDerivAt (fun x => Real.exp (-c * x)) (-c * Real.exp (-c * x)) x := by
    intro x
    refine (((hasDerivAt_id x).const_mul (-c)).exp).congr_deriv ?_
    simp only [id_eq, mul_one]
    ring
  have hmono : ∀ x : ℝ, x ≤ m → Real.exp (-c * m) ≤ Real.exp (-c * x) := fun x hx =>
    Real.exp_le_exp.2 (by nlinarith)
  refine posdef_strict hm (b := fun x => a x + η * (Real.exp (-c * x) - Real.exp (-c * m)))
    (ψ := fun x => -(φ x) - η * (c * Real.exp (-c * x)) + 2 * μ * η * (x * (Real.exp (-c * x) - Real.exp (-c * m))))
    (ψ' := fun x => -(φ' x) - η * (c * (-c * Real.exp (-c * x))) +
      2 * μ * η * (1 * (Real.exp (-c * x) - Real.exp (-c * m)) + x * (-c * Real.exp (-c * x))))
    (ε := η * (c * Real.exp (-c * m))) hμ (mul_pos hη (mul_pos hl (Real.exp_pos _))) ?_ ?_ ?_ ?_ ?_ θ
  · intro x hx
    refine ((ha x hx).add (((hexp x).sub_const _).const_mul η)).congr_deriv ?_
    ring
  · intro x hx
    exact ((hφ x hx).neg.sub (((hexp x).const_mul c).const_mul η)).add
      (((hasDerivAt_id x).mul ((hexp x).sub_const _)).const_mul (2 * μ * η))
  · intro x hx
    have h1 := hneg x hx
    have h2 := hmono x hx.2.le
    have h3 := Real.exp_pos (-c * x)
    have h4 : 1 ≤ c - 2 * μ * x := by
      have h5 : 2 * μ * x ≤ 2 * μ * m := mul_le_mul_of_nonneg_left hx.2.le (by linarith)
      linarith
    have h6 : c * Real.exp (-c * m) ≤ c * ((c - 2 * μ * x) * Real.exp (-c * x)) :=
      mul_le_mul_of_nonneg_left (h2.trans (le_mul_of_one_le_left h3.le h4)) hl.le
    have h7 : 0 ≤ 2 * μ * (Real.exp (-c * x) - Real.exp (-c * m)) :=
      mul_nonneg (by linarith) (sub_nonneg.2 h2)
    have h8 : η * (c * Real.exp (-c * m)) ≤ η * (c * ((c - 2 * μ * x) * Real.exp (-c * x)) +
        2 * μ * (Real.exp (-c * x) - Real.exp (-c * m))) := mul_le_mul_of_nonneg_left (by linarith) hη.le
    have h9 : -(φ' x) - η * (c * (-c * Real.exp (-c * x))) +
        2 * μ * η * (1 * (Real.exp (-c * x) - Real.exp (-c * m)) + x * (-c * Real.exp (-c * x))) =
        -(φ' x) + η * (c * ((c - 2 * μ * x) * Real.exp (-c * x)) +
        2 * μ * (Real.exp (-c * x) - Real.exp (-c * m))) := by ring
    rw [h9]
    linarith
  · intro x hx
    exact add_nonneg (ha0 x hx) (mul_nonneg hη.le (sub_nonneg.2 (hmono x hx.2)))
  · simp only [ham, sub_self, mul_zero, add_zero]

/-- Let `a' = -φ - 2μ x a` on `[0, m]` with `μ ≥ 0`, `φ' ≤ 0` on `(0, m)`, `φ(m) ≥ 0` and `a(m) = 0`.  Then the cosine sum with the
coefficients `a(k)` is nonnegative. -/
theorem posdef_of_deriv {m : ℕ} (hm : 1 ≤ m) {a φ φ' : ℝ → ℝ} {μ : ℝ} (hμ : 0 ≤ μ)
    (ha : ∀ x ∈ Set.Icc (0 : ℝ) m, HasDerivAt a (-(φ x) - 2 * μ * x * a x) x)
    (hφ : ∀ x ∈ Set.Icc (0 : ℝ) m, HasDerivAt φ (φ' x) x)
    (hneg : ∀ x ∈ Set.Ioo (0 : ℝ) m, φ' x ≤ 0) (ham : a m = 0) (hφm : 0 ≤ φ m) (θ : ℝ) :
    0 ≤ a 0 + 2 * ∑ k ∈ Icc 1 m, a k * Real.cos (k * θ) := by
  rw [posdef_eq_cosPoly]
  refine posdef_nonneg_of_forall (B := cosPoly
    (fun k => Real.exp (-(2 * μ * m + 1) * k) - Real.exp (-(2 * μ * m + 1) * m)) m θ) fun η hη => ?_
  rw [← cosPoly_add_smul]
  exact posdef_perturbed hm hμ hη ha hφ hneg ham hφm θ

end NR
