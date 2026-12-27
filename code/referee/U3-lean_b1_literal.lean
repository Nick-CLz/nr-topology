import NRConjecture
open NR Finset Filter Topology

namespace U3

/-- Theorem 1.2, literal form: `n ≥ 2`, `m = n - 1`, iterated derivatives, the exponential sum over `|k| < n`. -/
theorem thm12 {n : ℕ} (hn : 2 ≤ n) {φ : ℝ → ℝ} (hc : ContinuousOn φ (Set.Icc 0 (((n - 1 : ℕ) : ℝ) ^ 2)))
    (hd : ∀ j < n - 1, ∀ y ∈ Set.Ioo (0:ℝ) (((n - 1 : ℕ) : ℝ) ^ 2), DifferentiableAt ℝ (iteratedDeriv j φ) y)
    (hs : ∀ j ≤ n - 1, ∀ y ∈ Set.Ioo (0:ℝ) (((n - 1 : ℕ) : ℝ) ^ 2), 0 ≤ (-1) ^ j * iteratedDeriv j φ y) (θ : ℝ) :
    ∃ s : ℝ, 0 ≤ s ∧ ∑ k ∈ Finset.Ioo (-(n : ℤ)) (n : ℤ),
      (((1 - |(k : ℝ)| / n) * φ ((k : ℝ) ^ 2) : ℝ) : ℂ) * Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I) = (s : ℂ) := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  simp only [Nat.add_sub_cancel] at hc hd hs
  refine ⟨_, AsStated.theorem_1_2 (m := m) (by omega) φ (fun j => iteratedDeriv j φ) hc (fun y _ => by simp)
    (fun j hj y hy => ?_) hs θ, ?_⟩
  · have h := (hd j hj y hy).hasDerivAt
    rw [iteratedDeriv_succ]
    exact h
  · rw [← cosine_sum_eq_exp m φ θ]
    refine Finset.sum_congr rfl fun k _ => ?_
    push_cast
    rfl

/-- `g_{m,k}` is positive for `C > 0`, so the quotient `beta` is not a division by `0`. -/
theorem g_pos {m k : ℕ} (hk : k ≤ m) {C : ℝ} (hC : 0 < C) : 0 < AsStated.g m k C := by
  rw [AsStated.g_eq hk]; exact G_pos hC m k hk

theorem g_diff {m k : ℕ} (hk : k ≤ m) : Differentiable ℝ (AsStated.g m k) := by
  rw [AsStated.g_fun_eq hk]; exact fun C => (hasDerivAt_G m k C).differentiableAt

theorem g_diff2 {m k : ℕ} (hk : k ≤ m) : Differentiable ℝ (deriv (AsStated.g m k)) := by
  rw [AsStated.g_fun_eq hk, AsStated.deriv_G]
  exact fun C => ((hasDerivAt_G (m - 1) k C).const_mul (m : ℝ)).differentiableAt

/-- The functions `h_k`, `0 ≤ k ≤ p`, are positive, so the logarithms in Theorem 7.1 are genuine. -/
theorem h_pos {p : ℝ} (hp : 1 ≤ p) {k : ℕ} (hk : (k : ℝ) ≤ p) (y : ℝ) : 0 < AsStated.h p k y := by
  rw [AsStated.h_eq (by linarith)]
  exact div_pos (rexp_pos hp (by linarith) (AsStated.two_le_two_cosh y)) (by positivity)

/-- The function in Remark 7.7 is differentiable, so `deriv` is the derivative. -/
theorem h_diff {p : ℝ} (hp : 1 ≤ p) {k : ℕ} (hk : (k : ℝ) ≤ p) {y : ℝ} (hy : 0 < y) :
    DifferentiableAt ℝ (fun t => Real.log (AsStated.h p k t)) y := by
  have e : AsStated.h p k = fun t => rexpG p k (2 * Real.cosh t) / (2 * Real.pi) :=
    funext fun t => AsStated.h_eq (by linarith) k t
  have hC : 2 < 2 * Real.cosh y := by
    rw [Real.cosh_eq]; linarith [Real.add_one_lt_exp hy.ne', Real.add_one_lt_exp (neg_ne_zero.2 hy.ne')]
  have h0 : DifferentiableAt ℝ (fun t : ℝ => 2 * Real.cosh t) y := by
    have e1 : (fun t : ℝ => 2 * Real.cosh t) = fun t => Real.exp t + Real.exp (-t) := by
      funext t; rw [Real.cosh_eq]; ring
    rw [e1]
    exact ((Real.hasDerivAt_exp y).add ((hasDerivAt_neg y).exp)).differentiableAt
  have h1 : DifferentiableAt ℝ (fun t => rexpG p k (2 * Real.cosh t)) y :=
    DifferentiableAt.comp (g := fun C => rexpG p k C) (f := fun t : ℝ => 2 * Real.cosh t) y
      (rexp_hasDerivAt p k hC).differentiableAt h0
  have h2 : DifferentiableAt ℝ (AsStated.h p k) y := by rw [e]; exact h1.div_const _
  exact h2.log (h_pos hp hk y).ne'

/-- The integrands of Corollary 9.4 are integrable. -/
theorem kappa_int {m k : ℕ} (hm : 0 < m) {C₁ C₂ : ℝ} (h0 : 0 < C₂) (h1 : C₂ ≤ C₁) :
    IntervalIntegrable (fun C => AsStated.kappa m C k / C) MeasureTheory.volume C₂ C₁ := by
  refine ContinuousOn.intervalIntegrable fun C hC => ?_
  rw [Set.uIcc_of_le h1] at hC
  have hC0 : 0 < C := h0.trans_le hC.1
  have hm0 : (0:ℝ) < m := Nat.cast_pos.2 hm
  refine ContinuousAt.continuousWithinAt (ContinuousAt.div ?_ continuousAt_id hC0.ne')
  show ContinuousAt (fun C : ℝ => ((m : ℝ) ^ 2 - (k : ℝ) ^ 2) / (m + √((k : ℝ) ^ 2 + 4 / C ^ 2 * ((m : ℝ) ^ 2 - (k : ℝ) ^ 2)))) C
  refine ContinuousAt.div continuousAt_const (continuousAt_const.add (ContinuousAt.sqrt ?_))
    (add_pos_of_pos_of_nonneg hm0 (Real.sqrt_nonneg _)).ne'
  exact continuousAt_const.add ((continuousAt_const.div (continuousAt_id.pow 2) (by simpa using hC0.ne')).mul continuousAt_const)

theorem error_int {C₁ C₂ : ℝ} (h0 : 0 < C₂) (h1 : C₂ ≤ C₁) :
    IntervalIntegrable (fun C : ℝ => 2 / (C + 2) / C) MeasureTheory.volume C₂ C₁ := by
  refine ContinuousOn.intervalIntegrable fun C hC => ?_
  rw [Set.uIcc_of_le h1] at hC
  have hC0 : 0 < C := h0.trans_le hC.1
  exact ((continuousAt_const.div (continuousAt_id.add continuousAt_const) (show C + 2 ≠ 0 by linarith)).div continuousAt_id
      hC0.ne').continuousWithinAt

/-- Lemma 7.5(i): the cone is a closed subset of `ℝ^{m+1}`. -/
theorem K_closed (m : ℕ) : IsClosed {v : Fin (m + 1) → ℝ | AsStated.K m fun k => if h : k < m + 1 then v ⟨k, h⟩ else 0} := by
  refine IsSeqClosed.isClosed fun v w hv hw => ?_
  refine AsStated.lemma_7_5_i_closed hv fun k hk => ?_
  have h1 := (tendsto_pi_nhds.1 hw) ⟨k, by omega⟩
  simpa [Nat.lt_succ_of_le hk] using h1

/-- `enorm2` is the Euclidean norm of Mathlib. -/
theorem enorm2_eq {n : ℕ} (x : Fin n → ℂ) : enorm2 x = ‖(WithLp.toLp 2 x : EuclideanSpace ℂ (Fin n))‖ := by
  rw [EuclideanSpace.norm_eq, enorm2]
  simp [Complex.normSq_eq_norm_sq]

/-- The number of classes in Theorem 1.5 is a number of elements of a finite nonempty set, not the junk value `0`. -/
theorem finite_sol {n : ℕ} (hn : 3 ≤ n) {H : ℝ} (hH : -1 ≤ H) {ρ : ℝ} (hρ : 0 < ρ) :
    Finite (Quotient (rotSetoid n H ρ)) ∧ Nonempty (Quotient (rotSetoid n H ρ)) := by
  have h := (shift_card_iff hn H).2 hH ρ hρ
  have h2 : Nat.card (Quotient (rotSetoid n H ρ)) ≠ 0 := by rw [h]; exact Nat.factorial_ne_zero _
  exact ⟨Nat.finite_of_card_ne_zero h2, (Nat.card_ne_zero.1 h2).1⟩

/-- There are regular `n`-gons, so the statements about them are not vacuous. -/
theorem exists_regular {n : ℕ} (hn : 3 ≤ n) : ∃ x : Fin n → ℂ, IsRegularPolygon x := by
  obtain ⟨q⟩ := (finite_sol hn (H := 0) (by norm_num) one_pos).2
  obtain ⟨x, hx, hc⟩ := q.out
  refine ⟨x, (constOnCircle_iff (by omega) le_rfl ?_).1 hc⟩
  rintro rfl
  simp at hx

end U3
#print axioms U3.thm12
#print axioms U3.exists_regular
#print axioms U3.kappa_int
#print axioms U3.h_diff
