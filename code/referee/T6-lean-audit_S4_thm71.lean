import NRConjecture.RealExponent
import NRConjecture.Stability
open Finset Filter Topology

namespace Audit

/-- the functions h_k of the paper, formula (hk) -/
noncomputable def h (p : ℝ) (k : ℕ) (y : ℝ) : ℝ :=
  (-1) ^ k / (2 * Real.pi) * ∫ ψ in (0 : ℝ)..(2 * Real.pi), (2 * Real.cosh y - 2 * Real.cos ψ) ^ p * Real.cos (k * ψ)

/-- the Fejér kernel -/
noncomputable def fejer (n : ℕ) (θ : ℝ) : ℝ := 1 + 2 * ∑ k ∈ Icc 1 (n - 1), (1 - (k : ℝ) / n) * Real.cos (k * θ)

theorem cone_cosh_sub_one {m : ℕ} {L : ℕ → ℝ} (h : NR.Cone m L) : NR.Cone m (fun k => Real.cosh (L k) - 1) := by
  refine NR.rexp_cone_of_tendsto (l := atTop)
    (Φ := fun N k => ∑ i ∈ range N, L k ^ (2 * (i + 1)) / ((2 * (i + 1)).factorial : ℝ))
    (Eventually.of_forall fun N => ?_) fun k _ => ?_
  · induction N with
    | zero => exact (NR.Cone.const m le_rfl).congr fun k _ => by simp
    | succ N ih =>
      refine (ih.add ((h.pow (2 * (N + 1))).smul (a := ((2 * (N + 1)).factorial : ℝ)⁻¹) (by positivity))).congr fun k _ => ?_
      rw [Finset.sum_range_succ, div_eq_inv_mul]
  · have h1 := (hasSum_nat_add_iff' 1).2 (Real.hasSum_cosh (L k))
    simpa using h1.tendsto_sum_nat

theorem main_C {p : ℝ} (hp : 1 ≤ p) {m : ℕ} (hm : (m : ℝ) ≤ p) {C D : ℝ} (hC : 2 ≤ C) (hD : 2 ≤ D) {w : ℂ}
    (hw : Complex.normSq w = 1) :
    0 ≤ ∑ k ∈ range (m + 1), NR.wt m w k * (Real.cosh (Real.log (NR.rexpG p k C) - Real.log (NR.rexpG p k D)) - 1) := by
  have h1 : ∀ C D : ℝ, 2 < D → D ≤ C →
      0 ≤ ∑ k ∈ range (m + 1), NR.wt m w k * (Real.cosh (Real.log (NR.rexpG p k C) - Real.log (NR.rexpG p k D)) - 1) :=
    fun C D hD hDC => (cone_cosh_sub_one (NR.rexp_cone_log_of_cone hm (NR.rexp_cone hp m hm) hD hDC)).sum_nonneg (NR.wt m w)
      fun j hj => NR.kernel_sum_nonneg m j hj hw
  have h2 : ∀ C D : ℝ, 2 < C → 2 < D →
      0 ≤ ∑ k ∈ range (m + 1), NR.wt m w k * (Real.cosh (Real.log (NR.rexpG p k C) - Real.log (NR.rexpG p k D)) - 1) := by
    intro C D hC hD
    rcases le_total D C with h | h
    · exact h1 C D hD h
    · refine (h1 D C hC h).trans_eq (Finset.sum_congr rfl fun k _ => ?_)
      rw [← Real.cosh_neg, neg_sub]
  have h3 : ∀ k ∈ range (m + 1), ∀ C : ℝ, 2 ≤ C →
      Tendsto (fun ε : ℝ => Real.log (NR.rexpG p k (C + ε))) (𝓝[>] 0) (𝓝 (Real.log (NR.rexpG p k C))) := by
    intro k hk C hC
    have hk' : (k : ℝ) ≤ m := Nat.cast_le.2 (by have := Finset.mem_range.1 hk; omega)
    have h4 : ContinuousAt (fun ε : ℝ => Real.log (NR.rexpG p k (C + ε))) 0 := by
      refine ContinuousAt.log ((NR.rexp_continuous_C (by linarith) k).comp (continuous_const.add continuous_id)).continuousAt ?_
      show NR.rexpG p k (C + 0) ≠ 0
      rw [add_zero]
      exact (NR.rexp_pos hp (by linarith) hC).ne'
    have h5 := h4.tendsto
    rw [add_zero] at h5
    exact h5.mono_left nhdsWithin_le_nhds
  refine ge_of_tendsto (tendsto_finsetSum (range (m + 1)) fun k hk =>
    (((Real.continuous_cosh.tendsto _).comp ((h3 k hk C hC).sub (h3 k hk D hD))).sub_const 1).const_mul (NR.wt m w k)) ?_
  filter_upwards [self_mem_nhdsWithin] with ε hε
  have hε' : 0 < ε := hε
  exact h2 (C + ε) (D + ε) (by linarith) (by linarith)

/-- h_k(y) = g_{p,k}(2 cosh y) / (2π) -/
theorem h_eq {p : ℝ} (hp : 0 ≤ p) (k : ℕ) (y : ℝ) : h p k y = NR.rexpG p k (2 * Real.cosh y) / (2 * Real.pi) := by
  have hc : Continuous fun ψ : ℝ => (((2 * Real.cosh y - 2 * Real.cos ψ) ^ p * Real.cos (k * ψ) : ℝ) : ℂ) := by
    refine Complex.continuous_ofReal.comp (((continuous_const.sub (continuous_const.mul Real.continuous_cos)).rpow_const
      fun _ => Or.inr hp).mul (Real.continuous_cos.comp (continuous_const.mul continuous_id)))
  have hper : ∀ t : ℝ, (((2 * Real.cosh y - 2 * Real.cos (t + 2 * Real.pi)) ^ p * Real.cos (k * (t + 2 * Real.pi)) : ℝ) : ℂ) =
      (((2 * Real.cosh y - 2 * Real.cos t) ^ p * Real.cos (k * t) : ℝ) : ℂ) := by
    intro t
    rw [Real.cos_add_two_pi, mul_add, Real.cos_add_nat_mul_two_pi]
  have h1 := NR.rexp_shift hc hper Real.pi
  rw [intervalIntegral.integral_ofReal, intervalIntegral.integral_ofReal, Complex.ofReal_inj] at h1
  have h2 : ∀ t : ℝ, (2 * Real.cosh y - 2 * Real.cos (t - Real.pi)) ^ p * Real.cos (k * (t - Real.pi)) =
      (-1) ^ k * ((2 * Real.cosh y + 2 * Real.cos t) ^ p * Real.cos (k * t)) := by
    intro t
    rw [Real.cos_sub_pi, mul_sub, Real.cos_sub_nat_mul_pi]
    rw [mul_neg, sub_neg_eq_add]; ring
  simp only [h2] at h1
  rw [intervalIntegral.integral_const_mul] at h1
  have h3 : ((-1 : ℝ) ^ k) * (-1) ^ k = 1 := by rw [← mul_pow]; norm_num
  rw [h, ← h1, NR.rexpG, div_mul_eq_mul_div, ← mul_assoc, h3, one_mul]

/-- **Theorem 7.1 of the paper**, in the stated form. -/
theorem thm_kernel {n : ℕ} (hn : 2 ≤ n) {p : ℝ} (hp : (n : ℝ) - 1 ≤ p) (y₁ y₂ : ℝ) (θ : ℝ) :
    fejer n θ ≤ Real.cosh (Real.log (h p 0 y₁ / h p 0 y₂)) +
      2 * ∑ k ∈ Icc 1 (n - 1), (1 - (k : ℝ) / n) * Real.cosh (Real.log (h p k y₁ / h p k y₂)) * Real.cos (k * θ) := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have hm1 : (1 : ℝ) ≤ m := by exact_mod_cast (by omega : 1 ≤ m)
  have hm : (m : ℝ) ≤ p := by push_cast at hp; linarith
  have hp1 : 1 ≤ p := hm1.trans hm
  have hC : ∀ y : ℝ, 2 ≤ 2 * Real.cosh y := fun y => by
    rw [Real.cosh_eq]; linarith [Real.add_one_le_exp y, Real.add_one_le_exp (-y)]
  have hw : Complex.normSq (Complex.exp (θ * Complex.I)) = 1 := by
    rw [Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow]
  have h1 := main_C hp1 hm (hC y₁) (hC y₂) hw
  have hL : ∀ k ≤ m, Real.log (h p k y₁ / h p k y₂) =
      Real.log (NR.rexpG p k (2 * Real.cosh y₁)) - Real.log (NR.rexpG p k (2 * Real.cosh y₂)) := by
    intro k hk
    have hk' : (k : ℝ) - 1 < p := by have : (k : ℝ) ≤ m := Nat.cast_le.2 hk
                                     linarith
    have a1 := NR.rexp_pos hp1 hk' (hC y₁)
    have a2 := NR.rexp_pos hp1 hk' (hC y₂)
    rw [h_eq (by linarith), h_eq (by linarith), div_div_div_cancel_right₀ (by positivity), Real.log_div a1.ne' a2.ne']
  rw [NR.stab_sum_wt m θ (fun k => Real.cosh (Real.log (NR.rexpG p k (2 * Real.cosh y₁)) -
    Real.log (NR.rexpG p k (2 * Real.cosh y₂))) - 1)] at h1
  have h2 : ∀ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * (Real.cosh (Real.log (NR.rexpG p k (2 * Real.cosh y₁)) -
      Real.log (NR.rexpG p k (2 * Real.cosh y₂))) - 1) * Real.cos (k * θ) =
      (1 - (k : ℝ) / ((m + 1 : ℕ) : ℝ)) * Real.cosh (Real.log (h p k y₁ / h p k y₂)) * Real.cos (k * θ) -
        (1 - (k : ℝ) / ((m + 1 : ℕ) : ℝ)) * Real.cos (k * θ) := by
    intro k hk
    rw [hL k (Finset.mem_Icc.1 hk).2]; push_cast; ring
  rw [Finset.sum_congr rfl h2, Finset.sum_sub_distrib, ← hL 0 (Nat.zero_le _)] at h1
  rw [fejer, Nat.add_sub_cancel]
  linarith

end Audit
#print axioms Audit.thm_kernel
