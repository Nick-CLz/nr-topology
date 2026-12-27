import NRConjecture
open Finset NR

namespace U3

/-- `f_0` of the paper: formula (8) with `k = 0` -/
noncomputable def f0 (p H r : ℝ) : ℝ :=
  1 / (2 * Real.pi) * ∫ ψ in (0 : ℝ)..(2 * Real.pi), (H + 1 + r ^ 2 - 2 * r * Real.cos ψ) ^ p

theorem shift_pi {p : ℝ} (hp : 0 ≤ p) (C : ℝ) :
    ∫ ψ in (0 : ℝ)..(2 * Real.pi), (C - 2 * Real.cos ψ) ^ p = rexpG p (0 : ℕ) C := by
  have hc : Continuous fun t : ℝ => (((C + 2 * Real.cos t) ^ p : ℝ) : ℂ) :=
    Complex.continuous_ofReal.comp (rexp_continuous_base (Or.inr hp))
  have h := rexp_shift hc (fun t => by simp only [Real.cos_add_two_pi]) Real.pi
  have e : ∀ t : ℝ, (C + 2 * Real.cos (t - Real.pi)) ^ p = (C - 2 * Real.cos t) ^ p := by
    intro t; rw [Real.cos_sub_pi]; ring_nf
  simp only [e] at h
  rw [intervalIntegral.integral_ofReal, intervalIntegral.integral_ofReal] at h
  rw [Complex.ofReal_injective h]
  unfold rexpG
  refine intervalIntegral.integral_congr fun t _ => ?_
  simp

theorem two_le_cc {H r : ℝ} (hr : 0 < r) (hA : 0 ≤ H + (1 - r) ^ 2) : 2 ≤ cc H r := by
  unfold cc; rw [le_div_iff₀ hr]; nlinarith

theorem f0_eq {p H r : ℝ} (hp : 0 ≤ p) (hr : 0 < r) (hA : 0 ≤ H + (1 - r) ^ 2) :
    f0 p H r = r ^ p * rexpG p (0 : ℕ) (cc H r) / (2 * Real.pi) := by
  have hC := two_le_cc hr hA
  have e : ∀ ψ : ℝ, (H + 1 + r ^ 2 - 2 * r * Real.cos ψ) ^ p = r ^ p * (cc H r - 2 * Real.cos ψ) ^ p := by
    intro ψ
    rw [← Real.mul_rpow hr.le (by linarith [Real.cos_le_one ψ])]
    congr 1
    unfold cc; field_simp
  unfold f0
  simp only [e]
  rw [intervalIntegral.integral_const_mul, shift_pi hp]
  ring

/-- Lemma 2.3 of the paper: `p ≥ 1`, `H > -1`, `r > s` admissible.  It follows from `rexp_log_zero` and `rexp_log_cc`. -/
theorem lem23 {p H r s : ℝ} (hp : 1 ≤ p) (hH : -1 < H) (hs : 0 < s) (hsr : s < r)
    (hAr : 0 ≤ H + (1 - r) ^ 2) (hAs : 0 ≤ H + (1 - s) ^ 2) :
    f0 p H s < f0 p H r ∧ r ^ (-2 * p) * f0 p H r < s ^ (-2 * p) * f0 p H s := by
  have hr : 0 < r := hs.trans hsr
  have hCr := two_le_cc hr hAr
  have hCs := two_le_cc hs hAs
  have h0 : ((0 : ℕ) : ℝ) - 1 < p := by push_cast; linarith
  have hgr := rexp_pos hp h0 hCr
  have hgs := rexp_pos hp h0 hCs
  have hl : 0 < Real.log r - Real.log s := sub_pos.2 (Real.log_lt_log hs hsr)
  have hcc := rexp_log_cc hH hr hs hsr.ne'
  rw [abs_of_pos hl] at hcc
  have hL : |Real.log (rexpG p (0 : ℕ) (cc H r)) - Real.log (rexpG p (0 : ℕ) (cc H s))| ≤
      p * |Real.log (cc H r) - Real.log (cc H s)| := by
    have hr0 : 0 < cc H r := by linarith
    have hs0 : 0 < cc H s := by linarith
    rcases le_total (cc H s) (cc H r) with h | h
    · rw [abs_of_nonneg (sub_nonneg.2 (Real.log_le_log hs0 h))]; exact rexp_log_zero hp hCs h
    · rw [abs_sub_comm, abs_sub_comm (Real.log (cc H r)), abs_of_nonneg (sub_nonneg.2 (Real.log_le_log hr0 h))]
      exact rexp_log_zero hp hCr h
  have hlt : |Real.log (rexpG p (0 : ℕ) (cc H r)) - Real.log (rexpG p (0 : ℕ) (cc H s))| <
      p * (Real.log r - Real.log s) := hL.trans_lt (mul_lt_mul_of_pos_left hcc (by linarith))
  obtain ⟨h1, h2⟩ := abs_lt.1 hlt
  have h2pi : 0 < 2 * Real.pi := by positivity
  rw [f0_eq (by linarith) hr hAr, f0_eq (by linarith) hs hAs]
  have er : rexpG p (0 : ℕ) (cc H r) = Real.exp (Real.log (rexpG p (0 : ℕ) (cc H r))) := (Real.exp_log hgr).symm
  have es : rexpG p (0 : ℕ) (cc H s) = Real.exp (Real.log (rexpG p (0 : ℕ) (cc H s))) := (Real.exp_log hgs).symm
  constructor
  · refine div_lt_div_of_pos_right ?_ h2pi
    rw [er, es, Real.rpow_def_of_pos hr, Real.rpow_def_of_pos hs, ← Real.exp_add, ← Real.exp_add, Real.exp_lt_exp]
    linarith
  · rw [← mul_div_assoc, ← mul_div_assoc]
    refine div_lt_div_of_pos_right ?_ h2pi
    rw [er, es, ← mul_assoc, ← mul_assoc, ← Real.rpow_add hr, ← Real.rpow_add hs, Real.rpow_def_of_pos hr,
      Real.rpow_def_of_pos hs, ← Real.exp_add, ← Real.exp_add, Real.exp_lt_exp]
    linarith

/-- Second half of Lemma 2.1 for `p ≥ 1`: `h_k` is continuous on `ℝ` and positive for `0 ≤ k ≤ p`. -/
theorem lem21_second {p : ℝ} (hp : 1 ≤ p) {k : ℕ} (hk : (k : ℝ) ≤ p) :
    Continuous (AsStated.h p k) ∧ ∀ y, 0 < AsStated.h p k y := by
  have e : AsStated.h p k = fun y => rexpG p k (2 * Real.cosh y) / (2 * Real.pi) :=
    funext fun y => AsStated.h_eq (by linarith) k y
  rw [e]
  refine ⟨((rexp_continuous_C (by linarith) k).comp (continuous_const.mul Real.continuous_cosh)).div_const _,
    fun y => div_pos (rexp_pos hp (by linarith) (AsStated.two_le_two_cosh y)) (by positivity)⟩

end U3

#print axioms U3.lem23
#print axioms U3.lem21_second
#check @NR.rexp_fourierR
