import NRConjecture.Bet
import NRConjecture.Barrier
import NRConjecture.RealExponent
open Finset

namespace Audit
theorem deriv_G (m k : ℕ) : deriv (fun s => NR.G m k s) = fun s => (m : ℝ) * NR.G (m - 1) k s :=
  funext fun C => (NR.hasDerivAt_G m k C).deriv

/-- formula (odeC) of Lemma 7.6 with literal derivatives, for all m, k and all real C -/
theorem odeC {m : ℕ} (k : ℕ) (C : ℝ) :
    (C ^ 2 - 4) * deriv (deriv (fun s => NR.G m k s)) C + (1 - 2 * m) * C * deriv (fun s => NR.G m k s) C +
      ((m : ℝ) ^ 2 - (k : ℝ) ^ 2) * NR.G m k C = 0 := by
  have h2 : deriv (deriv (fun s => NR.G m k s)) C = (m : ℝ) * (((m - 1 : ℕ) : ℝ) * NR.G (m - 1 - 1) k C) := by
    rw [deriv_G]
    exact ((NR.hasDerivAt_G (m - 1) k C).const_mul (m : ℝ)).deriv
  rw [h2, deriv_G]
  rcases m with _ | _ | m
  · rcases k with _ | k <;> simp [NR.G]
  · rcases k with _ | _ | k <;> simp [NR.G] <;> ring
  · have h := NR.G_three_term C (m + 1) k
    simp only [Nat.add_sub_cancel] at h ⊢
    push_cast at h ⊢
    linear_combination h

/-- β of the paper -/
noncomputable def beta (m k : ℕ) (C : ℝ) : ℝ := C * deriv (fun s => NR.G m k s) C / NR.G m k C

theorem beta_eq (m k : ℕ) (C : ℝ) : beta m k C = NR.bet m k C := by rw [beta, NR.bet, deriv_G]

/-- formula (recursion) of Lemma 7.6 -/
theorem recursion {m k : ℕ} (hk : k ≤ m) {C : ℝ} (hC : 0 < C) :
    0 < 2 * (m : ℝ) + 1 - (1 - 4 / C ^ 2) * beta m k C ∧
    beta (m + 1) k C = (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) / (2 * (m : ℝ) + 1 - (1 - 4 / C ^ 2) * beta m k C) := by
  have h1 := NR.bet_succ_mul hk hC
  have h2 := NR.bet_factor_pos hk hC
  have hC2 : 0 < C ^ 2 := by positivity
  have e : 2 * (m : ℝ) + 1 - (1 - 4 / C ^ 2) * NR.bet m k C = ((2 * (m : ℝ) + 1) * C ^ 2 - (C ^ 2 - 4) * NR.bet m k C) / C ^ 2 := by
    field_simp
  rw [beta_eq, beta_eq, e]
  refine ⟨div_pos h2 hC2, ?_⟩
  rw [div_div_eq_mul_div, eq_div_iff h2.ne', h1]
  ring

theorem recursion_top (m : ℕ) (C : ℝ) : beta (m + 1) (m + 1) C = 0 := by
  rw [beta_eq, NR.bet, Nat.add_sub_cancel, NR.G_eq_zero C m (m + 1) (Nat.lt_succ_self m)]
  simp

/-- the last statement of Lemma 7.6 -/
theorem beta_cone {C : ℝ} (hC : 2 ≤ C) (m : ℕ) : NR.Cone m (fun k => beta m k C) := by
  refine ((NR.cone_logDeriv hC m).smul (a := C) (by linarith)).congr fun k _ => ?_
  show beta m k C = _
  rw [beta_eq, NR.bet, mul_div_assoc]

/-- Lemma 9.3 in the notation of the paper -/
noncomputable def kappa (m : ℕ) (C x : ℝ) : ℝ := (m ^ 2 - x ^ 2) / (m + √(x ^ 2 + 4 / C ^ 2 * (m ^ 2 - x ^ 2)))

theorem kappa_eq {m : ℕ} {C x : ℝ} (hC : 0 < C) : kappa m C x = NR.kap m C x := by
  have h1 : NR.zz m C x = C * √(x ^ 2 + 4 / C ^ 2 * (m ^ 2 - x ^ 2)) := by
    rw [NR.zz, show 4 * ((m : ℝ) ^ 2 - x ^ 2) + C ^ 2 * x ^ 2 = C ^ 2 * (x ^ 2 + 4 / C ^ 2 * (m ^ 2 - x ^ 2)) by field_simp; ring,
      Real.sqrt_mul (sq_nonneg C), Real.sqrt_sq hC.le]
  rw [kappa, NR.kap, h1, mul_comm (m : ℝ) C, ← mul_add, mul_div_mul_left _ _ hC.ne']

theorem lem93 {m k : ℕ} (hm : 4 ≤ m) (hk : k ≤ m) :
    (∀ C : ℝ, 0 < C → C ≤ 2 → (Odd (m - k) → kappa m C k ≤ beta m k C ∧ beta m k C ≤ kappa m C k + 1) ∧
      (Even (m - k) → |beta m k C - kappa m C k| ≤ 1 / 3)) ∧
    (∀ C : ℝ, 2 ≤ C → C ≤ 4 → kappa m C k ≤ beta m k C ∧ beta m k C ≤ (1 + 1 / (2 * (m : ℝ) - 3)) * kappa m C k) := by
  refine ⟨fun C hC hC2 => ⟨fun ho => ?_, fun he => ?_⟩, fun C hC hC4 => ?_⟩
  · rw [kappa_eq hC, beta_eq]; exact NR.bet_odd_of_le_two hm hk ho hC hC2
  · rw [kappa_eq hC, beta_eq, abs_le]
    have h := NR.bet_even_of_le_two hm hk he hC hC2
    constructor <;> linarith [h.1, h.2]
  · rw [kappa_eq (by linarith), beta_eq, mul_comm]; exact NR.bet_of_two_le (by omega) hk hC hC4

/-- Remark 7.7: k ↦ b(y; k²) = ∂_y log h_k(y) lies in the cone K_m for y > 0 and real p ≥ m, p ≥ 1;
the functions h_k(y) of the paper are g_{p,k}(2 cosh y)/(2π) (see S4_thm71.lean), so the factor 2π does not matter -/
theorem rem77 {p : ℝ} (hp : 1 ≤ p) {m : ℕ} (hm : (m : ℝ) ≤ p) {y : ℝ} (hy : 0 < y) :
    NR.Cone m (fun k => deriv (fun t => Real.log (NR.rexpG p k (2 * Real.cosh t))) y) := by
  have hC : 2 < 2 * Real.cosh y := by
    rw [Real.cosh_eq]; linarith [Real.add_one_lt_exp hy.ne', Real.add_one_lt_exp (neg_ne_zero.2 hy.ne')]
  have hs : 0 < Real.sinh y := by
    rw [Real.sinh_eq]; linarith [Real.exp_lt_exp.2 (show -y < y by linarith)]
  refine ((NR.rexp_cone hp m hm _ hC).smul (a := 2 * Real.sinh y) (by linarith)).congr fun k hk => ?_
  have hk' : (k : ℝ) - 1 < p := by have : (k : ℝ) ≤ m := Nat.cast_le.2 hk
                                   linarith
  have h0 := NR.rexp_pos hp hk' hC.le
  have h1 : HasDerivAt (fun t : ℝ => 2 * Real.cosh t) (2 * Real.sinh y) y := by
    have e1 : (fun t : ℝ => 2 * Real.cosh t) = fun t => Real.exp t + Real.exp (-t) := by
      funext t; rw [Real.cosh_eq]; ring
    have e2 : 2 * Real.sinh y = Real.exp y + Real.exp (-y) * -1 := by rw [Real.sinh_eq]; ring
    rw [e1, e2]
    exact (Real.hasDerivAt_exp y).add ((hasDerivAt_neg y).exp)
  have h3 : HasDerivAt (fun t : ℝ => NR.rexpG p k (2 * Real.cosh t)) (p * NR.rexpG (p - 1) k (2 * Real.cosh y) * (2 * Real.sinh y)) y := by
    have h4 : HasDerivAt (fun C => NR.rexpG p k C) (p * NR.rexpG (p - 1) k (2 * Real.cosh y)) ((fun t : ℝ => 2 * Real.cosh t) y) :=
      NR.rexp_hasDerivAt p k hC
    exact HasDerivAt.comp (h₂ := fun C => NR.rexpG p k C) (h := fun t : ℝ => 2 * Real.cosh t) y h4 h1
  have h2 := h3.log h0.ne'
  refine h2.deriv.trans ?_
  show p * NR.rexpG (p - 1) k (2 * Real.cosh y) * (2 * Real.sinh y) / NR.rexpG p k (2 * Real.cosh y) =
    2 * Real.sinh y * (p * NR.rexpG (p - 1) k (2 * Real.cosh y) / NR.rexpG p k (2 * Real.cosh y))
  ring
end Audit
#print axioms Audit.odeC
#print axioms Audit.recursion
#print axioms Audit.beta_cone
#print axioms Audit.lem93
#print axioms Audit.rem77
