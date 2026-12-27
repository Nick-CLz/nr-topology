import NRConjecture.KernelNeg
import NRConjecture.StabilityNeg
import NRConjecture.RealExponent
import NRConjecture.Count
open Finset ComplexConjugate

namespace Audit
/-- Corollary 9.4 in the stated form -/
theorem cor94_a {m k : ℕ} (hm : 0 < m) (hk : k ≤ m) {C : ℝ} (hC : 0 < C) (hC2 : C ≤ 2) :
    NR.kap m C k ≤ 1 / 2 * (((m : ℝ) ^ 2 - (k : ℝ) ^ 2) / m) := by
  have := NR.kap_le_of_le_two (m := m) (x := k) (C := C) (by exact_mod_cast hm) hC hC2 (by positivity) (by exact_mod_cast hk)
  refine this.trans (le_of_eq ?_)
  field_simp

theorem cor94_b {m k : ℕ} (hm : 0 < m) (hk : k ≤ m) {C : ℝ} (hC : 2 ≤ C) :
    NR.kap m C k ≤ C / (C + 2) * (((m : ℝ) ^ 2 - (k : ℝ) ^ 2) / m) := by
  have := NR.kap_le_of_two_le (m := m) (x := k) (C := C) (by exact_mod_cast hm) hC (by positivity) (by exact_mod_cast hk)
  refine this.trans (le_of_eq ?_)
  field_simp

theorem cor94_c {m k : ℕ} (hm : 0 < m) (hk : k ≤ m) {c : ℝ} (hc : 2 ≤ c) :
    ∫ C in (2 : ℝ)..c, NR.kap m C k / C ≤ ((m : ℝ) ^ 2 - (k : ℝ) ^ 2) / m * Real.log ((c + 2) / 4) := by
  have h := NR.kneg_kk_two_le hm hk two_pos le_rfl hc
  rw [NR.kk_self, sub_zero] at h
  rw [Real.log_div (by linarith) (by norm_num)]
  rw [show (2 : ℝ) + 2 = 4 by norm_num] at h
  exact h

theorem cor94_d {m k : ℕ} (hm : 0 < m) (hk : k ≤ m) {c : ℝ} (hc : 2 ≤ c) (hc4 : c ≤ 4) :
    ∫ C in (2 : ℝ)..c, NR.kap m C k / C ≤ 3 / 5 * (((m : ℝ) ^ 2 - (k : ℝ) ^ 2) / m) * Real.log (c / 2) := by
  refine (cor94_c hm hk hc).trans ?_
  have h := NR.kneg_log_le (s := c / 2) (by linarith) (by linarith)
  rw [show (c / 2 + 1) / 2 = (c + 2) / 4 by ring] at h
  have h0 : 0 ≤ ((m : ℝ) ^ 2 - (k : ℝ) ^ 2) / m := by
    have : (k : ℝ) ≤ m := by exact_mod_cast hk
    have hk0 : (0 : ℝ) ≤ k := by positivity
    exact div_nonneg (by nlinarith) (by positivity)
  nlinarith [mul_le_mul_of_nonneg_left h h0]

/-- Lemma 9.9, the kernel -/
theorem lem99_kernel {n : ℕ} (hn : 2 ≤ n) {β s : ℝ} (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1) (hs0 : 0 ≤ s) (hs1 : s ≤ 1) {a : Fin n → ℂ}
    (ha : NR.IsRegularPolygon a) : ∃ L : (Fin n → ℂ) →L[ℝ] (Fin (n - 1) → ℂ),
      HasFDerivAt (NR.sysMap (NR.stabnegG (n - 1) β s)) L a ∧ ∀ v, L v = 0 ↔ ∃ c : ℂ, v = fun j => c * a j := by
  obtain ⟨-, L, hL, hker, -⟩ := NR.nondegenerate hn (g := NR.stabnegG (n - 1) β s)
    (g' := fun k y => (NR.stabnegP (n - 1) β s k).derivative.eval y)
    (fun k _ _ y hy => (NR.stabneg_G_deriv _ hβ0 hβ1 hs0 hs1 k hy).1)
    (fun k _ _ y hy => NR.stabneg_G_pos _ hβ0 hβ1 hs0 hs1 k hy)
    (fun k _ _ y hy => (NR.stabneg_G_deriv _ hβ0 hβ1 hs0 hs1 k hy).2) ha
  exact ⟨L, hL, hker⟩

/-- the Fejér type sum `fsum` is the exponential sum of Proposition 9.7 -/
theorem fsum_eq (m : ℕ) (φ : ℕ → ℝ) (θ : ℝ) : ((NR.fsum m φ θ : ℝ) : ℂ) =
    φ 0 + ∑ k ∈ Icc 1 m, (((1 - (k : ℝ) / ((m : ℝ) + 1)) * φ k : ℝ) : ℂ) * (Complex.exp ((k * θ : ℝ) * Complex.I) + Complex.exp (-((k * θ : ℝ) * Complex.I))) := by
  rw [NR.fsum, Complex.ofReal_add, Complex.ofReal_mul, Complex.ofReal_sum, Finset.mul_sum]
  congr 1
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [← neg_mul, ← Complex.two_cos]
  push_cast
  ring

/-- the hypothesis on the points in Theorem 7.4 is satisfiable for negative shifts, by points which are different from 0 -/
example : ∀ j, ∀ z : ℂ, Complex.normSq z = 1 → 0 ≤ (-1 / 4 : ℝ) + Complex.normSq (z - (![1 / 2, -1 / 2] : Fin 2 → ℂ) j) := by
  intro j z hz
  rw [Complex.normSq_apply] at hz
  have h1 : z.re ≤ 1 := by nlinarith [sq_nonneg z.im]
  have h2 : -1 ≤ z.re := by nlinarith [sq_nonneg z.im]
  fin_cases j <;> simp [Complex.normSq_apply] <;> nlinarith

/-- the two labelled equilateral triangles are not equivalent modulo rotation, i.e. the quotient sees the labels -/
example {ρ : ℝ} (hρ : 0 < ρ) : Nat.card (Quotient (NR.rotSetoid 3 0 ρ)) = 2 := by
  have := NR.shift_card_of_forall (n := 3) (H := 0) (by norm_num)
    (fun x hx => NR.constOnCircle_iff (by norm_num) le_rfl hx) hρ
  simpa using this
end Audit
#print axioms Audit.cor94_d
#print axioms Audit.lem99_kernel
#print axioms Audit.fsum_eq
