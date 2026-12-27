module

public import NRConjecture.Criterion
public import NRConjecture.Chord
public import NRConjecture.System

@[expose] public section

open Finset ComplexConjugate

namespace NR

/-- The property of the speeds `v k` (`1 ≤ k ≤ n-1`) which is needed for Proposition 8.5(i): the lower bound of the refined pair
kernel by Lemma 8.7 is positive. -/
def KernelPos (n : ℕ) (v : ℕ → ℝ) : Prop :=
  ∀ (τ : ℝ) (η : ℂ) (M : ℕ → ℝ), τ ≠ 0 → Complex.normSq η = 1 →
    (∀ k ∈ Ico 1 n, 2 + v k ^ 2 * τ ^ 2 ≤ M k ∧ M k ≤ 2 * Real.cosh (v k * τ)) →
    0 < Real.cosh (((n : ℝ) - 1) * τ) + ∑ k ∈ Ico 1 n, (1 - (k : ℝ) / n) * (M k * (η ^ k).re)

/-- The upper bound of Lemma 8.7 is at most `2 cosh (v τ)`. -/
theorem chord_upper_le {v δ : ℝ} (hδ : δ ^ 2 ≤ v ^ 2) (τ : ℝ) :
    2 + v ^ 2 * τ ^ 2 + 2 * v ^ 2 * ∑' i : ℕ, δ ^ (2 * i + 2) * τ ^ (2 * i + 4) / ((2 * i + 4).factorial : ℝ) ≤
      2 * Real.cosh (v * τ) := by
  have h3 := (hasSum_nat_add_iff' 2).2 (Real.hasSum_cosh (v * τ))
  have h4 : ∀ i : ℕ, v ^ 2 * (δ ^ (2 * i + 2) * τ ^ (2 * i + 4) / ((2 * i + 4).factorial : ℝ)) ≤
      (v * τ) ^ (2 * (i + 2)) / ((2 * (i + 2)).factorial : ℝ) := by
    intro i
    have e2 : 2 * (i + 2) = 2 * i + 4 := by ring
    rw [e2, ← mul_div_assoc]
    apply div_le_div_of_nonneg_right _ (Nat.cast_nonneg _)
    have h5 : δ ^ (2 * i + 2) ≤ v ^ (2 * i + 2) := by
      rw [show 2 * i + 2 = 2 * (i + 1) by ring, pow_mul, pow_mul]
      exact pow_le_pow_left₀ (sq_nonneg δ) hδ _
    have h6 : 0 ≤ τ ^ (2 * i + 4) := Even.pow_nonneg ⟨i + 2, by ring⟩ _
    have h7 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right h5 h6) (sq_nonneg v)
    refine h7.trans_eq ?_
    ring
  have h8 : ∀ i : ℕ, 0 ≤ v ^ 2 * (δ ^ (2 * i + 2) * τ ^ (2 * i + 4) / ((2 * i + 4).factorial : ℝ)) := by
    intro i
    refine mul_nonneg (sq_nonneg v) (div_nonneg (mul_nonneg ?_ ?_) (Nat.cast_nonneg _))
    · exact Even.pow_nonneg ⟨i + 1, by ring⟩ _
    · exact Even.pow_nonneg ⟨i + 2, by ring⟩ _
  have h9 := (Summable.of_nonneg_of_le h8 h4 h3.summable).tsum_le_tsum h4 h3.summable
  rw [tsum_mul_left, h3.tsum_eq] at h9
  simp only [Finset.sum_range_succ, Finset.sum_range_zero] at h9
  norm_num at h9
  have h10 : (v * τ) ^ 2 = v ^ 2 * τ ^ 2 := mul_pow _ _ _
  rw [h10] at h9
  linarith

/-- Lemma 8.7 for the quotient `φ(t) = f(e^t) / e^(m t)`, `f(r) = r^k g(r²)`, where `g` is a polynomial with nonnegative
coefficients and `deg g ≤ m - k`. -/
theorem degree_chord {m k : ℕ} (hk : k ≤ m) {g : Polynomial ℝ} (h0 : g ≠ 0) (hc : ∀ i, 0 ≤ g.coeff i)
    (hdeg : g.natDegree ≤ m - k) {v : ℝ} (hv : (m : ℝ) - k ≤ v) :
    ∃ u φ : ℝ → ℝ, (∀ t, 0 < φ t) ∧
      (∀ t, Real.exp t ^ k * g.eval (Real.exp t ^ 2) = φ t * Real.exp t ^ m) ∧ ∀ s t : ℝ,
      2 + v ^ 2 * (t - s) ^ 2 ≤ φ t / φ s + φ s / φ t + φ t * φ s * (u t - u s) ^ 2 ∧
      φ t / φ s + φ s / φ t + φ t * φ s * (u t - u s) ^ 2 ≤ 2 * Real.cosh (v * (t - s)) := by
  have hkm : (0 : ℝ) ≤ (m : ℝ) - k := sub_nonneg.2 (by exact_mod_cast hk)
  have hS : g.support.Nonempty := Polynomial.support_nonempty.2 h0
  have hA : ∀ i ∈ g.support, 0 < g.coeff i := fun i hi =>
    lt_of_le_of_ne (hc i) (Ne.symm (Polynomial.mem_support_iff.1 hi))
  obtain ⟨u, hu⟩ := chord g.support (fun i => g.coeff i) (fun i => (k : ℝ) + 2 * i - m) hS hA (v := v)
    (d := (m : ℝ) - k) hkm hv (fun i hi => by
      have h1 : i ≤ m - k := (Polynomial.le_natDegree_of_mem_supp i hi).trans hdeg
      have h2 : (i : ℝ) ≤ (m : ℝ) - k := by
        have : i + k ≤ m := by omega
        have : (i : ℝ) + k ≤ m := by exact_mod_cast this
        linarith
      have h3 : (0 : ℝ) ≤ i := Nat.cast_nonneg i
      rw [abs_le]
      constructor <;> linarith) rfl
  refine ⟨u, _, fun t => expSum_pos _ (fun i _ => hc i) (by obtain ⟨i, hi⟩ := hS; exact ⟨i, hi, hA i hi⟩) t,
    fun t => ?_, fun s t => ⟨(hu s t).1, (hu s t).2.trans (chord_upper_le ?_ _)⟩⟩
  · rw [Polynomial.eval_eq_sum, Polynomial.sum_def, expSum, Finset.mul_sum, Finset.sum_mul]
    refine Finset.sum_congr rfl fun i _ => ?_
    have h4 : Real.exp (((k : ℝ) + 2 * i - m) * t) * Real.exp t ^ m = Real.exp t ^ k * (Real.exp t ^ 2) ^ i := by
      rw [← pow_mul, ← Real.exp_natCast_mul, ← Real.exp_natCast_mul, ← Real.exp_natCast_mul, ← Real.exp_add, ← Real.exp_add]
      congr 1
      push_cast
      ring
    rw [mul_assoc, h4]
    ring
  · rcases eq_or_lt_of_le (hkm.trans hv) with h | h
    · have h5 : (m : ℝ) - k = 0 := le_antisymm (hv.trans h.symm.le) hkm
      rw [h5, zero_mul, zero_pow two_ne_zero]
      exact sq_nonneg v
    · have h6 : ((m : ℝ) - k) ^ 2 / v ^ 2 ≤ 1 := by
        rw [div_le_one (by positivity)]
        exact pow_le_pow_left₀ hkm hv 2
      rw [mul_pow, Real.sq_sqrt (by linarith)]
      have h7 : ((m : ℝ) - k) ^ 2 * (2 - ((m : ℝ) - k) ^ 2 / v ^ 2) =
          v ^ 2 - (v ^ 2 - ((m : ℝ) - k) ^ 2) ^ 2 / v ^ 2 := by
        field_simp
        ring
      rw [h7]
      have h8 : 0 ≤ (v ^ 2 - ((m : ℝ) - k) ^ 2) ^ 2 / v ^ 2 := by positivity
      linarith

/-- `x_j^k g(|x_j|²) = f(|x_j|) (x_j/|x_j|)^k` with `f(r) = r^k g(r²)`. -/
theorem sys_eq_sum_dir {n : ℕ} (g : ℕ → ℝ → ℝ) (k : ℕ) (x : Fin n → ℂ) :
    sys g k x = ∑ j, ((‖x j‖ ^ k * g k (‖x j‖ ^ 2) : ℝ) : ℂ) * dir (x j) ^ k := by
  unfold sys
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Complex.normSq_eq_norm_sq]
  conv_lhs => rw [← norm_mul_dir (x j), mul_pow]
  rw [norm_mul_dir]
  push_cast
  ring

/-- Proposition 8.5(i) for all `n` for which there are speeds with a positive kernel. -/
theorem regular_of_kernelPos {n : ℕ} (hn : 2 ≤ n) {v : ℕ → ℝ} (hv : ∀ k ∈ Ico 1 n, (n : ℝ) - 1 - k ≤ v k)
    (hK : KernelPos n v) (g : ℕ → Polynomial ℝ) (h0 : ∀ k, 1 ≤ k → k ≤ n - 1 → g k ≠ 0)
    (hc : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ i, 0 ≤ (g k).coeff i)
    (hdeg : ∀ k, 1 ≤ k → k ≤ n - 1 → (g k).natDegree ≤ n - 1 - k) {x : Fin n → ℂ} (hx : x ≠ 0)
    (hsys : ∀ k, 1 ≤ k → k ≤ n - 1 → sys (fun k y => (g k).eval y) k x = 0) : IsRegularPolygon x := by
  have hn1 : ((n - 1 : ℕ) : ℝ) = (n : ℝ) - 1 := by rw [Nat.cast_sub (by omega)]; simp
  have hex : ∀ k, k ∈ Icc 1 (n - 1) → ∃ u φ : ℝ → ℝ, (∀ t, 0 < φ t) ∧
      (∀ t, Real.exp t ^ k * (g k).eval (Real.exp t ^ 2) = φ t * Real.exp t ^ (n - 1)) ∧ ∀ s t : ℝ,
      2 + v k ^ 2 * (t - s) ^ 2 ≤ φ t / φ s + φ s / φ t + φ t * φ s * (u t - u s) ^ 2 ∧
      φ t / φ s + φ s / φ t + φ t * φ s * (u t - u s) ^ 2 ≤ 2 * Real.cosh (v k * (t - s)) := by
    intro k hk
    obtain ⟨hk1, hk2⟩ := Finset.mem_Icc.1 hk
    refine degree_chord hk2 (h0 k hk1 hk2) (hc k hk1 hk2) (hdeg k hk1 hk2) ?_
    rw [hn1]
    exact hv k (Finset.mem_Ico.2 ⟨hk1, by omega⟩)
  choose! u φ hφ hf hu using hex
  have hfr : ∀ k ∈ Icc 1 (n - 1), ∀ r : ℝ, 0 < r →
      r ^ k * (g k).eval (r ^ 2) = φ k (Real.log r) * r ^ (n - 1) := by
    intro k hk r hr
    have := hf k hk (Real.log r)
    rwa [Real.exp_log hr] at this
  refine regular_of_refined_pair_test hn (A := Set.Ioi 0) (fun r hr => hr) (fun r => r ^ (n - 1))
    (fun k r => r ^ k * (g k).eval (r ^ 2)) (fun k r => u k (Real.log r)) (fun r hr => pow_pos hr _) ?_ ?_ ?_ hx ?_ ?_
  · intro k hk1 hk2 r hr
    have hk := Finset.mem_Icc.2 ⟨hk1, hk2⟩
    show 0 < r ^ k * (g k).eval (r ^ 2)
    rw [hfr k hk r hr]
    exact mul_pos (hφ k hk _) (pow_pos hr _)
  · intro k hk1 _
    show (0 : ℝ) ^ k * _ = 0
    rw [zero_pow (by omega), zero_mul]
  · intro r hr s hs hrs θ
    have hr0 : 0 < r := hr
    have hs0 : 0 < s := hs
    have hτ : Real.log r - Real.log s ≠ 0 := by
      intro h
      exact hrs (Real.log_injOn_pos hr hs (sub_eq_zero.1 h))
    have hη : Complex.normSq (Complex.exp (θ * Complex.I)) = 1 := by
      rw [Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow]
    have hre : ∀ k : ℕ, (Complex.exp (θ * Complex.I) ^ k).re = Real.cos (k * θ) := by
      intro k
      rw [← Complex.exp_natCast_mul, show (k : ℂ) * (θ * Complex.I) = ((k * θ : ℝ) : ℂ) * Complex.I by
        push_cast; ring, Complex.exp_ofReal_mul_I_re]
    have h := hK (Real.log r - Real.log s) (Complex.exp (θ * Complex.I))
      (fun k => φ k (Real.log r) / φ k (Real.log s) + φ k (Real.log s) / φ k (Real.log r) +
        φ k (Real.log r) * φ k (Real.log s) * (u k (Real.log r) - u k (Real.log s)) ^ 2) hτ hη
      (fun k hk => hu k (by simp only [Finset.mem_Ico, Finset.mem_Icc] at *; omega) _ _)
    refine h.trans_eq ?_
    have hw : (r ^ (n - 1) / s ^ (n - 1) + s ^ (n - 1) / r ^ (n - 1)) / 2 =
        Real.cosh (((n : ℝ) - 1) * (Real.log r - Real.log s)) := by
      rw [← hn1, Real.cosh_eq]
      have e1 : Real.exp (((n - 1 : ℕ) : ℝ) * (Real.log r - Real.log s)) = r ^ (n - 1) / s ^ (n - 1) := by
        rw [Real.exp_natCast_mul, Real.exp_sub, Real.exp_log hr0, Real.exp_log hs0, div_pow]
      have e2 : Real.exp (-(((n - 1 : ℕ) : ℝ) * (Real.log r - Real.log s))) = s ^ (n - 1) / r ^ (n - 1) := by
        rw [Real.exp_neg, e1, inv_div]
      rw [e1, e2]
    have hI : Ico 1 n = Icc 1 (n - 1) := by
      ext k; simp only [Finset.mem_Ico, Finset.mem_Icc]; omega
    unfold pairVstar pairV
    rw [hw, hI, add_assoc, Finset.mul_sum, ← Finset.sum_add_distrib]
    congr 1
    refine Finset.sum_congr rfl fun k hk => ?_
    have e1 := hφ k hk (Real.log r)
    have e2 := hφ k hk (Real.log s)
    have e3 : r ^ k * (g k).eval (r ^ 2) / r ^ (n - 1) = φ k (Real.log r) := by
      rw [hfr k hk r hr0, mul_div_cancel_right₀ _ (pow_pos hr0 _).ne']
    have e4 : s ^ k * (g k).eval (s ^ 2) / s ^ (n - 1) = φ k (Real.log s) := by
      rw [hfr k hk s hs0, mul_div_cancel_right₀ _ (pow_pos hs0 _).ne']
    have e5 : r ^ k * (g k).eval (r ^ 2) * (s ^ k * (g k).eval (s ^ 2)) / (r ^ (n - 1) * s ^ (n - 1)) =
        φ k (Real.log r) * φ k (Real.log s) := by
      rw [mul_div_mul_comm, e3, e4]
    simp only [e3, e4, e5]
    rw [hre, Real.cosh_eq, Real.exp_neg, Real.exp_log (div_pos e1 e2), inv_div]
    ring
  · intro j
    rcases eq_or_ne (x j) 0 with h | h
    · exact Or.inl h
    · exact Or.inr (norm_pos_iff.2 h)
  · intro k hk1 hk2
    have h := hsys k hk1 hk2
    rw [sys_eq_sum_dir] at h
    exact h

end NR
