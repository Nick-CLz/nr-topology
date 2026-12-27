import NRConjecture.RealExponent
import NRConjecture.System
open Complex MeasureTheory intervalIntegral ComplexConjugate

-- for the integer exponent p = n - 1 the real-exponent sum is the potential of the first theorem
theorem potentialR_eq {n : ℕ} (hn : 1 ≤ n) (H : ℝ) (x : Fin n → ℂ) (z : ℂ) :
    NR.potentialR n ((n : ℝ) - 1) H x z = NR.potential n H x z := by
  unfold NR.potentialR NR.potential
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [← Nat.cast_one, ← Nat.cast_sub hn, Real.rpow_natCast]

-- fourierR is 2π times (1/(2π)) ∫_0^{2π} f(t) e^{-ikt} dt : literally the definition
example (n : ℕ) (p H : ℝ) (x : Fin n → ℂ) (k : ℕ) : NR.fourierR n p H x k =
    ∫ t in (0 : ℝ)..(2 * Real.pi), ((∑ j, (H + ‖exp (t * I) - x j‖ ^ 2) ^ p : ℝ) : ℂ) * exp (-I * k * t) := by
  unfold NR.fourierR NR.potentialR
  refine intervalIntegral.integral_congr fun t _ => ?_
  simp only [Complex.normSq_eq_norm_sq]
  congr 2
  ring

theorem int_exp (q : ℤ) : ∫ t in (0 : ℝ)..(2 * Real.pi), exp (((q : ℂ) * I) * t) = if q = 0 then (2 * Real.pi : ℂ) else 0 := by
  split_ifs with h
  · subst h; simp
  · have h0 : (q : ℂ) * I ≠ 0 := mul_ne_zero (by exact_mod_cast h) I_ne_zero
    have hd : ∀ t : ℝ, HasDerivAt (fun t : ℝ => exp (((q : ℂ) * I) * t) / ((q : ℂ) * I)) (exp (((q : ℂ) * I) * t)) t := by
      intro t
      have h1 : HasDerivAt (fun t : ℝ => ((q : ℂ) * I) * (t : ℂ)) ((q : ℂ) * I) t := by
        simpa using (Complex.ofRealCLM.hasDerivAt (x := t)).const_mul ((q : ℂ) * I)
      have h2 := h1.cexp.div_const ((q : ℂ) * I)
      rwa [mul_div_cancel_right₀ _ h0] at h2
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => hd t)
      ((by fun_prop : Continuous fun t : ℝ => exp (((q : ℂ) * I) * t)).intervalIntegrable _ _)]
    have h1 : exp ((q : ℂ) * I * ((2 * Real.pi : ℝ) : ℂ)) = 1 := by
      rw [Complex.exp_eq_one_iff]
      exact ⟨q, by push_cast; ring⟩
    rw [h1]; simp

theorem coeff_aux (m : ℕ) (e0 : ℂ) (e e' : ℕ → ℂ) {k : ℕ} (hk : 1 ≤ k) (hk' : k ≤ m) :
    ∫ t in (0 : ℝ)..(2 * Real.pi), (e0 * exp (((-(k : ℤ) : ℤ) : ℂ) * I * t) + ∑ l ∈ Finset.Icc 1 m,
        (e l * exp (((-(l : ℤ) - k : ℤ) : ℂ) * I * t) + e' l * exp ((((l : ℤ) - k : ℤ) : ℂ) * I * t))) =
      2 * Real.pi * e' k := by
  have hc : ∀ (c : ℂ) (q : ℤ), Continuous fun t : ℝ => c * exp (((q : ℂ) * I) * t) := fun c q => by fun_prop
  have hc2 : ∀ l : ℕ, Continuous fun t : ℝ => e l * exp (((-(l : ℤ) - k : ℤ) : ℂ) * I * t) +
      e' l * exp ((((l : ℤ) - k : ℤ) : ℂ) * I * t) := fun l => (hc _ _).add (hc _ _)
  rw [intervalIntegral.integral_add ((hc _ _).intervalIntegrable _ _)
    ((continuous_finsetSum _ fun l _ => hc2 l).intervalIntegrable _ _),
    intervalIntegral.integral_const_mul, int_exp, ite_eq_right (by omega), mul_zero, zero_add,
    intervalIntegral.integral_finsetSum fun l _ => (hc2 l).intervalIntegrable _ _]
  have h3 : ∀ l : ℕ, ∫ t in (0 : ℝ)..(2 * Real.pi), (e l * exp (((-(l : ℤ) - k : ℤ) : ℂ) * I * t) +
      e' l * exp ((((l : ℤ) - k : ℤ) : ℂ) * I * t)) =
      e l * (if (-(l : ℤ) - k) = 0 then (2 * Real.pi : ℂ) else 0) + e' l * (if ((l : ℤ) - k) = 0 then (2 * Real.pi : ℂ) else 0) := by
    intro l
    rw [intervalIntegral.integral_add ((hc _ _).intervalIntegrable _ _) ((hc _ _).intervalIntegrable _ _),
      intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, int_exp, int_exp]
  rw [Finset.sum_congr rfl fun l _ => h3 l, Finset.sum_eq_single k]
  · rw [ite_eq_right (by omega), ite_eq_left (by omega)]; ring
  · intro l hl hlk
    rw [ite_eq_right (by have := (Finset.mem_Icc.1 hl).1; omega), ite_eq_right (by omega)]; ring
  · intro h; exact absurd (Finset.mem_Icc.2 ⟨hk, hk'⟩) h

theorem expand_aux (m : ℕ) (e0 : ℂ) (e : ℕ → ℂ) (k : ℕ) (t : ℝ) :
    (e0 + ∑ l ∈ Finset.Icc 1 m, (-1) ^ l * (e l * conj (exp (t * I)) ^ l + conj (e l) * exp (t * I) ^ l)) *
      exp (-(k * t) * I) =
    e0 * exp (((-(k : ℤ) : ℤ) : ℂ) * I * t) + ∑ l ∈ Finset.Icc 1 m,
        ((-1) ^ l * e l * exp (((-(l : ℤ) - k : ℤ) : ℂ) * I * t) +
          (-1) ^ l * conj (e l) * exp ((((l : ℤ) - k : ℤ) : ℂ) * I * t)) := by
  have hcz : conj (exp (t * I)) = exp (-(t * I)) := by
    rw [← Complex.exp_conj]; congr 1; simp
  have h0 : exp (((-(k : ℤ) : ℤ) : ℂ) * I * t) = exp (-(k * t) * I) := by
    congr 1; push_cast; ring
  have h1 : ∀ l : ℕ, exp (((-(l : ℤ) - k : ℤ) : ℂ) * I * t) = exp (-(t * I)) ^ l * exp (-(k * t) * I) := by
    intro l
    rw [← Complex.exp_nat_mul, ← Complex.exp_add]; congr 1; push_cast; ring
  have h2 : ∀ l : ℕ, exp ((((l : ℤ) - k : ℤ) : ℂ) * I * t) = exp (t * I) ^ l * exp (-(k * t) * I) := by
    intro l
    rw [← Complex.exp_nat_mul, ← Complex.exp_add]; congr 1; push_cast; ring
  rw [add_mul, Finset.sum_mul, h0]
  refine congrArg _ (Finset.sum_congr rfl fun l _ => ?_)
  rw [h1, h2, hcz]
  generalize exp (-(t * I)) ^ l = u
  generalize exp (t * I) ^ l = v
  generalize exp (-(k * t) * I) = w
  ring

-- for p = n - 1 : fourierR n p H x k = 2π (-1)^k conj (E_k), as it should be if (-1)^k E_k is the coefficient of e^{-ikt}
theorem fourierR_eq_E {n : ℕ} (hn : 1 ≤ n) (H : ℝ) (x : Fin n → ℂ) {k : ℕ} (hk : 1 ≤ k) (hk' : k ≤ n - 1) :
    NR.fourierR n ((n : ℝ) - 1) H x k = 2 * Real.pi * ((-1) ^ k * conj (NR.E n H k x)) := by
  have h1 := coeff_aux (n - 1) (NR.E n H 0 x) (fun l => (-1) ^ l * NR.E n H l x) (fun l => (-1) ^ l * conj (NR.E n H l x)) hk hk'
  refine Eq.trans ?_ h1
  unfold NR.fourierR
  refine intervalIntegral.integral_congr fun t _ => ?_
  have hz : Complex.normSq (exp (t * I)) = 1 := by
    rw [Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow]
  have h2 := expand_aux (n - 1) (NR.E n H 0 x) (fun l => NR.E n H l x) k t
  rw [← NR.potential_expansion n H x hz, ← potentialR_eq hn] at h2
  exact h2
#print axioms fourierR_eq_E
