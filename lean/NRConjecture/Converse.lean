module

public import NRConjecture.PowerSums

@[expose] public section

/-!
# The easy converse: a regular `n`-gon centred at 0 has constant potential on the unit circle
(for every real shift `H`).
-/

open Finset Polynomial ComplexConjugate

namespace NR

/-- The middle coefficient of `(αX² + AX + β)^m` depends only on `αβ` and `A` (for `β ≠ 0`). -/
theorem mid_coeff (α A β : ℂ) (hβ : β ≠ 0) (m : ℕ) :
    ((C α * X ^ 2 + C A * X + C β) ^ m).coeff m =
      ((C (α * β) * X ^ 2 + C A * X + 1) ^ m).coeff m := by
  have h : ((C α * X ^ 2 + C A * X + C β) ^ m).comp (C β * X) =
      C (β ^ m) * (C (α * β) * X ^ 2 + C A * X + 1) ^ m := by
    rw [Polynomial.pow_comp, C_pow, ← mul_pow]
    congr 1
    simp only [add_comp, mul_comp, C_comp, X_comp, Polynomial.pow_comp, C_mul]
    ring
  have h2 := congrArg (fun p => p.coeff m) h
  simp only [comp_C_mul_X_coeff, coeff_C_mul] at h2
  exact mul_right_cancel₀ (pow_ne_zero m hβ) (by rw [h2, mul_comm])

/-- Mixed power sums of a regular polygon with common squared modulus `t`. -/
theorem IsRegularPolygon.sum_pow_mul_conj_pow {n : ℕ} {x : Fin n → ℂ} (hx : IsRegularPolygon x)
    {t : ℝ} (ht : ∀ j, Complex.normSq (x j) = t) (m k : ℕ) (hm : m < n) (hk : k ≤ 2 * m)
    (hkm : k ≠ m) : ∑ j, x j ^ k * conj (x j) ^ m = 0 := by
  have hmc : ∀ j, x j * conj (x j) = (t : ℂ) := fun j => by rw [Complex.mul_conj, ht]
  rcases lt_or_gt_of_ne hkm with hlt | hgt
  · have e : ∀ j, x j ^ k * conj (x j) ^ m = (t : ℂ) ^ k * conj (x j ^ (m - k)) := by
      intro j
      have hmk : m = k + (m - k) := by omega
      rw [map_pow, ← hmc j, mul_pow, mul_assoc, ← pow_add, ← hmk]
    rw [Finset.sum_congr rfl (fun j _ => e j), ← Finset.mul_sum, ← map_sum,
      hx.psum_eq_zero (by omega) (by omega), map_zero, mul_zero]
  · have e : ∀ j, x j ^ k * conj (x j) ^ m = x j ^ (k - m) * (t : ℂ) ^ m := by
      intro j
      have hmk : k = (k - m) + m := by omega
      rw [← hmc j, mul_pow, ← mul_assoc, ← pow_add, ← hmk]
    rw [Finset.sum_congr rfl (fun j _ => e j), ← Finset.sum_mul,
      hx.psum_eq_zero (by omega) (by omega), zero_mul]

/-- **Converse of the conjecture (all `n`, all real `H`).** The vertices of a regular `n`-gon
centred at 0 make `∑_j (H + |z - x_j|^2)^(n-1)` constant on the unit circle. -/
theorem IsRegularPolygon.constOnCircle {n : ℕ} {x : Fin n → ℂ} (hx : IsRegularPolygon x)
    (H : ℝ) : ConstOnCircle n H x := by
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · exact ⟨0, fun z _ => by simp [potential]⟩
  obtain ⟨hinj, a, ha, hxa⟩ := id hx
  let i0 : Fin n := ⟨0, hn⟩
  obtain ⟨t, ht⟩ : ∃ t : ℝ, ∀ j, Complex.normSq (x j) = t := by
    refine ⟨Complex.normSq (x i0), fun j => ?_⟩
    have h1 : Complex.normSq (x j) ^ n = Complex.normSq (x i0) ^ n := by
      rw [← map_pow, ← map_pow, hxa, hxa]
    exact (pow_left_inj₀ (Complex.normSq_nonneg _) (Complex.normSq_nonneg _) hn.ne').1 h1
  have ht0 : (t : ℂ) ≠ 0 := by
    rw [← ht i0]
    intro h
    have h' := Complex.normSq_eq_zero.1 (Complex.ofReal_eq_zero.1 h)
    apply ha; rw [← hxa i0, h', zero_pow hn.ne']
  have hmc : ∀ j, x j * conj (x j) = (t : ℂ) := fun j => by rw [Complex.mul_conj, ht]
  obtain ⟨m, hm⟩ : ∃ m, m = n - 1 := ⟨_, rfl⟩
  obtain ⟨A, hA⟩ : ∃ A : ℂ, A = (H : ℂ) + 1 + t := ⟨_, rfl⟩
  obtain ⟨q0, hq0⟩ : ∃ q0 : ℂ, q0 = ((C (t : ℂ) * X ^ 2 + C A * X + 1) ^ m).coeff m := ⟨_, rfl⟩
  refine ⟨((n : ℂ) * q0).re, fun z hz => ?_⟩
  have hz' : z * conj z = 1 := by rw [Complex.mul_conj, hz]; simp
  have hz0 : z ≠ 0 := by
    rintro rfl; simp at hz'
  obtain ⟨Q, hQ⟩ : ∃ Q : ℂ[X], Q = (C (-conj z) * X ^ 2 + C A * X + C (-(t * z))) ^ m := ⟨_, rfl⟩
  -- per-vertex identity
  have hper : ∀ j, (t : ℂ) ^ m * ((H + Complex.normSq (z - x j) : ℝ) : ℂ) ^ m =
      conj (x j) ^ m * Q.eval (x j) := by
    intro j
    have hb : ((H + Complex.normSq (z - x j) : ℝ) : ℂ) =
        A - z * conj (x j) - x j * conj z := by
      rw [Complex.ofReal_add, ← Complex.mul_conj, map_sub, hA]
      linear_combination hz' + hmc j
    rw [hQ, eval_pow, ← mul_pow, ← mul_pow, hb]
    congr 1
    simp only [eval_add, eval_mul, eval_C, eval_X, eval_pow]
    linear_combination (-A + conj z * x j) * hmc j
  have hdeg : Q.natDegree < 2 * m + 1 := by
    have h1 : Q.natDegree ≤ m * 2 := by
      rw [hQ]
      exact natDegree_pow_le.trans (Nat.mul_le_mul_left m natDegree_quadratic_le)
    omega
  have hqm : Q.coeff m = q0 := by
    rw [hQ, hq0, mid_coeff _ _ _ (neg_ne_zero.2 (mul_ne_zero ht0 hz0))]
    have e : -conj z * -(t * z) = (t : ℂ) := by linear_combination (t : ℂ) * hz'
    rw [e]
  have hmain : (t : ℂ) ^ m * ∑ j, ((H + Complex.normSq (z - x j) : ℝ) : ℂ) ^ m =
      (t : ℂ) ^ m * ((n : ℂ) * q0) := by
    calc (t : ℂ) ^ m * ∑ j, ((H + Complex.normSq (z - x j) : ℝ) : ℂ) ^ m
        = ∑ j, conj (x j) ^ m * ∑ k ∈ range (2 * m + 1), Q.coeff k * x j ^ k := by
          rw [Finset.mul_sum]
          exact Finset.sum_congr rfl fun j _ => by rw [hper j, eval_eq_sum_range' hdeg]
      _ = ∑ k ∈ range (2 * m + 1), Q.coeff k * ∑ j, x j ^ k * conj (x j) ^ m := by
          simp_rw [Finset.mul_sum]
          rw [Finset.sum_comm]
          exact Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun j _ => by ring
      _ = Q.coeff m * ∑ j, x j ^ m * conj (x j) ^ m := by
          apply Finset.sum_eq_single m
          · intro k hk hkm
            have hk' := Finset.mem_range.1 hk
            rw [hx.sum_pow_mul_conj_pow ht m k (by omega) (by omega) hkm, mul_zero]
          · intro h; exact absurd (Finset.mem_range.2 (by omega)) h
      _ = (t : ℂ) ^ m * ((n : ℂ) * q0) := by
          rw [hqm]
          simp_rw [← mul_pow, hmc]
          simp
          ring
  have hC : ((potential n H x z : ℝ) : ℂ) = (n : ℂ) * q0 := by
    have hpot : ((potential n H x z : ℝ) : ℂ) =
        ∑ j, ((H + Complex.normSq (z - x j) : ℝ) : ℂ) ^ m := by
      rw [potential, Complex.ofReal_sum, hm]
      exact Finset.sum_congr rfl fun j _ => Complex.ofReal_pow _ _
    rw [hpot]
    exact mul_left_cancel₀ (pow_ne_zero m ht0) hmain
  rw [← hC, Complex.ofReal_re]

end NR
