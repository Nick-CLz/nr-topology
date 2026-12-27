module

public import NRConjecture.Main

@[expose] public section

/-!
# Exponents `p ≥ n` (Theorem 1.1 of the paper, second statement, for integer exponents)

The proof repeats the paired test of `PairTest.lean` with the exponent `p` in place of `m = n - 1`, but with the weights
`1 - k/n`, `k < n`.  So it uses only the Fourier coefficients of orders `1, …, n - 1` to show that all points have the same
modulus; then the power sums of orders `1, …, n - 1` vanish.  If the sum is constant and `p ≥ n`, then the coefficient of order
`n` vanishes as well, and Newton's identities give `x = 0`.
-/

open Finset ComplexConjugate

namespace NR

/-- The potential with an arbitrary integer exponent `p`. -/
noncomputable def potentialExp (n p : ℕ) (H : ℝ) (x : Fin n → ℂ) (z : ℂ) : ℝ :=
  ∑ j, (H + Complex.normSq (z - x j)) ^ p

/-- For `p = n - 1` this is the potential of the conjecture. -/
theorem exponent_potential (n : ℕ) (H : ℝ) (x : Fin n → ℂ) (z : ℂ) :
    potentialExp n (n - 1) H x z = potential n H x z := rfl

/-- `(-1)^k` times the coefficient of `e^{-ikt}` in the Fourier series of `t ↦ ∑_j (H + |e^{it} - x_j|^2)^p`, `k ≥ 1`; see
`exponent_expansion`. -/
noncomputable def exponentE {n : ℕ} (p : ℕ) (H : ℝ) (k : ℕ) (x : Fin n → ℂ) : ℂ :=
  ∑ j, ((‖x j‖ ^ p * G p k (cc H ‖x j‖) : ℝ) : ℂ) * dir (x j) ^ k

/-- **The Fourier expansion on the unit circle**, for every real `H`. -/
theorem exponent_expansion {n : ℕ} (p : ℕ) (H : ℝ) (x : Fin n → ℂ) : ∃ c₀ : ℂ, ∀ z : ℂ, z * conj z = 1 →
    ((potentialExp n p H x z : ℝ) : ℂ) = c₀ + ∑ k ∈ range p,
      ((-1) ^ (k + 1) * conj (exponentE p H (k + 1) x) * z ^ (k + 1) +
        (-1) ^ (k + 1) * exponentE p H (k + 1) x * conj z ^ (k + 1)) := by
  choose c₀ h₀ using fun j => point_expand p H (x j)
  refine ⟨∑ j, c₀ j, fun z hz => ?_⟩
  rw [potentialExp, Complex.ofReal_sum, Finset.sum_congr rfl (fun j _ => h₀ j z hz), Finset.sum_add_distrib,
    Finset.sum_comm]
  congr 1
  refine Finset.sum_congr rfl fun k _ => ?_
  simp only [exponentE, map_sum, map_mul, map_pow, Complex.conj_ofReal]
  rw [Finset.mul_sum, Finset.mul_sum, Finset.sum_mul, Finset.sum_mul, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun j _ => by ring

/-- **The Fourier system for the exponent `p`.**  The sum is constant on the unit circle if and only if its Fourier
coefficients of orders `1, …, p` vanish. -/
theorem exponent_const_iff {n : ℕ} (p : ℕ) (H : ℝ) (x : Fin n → ℂ) :
    (∃ c : ℝ, ∀ z : ℂ, Complex.normSq z = 1 → potentialExp n p H x z = c) ↔
      ∀ k : ℕ, k < p → exponentE p H (k + 1) x = 0 := by
  obtain ⟨c₀, h₀⟩ := exponent_expansion p H x
  have hsq : ∀ z : ℂ, Complex.normSq z = 1 ↔ z * conj z = 1 := fun z => by
    rw [Complex.mul_conj]
    exact ⟨fun h => by rw [h, Complex.ofReal_one], fun h => by exact_mod_cast h⟩
  constructor
  · rintro ⟨c, hc⟩ k hk
    have key := trig_coeff_eq_zero p (fun k => (-1) ^ (k + 1) * conj (exponentE p H (k + 1) x))
      (fun k => (-1) ^ (k + 1) * exponentE p H (k + 1) x) ((c : ℂ) - c₀)
      (fun z hz => by rw [← hc z ((hsq z).2 hz), h₀ z hz, add_sub_cancel_left]) k hk
    exact (mul_eq_zero.1 key).resolve_left (pow_ne_zero _ (neg_ne_zero.2 one_ne_zero))
  · intro h
    have h1 : ∀ z : ℂ, z * conj z = 1 → ((potentialExp n p H x z : ℝ) : ℂ) = c₀ := by
      intro z hz
      rw [h₀ z hz, Finset.sum_eq_zero, add_zero]
      intro k hk
      rw [h k (Finset.mem_range.1 hk), map_zero]
      ring
    refine ⟨c₀.re, fun z hz => ?_⟩
    rw [← h1 z ((hsq z).1 hz), Complex.ofReal_re]

/-- The cones decrease with the level: omit the top nodes. -/
theorem exponent_cone_mono {m p : ℕ} (hmp : m ≤ p) {φ : ℕ → ℝ} (h : Cone p φ) : Cone m φ := by
  induction p, hmp using Nat.le_induction with
  | base => exact h
  | succ p _ ih => exact ih h.restrict

/-- **Positivity of the pair kernel** for the exponent `p ≥ m` with the weights `1 - k/(m+1)`. -/
theorem exponent_pairK_nonneg {m p : ℕ} (hmp : m ≤ p) {C D : ℝ} (hC : 2 ≤ C)
    (hD : 2 ≤ D) {w : ℂ} (hw : Complex.normSq w = 1) :
    0 ≤ ∑ k ∈ range (m + 1), wt m w k *
      ((G p k C / G p k D + G p k D / G p k C) / 2) := by
  have main : ∀ C D : ℝ, 2 ≤ D → D ≤ C → 0 ≤ ∑ k ∈ range (m + 1), wt m w k *
      ((G p k C / G p k D + G p k D / G p k C) / 2) := by
    intro C D hD hDC
    have h1 := (exponent_cone_mono hmp (cone_log_sub p hD hDC)).cosh_sum_nonneg (wt m w)
      (fun j hj => kernel_sum_nonneg m j hj hw)
    refine h1.trans_eq (Finset.sum_congr rfl fun k hk => ?_)
    have hk' : k ≤ p := by have := Finset.mem_range.1 hk; omega
    have hGC : 0 < G p k C := G_pos (by linarith) p k hk'
    have hGD : 0 < G p k D := G_pos (by linarith) p k hk'
    rw [Real.cosh_eq, neg_sub, Real.exp_sub, Real.exp_sub, Real.exp_log hGC, Real.exp_log hGD]
  rcases le_total D C with h | h
  · exact main C D hD h
  · refine (main D C hC h).trans_eq (Finset.sum_congr rfl fun k _ => ?_)
    rw [add_comm (G p k D / G p k C)]

/-- **All points have the same modulus**, for every exponent `p ≥ n - 1`, if the Fourier coefficients of orders
`1, …, n - 1` vanish. -/
theorem exponent_equal_norms {n m p : ℕ} (hn : n = m + 1) (hmp : m ≤ p)
    (hp : p ≠ 0) {H : ℝ} (hH : 0 ≤ H) (x : Fin n → ℂ)
    (hE : ∀ k : ℕ, k < m → exponentE p H (k + 1) x = 0) : ∀ i j, ‖x i‖ = ‖x j‖ := by
  -- the quotient sums and the pair kernel
  obtain ⟨Ck, hCk⟩ : ∃ Ck : ℕ → Fin n → Fin n → ℝ, ∀ k i j, Ck k i j =
      (G p k (cc H ‖x i‖) / G p k (cc H ‖x j‖) + G p k (cc H ‖x j‖) / G p k (cc H ‖x i‖)) / 2 :=
    ⟨_, fun _ _ _ => rfl⟩
  obtain ⟨P, hP⟩ : ∃ P : Fin n → Fin n → ℝ, ∀ i j, P i j = ‖x i‖ ^ p * ‖x j‖ ^ p *
      ∑ k ∈ range (m + 1), wt m (dir (x i) * conj (dir (x j))) k * Ck k i j :=
    ⟨_, fun _ _ => rfl⟩
  have hP0 : ∀ i j, 0 ≤ P i j := by
    intro i j
    rw [hP]
    rcases eq_or_ne (x i) 0 with hi | hi
    · rw [hi, norm_zero, zero_pow hp, zero_mul, zero_mul]
    rcases eq_or_ne (x j) 0 with hj | hj
    · rw [hj, norm_zero, zero_pow hp, mul_zero, zero_mul]
    refine mul_nonneg (by positivity) ?_
    have hw : Complex.normSq (dir (x i) * conj (dir (x j))) = 1 := by
      have h : ((Complex.normSq (dir (x i) * conj (dir (x j))) : ℝ) : ℂ) = 1 := by
        rw [← Complex.mul_conj, map_mul, Complex.conj_conj]
        linear_combination dir (x j) * conj (dir (x j)) * dir_mul_conj hi + dir_mul_conj hj
      exact_mod_cast h
    have h := exponent_pairK_nonneg hmp (two_le_cc hH (norm_pos_iff.2 hi))
      (two_le_cc hH (norm_pos_iff.2 hj)) hw
    refine h.trans_eq (Finset.sum_congr rfl fun k _ => ?_)
    rw [hCk]
  have hPd : ∀ i, P i i = ((m : ℝ) + 1) * (‖x i‖ ^ p) ^ 2 := by
    intro i
    rw [hP]
    rcases eq_or_ne (x i) 0 with hi | hi
    · rw [hi, norm_zero, zero_pow hp]
      ring
    have h : ∀ k ∈ range (m + 1),
        wt m (dir (x i) * conj (dir (x i))) k * Ck k i i = wt m 1 k := by
      intro k hk
      have hc := two_le_cc hH (norm_pos_iff.2 hi)
      have hG : 0 < G p k (cc H ‖x i‖) :=
        G_pos (by linarith) p k (by have := Finset.mem_range.1 hk; omega)
      rw [dir_mul_conj hi, hCk, div_self hG.ne']
      ring
    rw [Finset.sum_congr rfl h, sum_wt_one]
    ring
  have hpt : ∀ i j, defect p H ‖x i‖ ‖x j‖ + P i j =
      ((‖x i‖ ^ p) ^ 2 + (‖x j‖ ^ p) ^ 2) / 2 +
      ∑ k ∈ range m, 2 * (1 - ((k : ℝ) + 1) / ((m : ℝ) + 1)) *
        (‖x i‖ ^ p * ‖x j‖ ^ p * Ck (k + 1) i j *
          ((dir (x i) * conj (dir (x j))) ^ (k + 1)).re) := by
    intro i j
    have h : ∀ k ∈ range m, ‖x i‖ ^ p * ‖x j‖ ^ p *
        (wt m (dir (x i) * conj (dir (x j))) (k + 1) * Ck (k + 1) i j) =
        2 * (1 - ((k : ℝ) + 1) / ((m : ℝ) + 1)) * (‖x i‖ ^ p * ‖x j‖ ^ p * Ck (k + 1) i j *
          ((dir (x i) * conj (dir (x j))) ^ (k + 1)).re) := by
      intro k _
      rw [wt_succ]
      ring
    rw [hP, Finset.sum_range_succ', wt_zero, mul_add, Finset.mul_sum, Finset.sum_congr rfl h,
      defect, hCk 0]
    ring
  have hzero : ∑ i, ∑ j, ∑ k ∈ range m, 2 * (1 - ((k : ℝ) + 1) / ((m : ℝ) + 1)) *
      (‖x i‖ ^ p * ‖x j‖ ^ p * Ck (k + 1) i j *
        ((dir (x i) * conj (dir (x j))) ^ (k + 1)).re) = 0 := by
    rw [Finset.sum_congr rfl fun i _ => Finset.sum_comm, Finset.sum_comm]
    refine Finset.sum_eq_zero fun k hk => ?_
    simp only [← Finset.mul_sum, hCk]
    rw [pair_sum_zero (fun j => ‖x j‖ ^ p) (fun j => G p (k + 1) (cc H ‖x j‖))
      (fun j => dir (x j)) (k + 1) (hE k (Finset.mem_range.1 hk)), mul_zero]
  have hsum : ∑ i, ∑ j, (defect p H ‖x i‖ ‖x j‖ + P i j) =
      ∑ i, ((m : ℝ) + 1) * (‖x i‖ ^ p) ^ 2 := by
    simp only [hpt, Finset.sum_add_distrib, hzero, add_zero, ← Finset.sum_div, Finset.sum_const,
      Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, ← Finset.mul_sum]
    subst hn
    push_cast
    ring
  intro i j
  exact eq_of_defect_eq_zero hp hH (norm_nonneg _) (norm_nonneg _)
    (all_pairs_zero (fun i j => defect p H ‖x i‖ ‖x j‖) P _
      (fun i j => defect_nonneg hp hH (norm_nonneg _) (norm_nonneg _)) hP0 hPd hsum i j)

/-- If all points have the same positive modulus, then the Fourier coefficient of order `k ≤ p` is a nonzero multiple of the
power sum of order `k`. -/
theorem exponent_psum_eq_zero {n p : ℕ} {H : ℝ} (hH : 0 ≤ H) {x : Fin n → ℂ} (hr : ∀ i j, ‖x i‖ = ‖x j‖)
    {k : ℕ} (hk0 : 0 < k) (hkp : k ≤ p) (h1 : exponentE p H k x = 0) : ∑ j, x j ^ k = 0 := by
  by_cases hx : ∀ j, x j = 0
  · exact Finset.sum_eq_zero fun j _ => by rw [hx j, zero_pow hk0.ne']
  push Not at hx
  obtain ⟨i, hi⟩ := hx
  have hri : 0 < ‖x i‖ := norm_pos_iff.2 hi
  have hG : 0 < G p k (cc H ‖x i‖) := by
    have hc := two_le_cc hH hri
    exact G_pos (by linarith) p k hkp
  have h2 : ∀ j ∈ (univ : Finset (Fin n)),
      ((‖x j‖ ^ p * G p k (cc H ‖x j‖) : ℝ) : ℂ) * dir (x j) ^ k =
      ((‖x i‖ ^ p * G p k (cc H ‖x i‖) : ℝ) : ℂ) * dir (x j) ^ k :=
    fun j _ => by rw [hr j i]
  rw [exponentE, Finset.sum_congr rfl h2, ← Finset.mul_sum] at h1
  have h3 : ((‖x i‖ ^ p * G p k (cc H ‖x i‖) : ℝ) : ℂ) ≠ 0 :=
    Complex.ofReal_ne_zero.2 (by positivity)
  have h4 := (mul_eq_zero.1 h1).resolve_left h3
  have h5 : ∀ j ∈ (univ : Finset (Fin n)), x j ^ k = (‖x i‖ : ℂ) ^ k * dir (x j) ^ k := by
    intro j _
    rw [← mul_pow, ← hr j i, norm_mul_dir]
  rw [Finset.sum_congr rfl h5, ← Finset.mul_sum, h4, mul_zero]

/-- **The Fourier coefficients of orders `1, …, n - 1` suffice** (Theorem 7.4 of the paper for integer exponents `p ≥ n - 1`
and `H ≥ 0`): for `x ≠ 0` they vanish if and only if `x` is a regular `n`-gon. -/
theorem exponent_isRegularPolygon_iff {n p : ℕ} (hn : 2 ≤ n) (hp : n - 1 ≤ p) {H : ℝ} (hH : 0 ≤ H) {x : Fin n → ℂ}
    (hx : x ≠ 0) : (∀ k : ℕ, 0 < k → k < n → exponentE p H k x = 0) ↔ IsRegularPolygon x := by
  constructor
  · intro hE
    have hr := exponent_equal_norms (m := n - 1) (by omega) hp (by omega) hH x
      (fun k hk => hE (k + 1) (by omega) (by omega))
    have h : ∀ k, 0 < k → k < n → ∑ j, x j ^ k = 0 := fun k hk0 hkn =>
      exponent_psum_eq_zero hH hr hk0 (by omega) (hE k hk0 hkn)
    exact isRegularPolygon_of_psum_eq_zero hn x
      (injective_of_psum_eq_zero (by omega) x (Function.ne_iff.1 hx) h) h
  · intro hreg k hk0 hkn
    obtain ⟨-, a, -, hxa⟩ := id hreg
    have hr : ∀ i j, ‖x i‖ = ‖x j‖ := fun i j =>
      (pow_left_inj₀ (norm_nonneg _) (norm_nonneg _) (by omega : n ≠ 0)).1
        (by rw [← norm_pow, ← norm_pow, hxa, hxa])
    have i₀ : Fin n := ⟨0, by omega⟩
    have h1 : ∀ j ∈ (univ : Finset (Fin n)), ((‖x j‖ ^ p * G p k (cc H ‖x j‖) : ℝ) : ℂ) * dir (x j) ^ k =
        ((‖x i₀‖ ^ p * G p k (cc H ‖x i₀‖) : ℝ) : ℂ) * ((‖x i₀‖ : ℂ)⁻¹ ^ k * x j ^ k) := by
      intro j _
      rw [hr j i₀, dir, hr j i₀, div_eq_inv_mul, mul_pow]
    rw [exponentE, Finset.sum_congr rfl h1, ← Finset.mul_sum, ← Finset.mul_sum, hreg.psum_eq_zero hk0 hkn, mul_zero,
      mul_zero]

open Polynomial in
/-- `n ≥ 1` complex numbers whose power sums of orders `1, …, n` vanish are all `0`. -/
theorem exponent_eq_zero_of_psum {n : ℕ} (hn : 0 < n) {x : Fin n → ℂ}
    (h : ∀ k, 0 < k → k ≤ n → ∑ j, x j ^ k = 0) : x = 0 := by
  obtain ⟨a, ha⟩ := prod_X_sub_C_of_psum_eq_zero hn x fun k hk0 hkn => h k hk0 hkn.le
  have hroot : ∀ j, x j ^ n = a := by
    intro j
    have h1 := congrArg (Polynomial.eval (x j)) ha
    rw [Polynomial.eval_prod, Finset.prod_eq_zero (Finset.mem_univ j) (by simp)] at h1
    simp only [Polynomial.eval_sub, Polynomial.eval_pow, Polynomial.eval_X, Polynomial.eval_C] at h1
    exact sub_eq_zero.1 h1.symm
  have h2 := h n hn le_rfl
  rw [Finset.sum_congr rfl fun j _ => hroot j, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
    nsmul_eq_mul] at h2
  have ha0 : a = 0 := (mul_eq_zero.1 h2).resolve_left (Nat.cast_ne_zero.2 hn.ne')
  funext j
  exact pow_eq_zero_iff hn.ne' |>.1 ((hroot j).trans ha0)

/-- For an integer `p ≥ n`, `H ≥ 0` and `x ≠ 0` the sum `∑_j (H + |z - x_j|^2)^p` is not constant on the unit circle. -/
theorem not_const_of_exponent_ge {n p : ℕ} (hn : 1 ≤ n) (hp : n ≤ p) {H : ℝ} (hH : 0 ≤ H) {x : Fin n → ℂ} (hx : x ≠ 0) :
    ¬ ∃ c : ℝ, ∀ z : ℂ, Complex.normSq z = 1 → potentialExp n p H x z = c := by
  intro hc
  have hE := (exponent_const_iff p H x).1 hc
  have hr := exponent_equal_norms (m := n - 1) (by omega) (by omega) (by omega) hH x
    (fun k hk => hE k (by omega))
  refine hx (exponent_eq_zero_of_psum hn fun k hk0 hkn => ?_)
  obtain ⟨l, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hk0.ne'
  exact exponent_psum_eq_zero hH hr hk0 (by omega) (hE l (by omega))

end NR
