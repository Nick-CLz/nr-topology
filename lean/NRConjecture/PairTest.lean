module

public import NRConjecture.Monotone

@[expose] public section

/-!
# The paired Fejér test

All points of a solution have the same modulus.
-/

open Finset ComplexConjugate

namespace NR

/-- weights of the Fejér type kernel at the point `w` of the unit circle:
`∑_{k ≤ m} wt m w k * a k = a 0 + 2 ∑_{k=1}^m (1 - k/(m+1)) a k Re (w^k)` -/
noncomputable def wt (m : ℕ) (w : ℂ) (k : ℕ) : ℝ :=
  (if k = 0 then 1 else 2) * (1 - (k : ℝ) / ((m : ℝ) + 1)) * (w ^ k).re

/-- D1. -/
theorem wt_zero (m : ℕ) (w : ℂ) : wt m w 0 = 1 := by
  simp [wt]

/-- D1. -/
theorem wt_succ (m : ℕ) (w : ℂ) (k : ℕ) :
    wt m w (k + 1) = 2 * (1 - ((k : ℝ) + 1) / ((m : ℝ) + 1)) * (w ^ (k + 1)).re := by
  unfold wt
  rw [ite_eq_right (Nat.succ_ne_zero k)]
  push_cast
  ring

/-- D2. -/
theorem sum_wt_one (m : ℕ) : ∑ k ∈ range (m + 1), wt m 1 k = (m : ℝ) + 1 := by
  have hm : (m : ℝ) + 1 ≠ 0 := by positivity
  have aux : ∀ M : ℕ, ∑ k ∈ range M, 2 * (1 - ((k : ℝ) + 1) / ((m : ℝ) + 1)) =
      2 * (M : ℝ) - (M : ℝ) * ((M : ℝ) + 1) / ((m : ℝ) + 1) := by
    intro M
    induction M with
    | zero => simp
    | succ M ih =>
      rw [Finset.sum_range_succ, ih]
      push_cast
      field_simp
      ring
  have h1 : ∀ k ∈ range m, wt m 1 (k + 1) = 2 * (1 - ((k : ℝ) + 1) / ((m : ℝ) + 1)) := by
    intro k _
    rw [wt_succ, one_pow, Complex.one_re, mul_one]
  rw [Finset.sum_range_succ', wt_zero, Finset.sum_congr rfl h1, aux m]
  field_simp
  ring

/-- D3.  **Positivity of the pair kernel** (with the constant term of the case `k = 0`). -/
theorem pairK_nonneg (m : ℕ) {C D : ℝ} (hC : 2 ≤ C)
    (hD : 2 ≤ D) {w : ℂ} (hw : Complex.normSq w = 1) :
    0 ≤ ∑ k ∈ range (m + 1), wt m w k *
      ((G m k C / G m k D + G m k D / G m k C) / 2) := by
  have main : ∀ C D : ℝ, 2 ≤ D → D ≤ C → 0 ≤ ∑ k ∈ range (m + 1), wt m w k *
      ((G m k C / G m k D + G m k D / G m k C) / 2) := by
    intro C D hD hDC
    have h1 := (cone_log_sub m hD hDC).cosh_sum_nonneg (wt m w) (fun j hj => kernel_sum_nonneg m j hj hw)
    refine h1.trans_eq (Finset.sum_congr rfl fun k hk => ?_)
    have hk' : k ≤ m := by have := Finset.mem_range.1 hk; omega
    have hGC : 0 < G m k C := G_pos (by linarith) m k hk'
    have hGD : 0 < G m k D := G_pos (by linarith) m k hk'
    rw [Real.cosh_eq, neg_sub, Real.exp_sub, Real.exp_sub, Real.exp_log hGC, Real.exp_log hGD]
  rcases le_total D C with h | h
  · exact main C D hD h
  · refine (main D C hC h).trans_eq (Finset.sum_congr rfl fun k _ => ?_)
    rw [add_comm (G m k D / G m k C)]

/-! ### Part E. The defect of a pair of moduli -/

/-- E1. -/
theorem two_le_cc {H r : ℝ} (hH : 0 ≤ H) (hr : 0 < r) : 2 ≤ cc H r := by
  unfold cc
  rw [le_div_iff₀ hr]
  nlinarith [sq_nonneg (r - 1)]

/-- constant term of the pair kernel minus its value for `k = 0`, times `r^m s^m` -/
noncomputable def defect (m : ℕ) (H r s : ℝ) : ℝ :=
  ((r ^ m) ^ 2 + (s ^ m) ^ 2) / 2 - r ^ m * s ^ m *
    ((G m 0 (cc H r) / G m 0 (cc H s) + G m 0 (cc H s) / G m 0 (cc H r)) / 2)

/-- E2. -/
theorem defect_symm (m : ℕ) (H r s : ℝ) : defect m H r s = defect m H s r := by
  unfold defect
  ring

/-- E3. -/
theorem defect_self {m : ℕ} (hm : m ≠ 0) {H r : ℝ} (hH : 0 ≤ H) (hr : 0 ≤ r) :
    defect m H r r = 0 := by
  unfold defect
  rcases hr.eq_or_lt with h | h
  · rw [← h, zero_pow hm]
    ring
  · have hc := two_le_cc hH h
    have hG : 0 < G m 0 (cc H r) := G_pos (by linarith) m 0 (Nat.zero_le m)
    rw [div_self hG.ne']
    ring

/-- E4. -/
theorem defect_pos {m : ℕ} (hm : m ≠ 0) {H r s : ℝ} (hH : 0 ≤ H) (hs : 0 ≤ s) (hsr : s < r) :
    0 < defect m H r s := by
  have hr : 0 < r := hs.trans_lt hsr
  rcases hs.eq_or_lt with h | h
  · have h1 : 0 < r ^ m := pow_pos hr m
    have e : defect m H r s = (r ^ m) ^ 2 / 2 := by
      unfold defect
      rw [← h, zero_pow hm]
      ring
    rw [e]
    positivity
  · obtain ⟨p, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hm
    have hcr := two_le_cc hH hr
    have hcs := two_le_cc hH h
    have hgr : 0 < G (p + 1) 0 (cc H r) := G_pos (by linarith) _ 0 (Nat.zero_le _)
    have hgs : 0 < G (p + 1) 0 (cc H s) := G_pos (by linarith) _ 0 (Nat.zero_le _)
    have h1 : s ^ (p + 1) * G (p + 1) 0 (cc H s) < r ^ (p + 1) * G (p + 1) 0 (cc H r) := by
      refine G_scale_lt hs hsr (by linarith) (by linarith) ?_ p
      rw [mul_cc H h, mul_cc H hr]
      nlinarith
    have h2 : s ^ (p + 1) * G (p + 1) 0 (cc H r) < r ^ (p + 1) * G (p + 1) 0 (cc H s) := by
      refine G_scale_lt hs hsr (by linarith) (by linarith) ?_ p
      have e1 : r * s * (r * cc H s - s * cc H r) = (H + 1) * ((r - s) * (r + s)) := by
        have e2 := mul_cc H h
        have e3 := mul_cc H hr
        linear_combination r ^ 2 * e2 - s ^ 2 * e3
      have e4 : 0 < r * s * (r * cc H s - s * cc H r) := by
        rw [e1]
        exact mul_pos (by linarith) (mul_pos (by linarith) (by linarith))
      have e5 := (mul_pos_iff_of_pos_left (mul_pos hr h)).1 e4
      linarith
    have e : defect (p + 1) H r s =
        (r ^ (p + 1) * G (p + 1) 0 (cc H r) - s ^ (p + 1) * G (p + 1) 0 (cc H s)) *
        (r ^ (p + 1) * G (p + 1) 0 (cc H s) - s ^ (p + 1) * G (p + 1) 0 (cc H r)) /
        (2 * G (p + 1) 0 (cc H r) * G (p + 1) 0 (cc H s)) := by
      unfold defect
      field_simp
      ring
    rw [e]
    exact div_pos (mul_pos (sub_pos.2 h1) (sub_pos.2 h2)) (by positivity)

/-- E5. -/
theorem defect_nonneg {m : ℕ} (hm : m ≠ 0) {H r s : ℝ} (hH : 0 ≤ H) (hr : 0 ≤ r) (hs : 0 ≤ s) :
    0 ≤ defect m H r s := by
  rcases lt_trichotomy r s with h | h | h
  · rw [defect_symm]
    exact (defect_pos hm hH hr h).le
  · rw [h]
    exact (defect_self hm hH hs).ge
  · exact (defect_pos hm hH hs h).le

/-- E6. -/
theorem eq_of_defect_eq_zero {m : ℕ} (hm : m ≠ 0) {H r s : ℝ} (hH : 0 ≤ H) (hr : 0 ≤ r)
    (hs : 0 ≤ s) (h : defect m H r s = 0) : r = s := by
  rcases lt_trichotomy r s with h1 | h1 | h1
  · rw [defect_symm] at h
    exact absurd h (defect_pos hm hH hr h1).ne'
  · exact h1
  · exact absurd h (defect_pos hm hH hs h1).ne'

/-! ### Part F. The paired test -/

/-- F1.  The paired sum of order `k` vanishes. -/
theorem pair_sum_zero {n : ℕ} (W φ : Fin n → ℝ) (u : Fin n → ℂ) (k : ℕ)
    (hE : ∑ j, ((W j * φ j : ℝ) : ℂ) * u j ^ k = 0) :
    ∑ i, ∑ j, W i * W j * ((φ i / φ j + φ j / φ i) / 2) * ((u i * conj (u j)) ^ k).re = 0 := by
  have h1 : ∀ i, ∑ j, W j * φ j * ((u i * conj (u j)) ^ k).re = 0 := by
    intro i
    have h := congrArg (fun s : ℂ => (u i ^ k * conj s).re) hE
    simp only [map_sum, map_zero, mul_zero, Complex.zero_re, Finset.mul_sum, Complex.re_sum] at h
    refine (Finset.sum_congr rfl fun j _ => ?_).trans h
    rw [map_mul, Complex.conj_ofReal, map_pow, mul_pow, mul_left_comm, Complex.re_ofReal_mul]
  have hs : ∀ i j, ((u i * conj (u j)) ^ k).re = ((u j * conj (u i)) ^ k).re := by
    intro i j
    have h : (u i * conj (u j)) ^ k = conj ((u j * conj (u i)) ^ k) := by
      rw [map_pow, map_mul, Complex.conj_conj, mul_comm]
    rw [h, Complex.conj_re]
  have h2 : ∑ i, ∑ j, W i * W j * (φ j / φ i) * ((u i * conj (u j)) ^ k).re = 0 := by
    refine Finset.sum_eq_zero fun i _ => ?_
    have h : ∀ j ∈ (univ : Finset (Fin n)), W i * W j * (φ j / φ i) * ((u i * conj (u j)) ^ k).re
        = W i / φ i * (W j * φ j * ((u i * conj (u j)) ^ k).re) := fun j _ => by ring
    rw [Finset.sum_congr rfl h, ← Finset.mul_sum, h1 i, mul_zero]
  have h3 : ∑ i, ∑ j, W i * W j * (φ i / φ j) * ((u i * conj (u j)) ^ k).re = 0 := by
    rw [Finset.sum_comm]
    refine Eq.trans ?_ h2
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [hs j i]
    ring
  have h4 : ∀ i j, W i * W j * ((φ i / φ j + φ j / φ i) / 2) * ((u i * conj (u j)) ^ k).re =
      (1 / 2) * (W i * W j * (φ i / φ j) * ((u i * conj (u j)) ^ k).re) +
      (1 / 2) * (W i * W j * (φ j / φ i) * ((u i * conj (u j)) ^ k).re) := fun i j => by ring
  simp only [h4, Finset.sum_add_distrib, ← Finset.mul_sum, h2, h3]
  ring

/-- F2.  If the diagonal already exhausts the total, all defects vanish. -/
theorem all_pairs_zero {ι : Type*} [Fintype ι] (D P : ι → ι → ℝ) (Q : ι → ℝ)
    (hD : ∀ i j, 0 ≤ D i j) (hP : ∀ i j, 0 ≤ P i j) (hPd : ∀ i, P i i = Q i)
    (hsum : ∑ i, ∑ j, (D i j + P i j) = ∑ i, Q i) : ∀ i j, D i j = 0 := by
  have h1 : ∑ i, Q i ≤ ∑ i, ∑ j, P i j := by
    refine Finset.sum_le_sum fun i _ => ?_
    rw [← hPd i]
    exact Finset.single_le_sum (f := fun j => P i j) (fun j _ => hP i j) (Finset.mem_univ i)
  have h2 : ∑ i, ∑ j, D i j = 0 := by
    have h3 : 0 ≤ ∑ i, ∑ j, D i j :=
      Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => hD i j
    simp only [Finset.sum_add_distrib] at hsum
    linarith
  intro i j
  have h4 := (Finset.sum_eq_zero_iff_of_nonneg
    (fun i _ => Finset.sum_nonneg fun j _ => hD i j)).1 h2 i (Finset.mem_univ i)
  exact (Finset.sum_eq_zero_iff_of_nonneg (fun j _ => hD i j)).1 h4 j (Finset.mem_univ j)

/-- F3.  **Step (2).** All points have the same modulus. -/
theorem equal_norms {n m : ℕ} (hn : n = m + 1)
    (hm : m ≠ 0) {H : ℝ} (hH : 0 ≤ H) (x : Fin n → ℂ)
    (hE : ∀ k : ℕ, k < m →
      ∑ j, ((‖x j‖ ^ m * G m (k + 1) (cc H ‖x j‖) : ℝ) : ℂ) * dir (x j) ^ (k + 1) = 0) :
    ∀ i j, ‖x i‖ = ‖x j‖ := by
  -- the quotient sums and the pair kernel
  obtain ⟨Ck, hCk⟩ : ∃ Ck : ℕ → Fin n → Fin n → ℝ, ∀ k i j, Ck k i j =
      (G m k (cc H ‖x i‖) / G m k (cc H ‖x j‖) + G m k (cc H ‖x j‖) / G m k (cc H ‖x i‖)) / 2 :=
    ⟨_, fun _ _ _ => rfl⟩
  obtain ⟨P, hP⟩ : ∃ P : Fin n → Fin n → ℝ, ∀ i j, P i j = ‖x i‖ ^ m * ‖x j‖ ^ m *
      ∑ k ∈ range (m + 1), wt m (dir (x i) * conj (dir (x j))) k * Ck k i j :=
    ⟨_, fun _ _ => rfl⟩
  have hP0 : ∀ i j, 0 ≤ P i j := by
    intro i j
    rw [hP]
    rcases eq_or_ne (x i) 0 with hi | hi
    · rw [hi, norm_zero, zero_pow hm, zero_mul, zero_mul]
    rcases eq_or_ne (x j) 0 with hj | hj
    · rw [hj, norm_zero, zero_pow hm, mul_zero, zero_mul]
    refine mul_nonneg (by positivity) ?_
    have hw : Complex.normSq (dir (x i) * conj (dir (x j))) = 1 := by
      have h : ((Complex.normSq (dir (x i) * conj (dir (x j))) : ℝ) : ℂ) = 1 := by
        rw [← Complex.mul_conj, map_mul, Complex.conj_conj]
        linear_combination dir (x j) * conj (dir (x j)) * dir_mul_conj hi + dir_mul_conj hj
      exact_mod_cast h
    have h := pairK_nonneg m (two_le_cc hH (norm_pos_iff.2 hi))
      (two_le_cc hH (norm_pos_iff.2 hj)) hw
    refine h.trans_eq (Finset.sum_congr rfl fun k _ => ?_)
    rw [hCk]
  have hPd : ∀ i, P i i = ((m : ℝ) + 1) * (‖x i‖ ^ m) ^ 2 := by
    intro i
    rw [hP]
    rcases eq_or_ne (x i) 0 with hi | hi
    · rw [hi, norm_zero, zero_pow hm]
      ring
    have h : ∀ k ∈ range (m + 1),
        wt m (dir (x i) * conj (dir (x i))) k * Ck k i i = wt m 1 k := by
      intro k hk
      have hc := two_le_cc hH (norm_pos_iff.2 hi)
      have hG : 0 < G m k (cc H ‖x i‖) :=
        G_pos (by linarith) m k (by have := Finset.mem_range.1 hk; omega)
      rw [dir_mul_conj hi, hCk, div_self hG.ne']
      ring
    rw [Finset.sum_congr rfl h, sum_wt_one]
    ring
  have hpt : ∀ i j, defect m H ‖x i‖ ‖x j‖ + P i j =
      ((‖x i‖ ^ m) ^ 2 + (‖x j‖ ^ m) ^ 2) / 2 +
      ∑ k ∈ range m, 2 * (1 - ((k : ℝ) + 1) / ((m : ℝ) + 1)) *
        (‖x i‖ ^ m * ‖x j‖ ^ m * Ck (k + 1) i j *
          ((dir (x i) * conj (dir (x j))) ^ (k + 1)).re) := by
    intro i j
    have h : ∀ k ∈ range m, ‖x i‖ ^ m * ‖x j‖ ^ m *
        (wt m (dir (x i) * conj (dir (x j))) (k + 1) * Ck (k + 1) i j) =
        2 * (1 - ((k : ℝ) + 1) / ((m : ℝ) + 1)) * (‖x i‖ ^ m * ‖x j‖ ^ m * Ck (k + 1) i j *
          ((dir (x i) * conj (dir (x j))) ^ (k + 1)).re) := by
      intro k _
      rw [wt_succ]
      ring
    rw [hP, Finset.sum_range_succ', wt_zero, mul_add, Finset.mul_sum, Finset.sum_congr rfl h,
      defect, hCk 0]
    ring
  have hzero : ∑ i, ∑ j, ∑ k ∈ range m, 2 * (1 - ((k : ℝ) + 1) / ((m : ℝ) + 1)) *
      (‖x i‖ ^ m * ‖x j‖ ^ m * Ck (k + 1) i j *
        ((dir (x i) * conj (dir (x j))) ^ (k + 1)).re) = 0 := by
    rw [Finset.sum_congr rfl fun i _ => Finset.sum_comm, Finset.sum_comm]
    refine Finset.sum_eq_zero fun k hk => ?_
    simp only [← Finset.mul_sum, hCk]
    rw [pair_sum_zero (fun j => ‖x j‖ ^ m) (fun j => G m (k + 1) (cc H ‖x j‖))
      (fun j => dir (x j)) (k + 1) (hE k (Finset.mem_range.1 hk)), mul_zero]
  have hsum : ∑ i, ∑ j, (defect m H ‖x i‖ ‖x j‖ + P i j) =
      ∑ i, ((m : ℝ) + 1) * (‖x i‖ ^ m) ^ 2 := by
    simp only [hpt, Finset.sum_add_distrib, hzero, add_zero, ← Finset.sum_div, Finset.sum_const,
      Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, ← Finset.mul_sum]
    subst hn
    push_cast
    ring
  intro i j
  exact eq_of_defect_eq_zero hm hH (norm_nonneg _) (norm_nonneg _)
    (all_pairs_zero (fun i j => defect m H ‖x i‖ ‖x j‖) P _
      (fun i j => defect_nonneg hm hH (norm_nonneg _) (norm_nonneg _)) hP0 hPd hsum i j)

end NR
