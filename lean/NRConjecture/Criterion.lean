module

public import NRConjecture.Main

@[expose] public section

/-!
# The paired Fejér test (Proposition 3.1 of the paper) with the refinement of Lemma 8.6
-/

open Finset ComplexConjugate

namespace NR

/-- The Fejér kernel `F_n(θ) = 1 + 2 ∑_{k=1}^{n-1} (1 - k/n) cos (k θ)`. -/
noncomputable def fejer (n : ℕ) (θ : ℝ) : ℝ :=
  1 + 2 * ∑ k ∈ Icc 1 (n - 1), (1 - (k : ℝ) / n) * Real.cos (k * θ)

/-- The pair kernel `V` of Proposition 3.1 of the paper: `(w(r)/w(s) + w(s)/w(r))/2 + 2 ∑_k c_k cosh(L_k) cos(kθ)`, `c_k = 1 - k/n`, where
`exp L_k` is the quotient of `f_k/w` at `r` and at `s`. -/
noncomputable def pairV (n : ℕ) (w : ℝ → ℝ) (f : ℕ → ℝ → ℝ) (r s θ : ℝ) : ℝ :=
  (w r / w s + w s / w r) / 2 + 2 * ∑ k ∈ Icc 1 (n - 1), (1 - (k : ℝ) / n) *
    Real.cosh (Real.log ((f k r / w r) / (f k s / w s))) * Real.cos (k * θ)

/-- The refined pair kernel `V*` of Lemma 8.6. -/
noncomputable def pairVstar (n : ℕ) (w : ℝ → ℝ) (f u : ℕ → ℝ → ℝ) (r s θ : ℝ) : ℝ :=
  pairV n w f r s θ + ∑ k ∈ Icc 1 (n - 1), (1 - (k : ℝ) / n) *
    (f k r * f k s / (w r * w s)) * (u k r - u k s) ^ 2 * Real.cos (k * θ)

/-- A sum over `1 ≤ k ≤ m` written with `range`. -/
theorem criterion_sum_Icc (m : ℕ) (f : ℕ → ℝ) : ∑ k ∈ Icc 1 m, f k = ∑ k ∈ range m, f (k + 1) := by
  refine Finset.sum_nbij' (fun k => k - 1) (fun k => k + 1) ?_ ?_ ?_ ?_ ?_
  · intro k hk; simp only [mem_Icc, mem_range] at *; omega
  · intro k hk; simp only [mem_Icc, mem_range] at *; omega
  · intro k hk; simp only [mem_Icc] at *; omega
  · intro k hk; simp only [mem_range] at *; omega
  · intro k hk; simp only [mem_Icc] at hk; rw [Nat.sub_add_cancel hk.1]

/-- The Fejér kernel is nonnegative. -/
theorem fejer_nonneg {n : ℕ} (hn : 1 ≤ n) (θ : ℝ) : 0 ≤ fejer n θ := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have hw : Complex.normSq (Complex.exp (θ * Complex.I)) = 1 := by
    rw [Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow]
  have h := (Cone.const m zero_le_one).sum_nonneg (wt m (Complex.exp (θ * Complex.I)))
    (fun j hj => kernel_sum_nonneg m j hj hw)
  have hre : ∀ k : ℕ, (Complex.exp (θ * Complex.I) ^ k).re = Real.cos (k * θ) := by
    intro k
    rw [← Complex.exp_natCast_mul, show (k : ℂ) * (θ * Complex.I) = ((k * θ : ℝ) : ℂ) * Complex.I by push_cast; ring,
      Complex.exp_ofReal_mul_I_re]
  refine h.trans_eq ?_
  rw [Finset.sum_range_succ', wt_zero, fejer, Nat.add_sub_cancel, criterion_sum_Icc, Finset.mul_sum, mul_one, add_comm]
  congr 1
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [wt_succ, hre]
  push_cast
  ring

/-- `F_n(0) = n`. -/
theorem fejer_zero {n : ℕ} (hn : 1 ≤ n) : fejer n 0 = n := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have h := sum_wt_one m
  rw [Finset.sum_range_succ', wt_zero] at h
  rw [Nat.cast_add_one, fejer, Nat.add_sub_cancel, criterion_sum_Icc, Finset.mul_sum, add_comm]
  refine Eq.trans ?_ h
  congr 1
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [wt_succ, one_pow, Complex.one_re, mul_zero, Real.cos_zero]
  push_cast
  ring

/-- For `r = s` both kernels are the Fejér kernel. -/
theorem pairVstar_self {n : ℕ} {w : ℝ → ℝ} {f u : ℕ → ℝ → ℝ} {r : ℝ} (hw : 0 < w r)
    (hf : ∀ k, 1 ≤ k → k ≤ n - 1 → 0 < f k r) (θ : ℝ) : pairVstar n w f u r r θ = fejer n θ := by
  unfold pairVstar pairV fejer
  have h1 : ∑ k ∈ Icc 1 (n - 1), (1 - (k : ℝ) / n) * (f k r * f k r / (w r * w r)) * (u k r - u k r) ^ 2 *
      Real.cos (k * θ) = 0 := Finset.sum_eq_zero fun k _ => by simp
  rw [h1, div_self hw.ne', add_zero]
  congr 1
  · norm_num
  · congr 1
    refine Finset.sum_congr rfl fun k hk => ?_
    have hk' := Finset.mem_Icc.1 hk
    have : f k r / w r ≠ 0 := (div_pos (hf k hk'.1 hk'.2) hw).ne'
    rw [div_self this, Real.log_one, Real.cosh_zero, mul_one]

/-- The sum over all pairs of `f_i f_j (u_i - u_j)^2 Re ((z_i conj z_j)^k)` is `-2 |∑ f_i u_i z_i^k|^2 ≤ 0` if
`∑ f_i z_i^k = 0`. -/
theorem criterion_square_sum {ι : Type*} [Fintype ι] (φ U : ι → ℝ) (z : ι → ℂ)
    (hz : ∑ i, (φ i : ℂ) * z i = 0) :
    ∑ i, ∑ j, φ i * φ j * (U i - U j) ^ 2 * (z i * conj (z j)).re ≤ 0 := by
  have key : ∀ a b : ι → ℝ, ∑ i, ∑ j, a i * b j * (z i * conj (z j)).re =
      ((∑ i, (a i : ℂ) * z i) * conj (∑ j, (b j : ℂ) * z j)).re := by
    intro a b
    rw [map_sum, sum_mul_sum, Complex.re_sum]
    refine sum_congr rfl fun i _ => ?_
    rw [Complex.re_sum]
    refine sum_congr rfl fun j _ => ?_
    rw [map_mul, Complex.conj_ofReal]
    have : (a i : ℂ) * z i * ((b j : ℂ) * conj (z j)) = ((a i * b j : ℝ) : ℂ) * (z i * conj (z j)) := by
      push_cast; ring
    rw [this, Complex.re_ofReal_mul]
  have h3 := key (fun i => φ i * U i ^ 2) φ
  have h4 := key φ (fun i => φ i * U i ^ 2)
  have h5 := key (fun i => φ i * U i) (fun i => φ i * U i)
  rw [hz] at h3 h4
  rw [Complex.mul_conj, Complex.ofReal_re] at h5
  simp only [zero_mul, map_zero, mul_zero, Complex.zero_re] at h3 h4
  have h6 := Complex.normSq_nonneg (∑ i, ((φ i * U i : ℝ) : ℂ) * z i)
  have e : ∑ i, ∑ j, φ i * φ j * (U i - U j) ^ 2 * (z i * conj (z j)).re =
      (∑ i, ∑ j, φ i * U i ^ 2 * φ j * (z i * conj (z j)).re)
      + (∑ i, ∑ j, φ i * (φ j * U j ^ 2) * (z i * conj (z j)).re)
      - 2 * ∑ i, ∑ j, φ i * U i * (φ j * U j) * (z i * conj (z j)).re := by
    simp only [mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
    refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
    ring
  rw [e, h3, h4, h5]
  linarith

/-- The sum over all pairs of `(W_j² φ_i/φ_j + W_i² φ_j/φ_i) Re (z_i conj z_j)` vanishes if `∑ φ_i z_i = 0`. -/
theorem criterion_quot_sum {ι : Type*} [Fintype ι] (W φ : ι → ℝ) (z : ι → ℂ)
    (hz : ∑ i, (φ i : ℂ) * z i = 0) :
    ∑ i, ∑ j, (W j ^ 2 * (φ i / φ j) + W i ^ 2 * (φ j / φ i)) * (z i * conj (z j)).re = 0 := by
  have h1 : ∀ j, ∑ i, φ i * (z i * conj (z j)).re = 0 := by
    intro j
    have h := congrArg (fun s : ℂ => (s * conj (z j)).re) hz
    simp only [zero_mul, Complex.zero_re, Finset.sum_mul, Complex.re_sum] at h
    refine (Finset.sum_congr rfl fun i _ => ?_).trans h
    rw [mul_assoc, Complex.re_ofReal_mul]
  have h2 : ∑ i, ∑ j, W j ^ 2 * (φ i / φ j) * (z i * conj (z j)).re = 0 := by
    rw [Finset.sum_comm]
    refine Finset.sum_eq_zero fun j _ => ?_
    have h : ∀ i ∈ (univ : Finset ι), W j ^ 2 * (φ i / φ j) * (z i * conj (z j)).re =
        W j ^ 2 / φ j * (φ i * (z i * conj (z j)).re) := fun i _ => by ring
    rw [Finset.sum_congr rfl h, ← Finset.mul_sum, h1 j, mul_zero]
  have hs : ∀ i j, (z i * conj (z j)).re = (z j * conj (z i)).re := by
    intro i j
    have h : z i * conj (z j) = conj (z j * conj (z i)) := by
      rw [map_mul, Complex.conj_conj, mul_comm]
    rw [h, Complex.conj_re]
  have h3 : ∑ i, ∑ j, W i ^ 2 * (φ j / φ i) * (z i * conj (z j)).re = 0 := by
    rw [Finset.sum_comm]
    refine Eq.trans ?_ h2
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by rw [hs j i]
  simp only [add_mul, Finset.sum_add_distrib, h2, h3, add_zero]

/-- `w(r) w(s) V*(r, s, θ)` without hyperbolic functions. -/
theorem mul_pairVstar {n : ℕ} {w : ℝ → ℝ} {f u : ℕ → ℝ → ℝ} {r s : ℝ} (hr : 0 < w r) (hs : 0 < w s)
    (hfr : ∀ k, 1 ≤ k → k ≤ n - 1 → 0 < f k r) (hfs : ∀ k, 1 ≤ k → k ≤ n - 1 → 0 < f k s) (θ : ℝ) :
    w r * w s * pairVstar n w f u r s θ = (w r ^ 2 + w s ^ 2) / 2 + ∑ k ∈ Icc 1 (n - 1), (1 - (k : ℝ) / n) *
      ((w s ^ 2 * (f k r / f k s) + w r ^ 2 * (f k s / f k r)) * Real.cos (k * θ) +
        f k r * f k s * (u k r - u k s) ^ 2 * Real.cos (k * θ)) := by
  unfold pairVstar pairV
  have h0 : w r * w s * ((w r / w s + w s / w r) / 2) = (w r ^ 2 + w s ^ 2) / 2 := by
    field_simp
  rw [mul_add, mul_add, h0, Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, add_assoc, ← Finset.sum_add_distrib]
  congr 1
  refine Finset.sum_congr rfl fun k hk => ?_
  have hk' := Finset.mem_Icc.1 hk
  have h1 := hfr k hk'.1 hk'.2
  have h2 := hfs k hk'.1 hk'.2
  have h3 : 0 < f k r / w r / (f k s / w s) := by positivity
  rw [Real.cosh_eq, Real.exp_neg, Real.exp_log h3]
  field_simp

/-- **Proposition 3.1 with the refinement of Lemma 8.6.**  `A` is a set of positive radii; the coordinates of `x` have
moduli in `A ∪ {0}`.  If `V* > 0` for any two different radii in `A`, then the only solutions `x ≠ 0` are the regular
`n`-gons.  The functions `u` are arbitrary. -/
theorem regular_of_refined_pair_test {n : ℕ} (hn : 2 ≤ n) {A : Set ℝ} (_hA : ∀ r ∈ A, 0 < r) (w : ℝ → ℝ)
    (f u : ℕ → ℝ → ℝ) (hw : ∀ r ∈ A, 0 < w r)
    (hf : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ r ∈ A, 0 < f k r) (hf0 : ∀ k, 1 ≤ k → k ≤ n - 1 → f k 0 = 0)
    (hV : ∀ r ∈ A, ∀ s ∈ A, r ≠ s → ∀ θ : ℝ, 0 < pairVstar n w f u r s θ)
    {x : Fin n → ℂ} (hx : x ≠ 0) (hxA : ∀ j, x j = 0 ∨ ‖x j‖ ∈ A)
    (hE : ∀ k, 1 ≤ k → k ≤ n - 1 → ∑ j, ((f k ‖x j‖ : ℝ) : ℂ) * dir (x j) ^ k = 0) :
    IsRegularPolygon x := by
  classical
  have hn1 : 1 ≤ n := by omega
  -- moduli, weights and values; all are `0` for a point `0`
  obtain ⟨e, he⟩ : ∃ e : Fin n → ℝ, ∀ j, e j = if x j = 0 then 0 else 1 := ⟨_, fun _ => rfl⟩
  obtain ⟨W, hW⟩ : ∃ W : Fin n → ℝ, ∀ j, W j = if x j = 0 then 0 else w ‖x j‖ := ⟨_, fun _ => rfl⟩
  have hA' : ∀ j, x j ≠ 0 → ‖x j‖ ∈ A := fun j hj => (hxA j).resolve_left hj
  have hW0 : ∀ j, x j ≠ 0 → 0 < W j := fun j hj => by rw [hW, ite_eq_right hj]; exact hw _ (hA' j hj)
  obtain ⟨P, hP⟩ : ∃ P : Fin n → Fin n → ℝ, ∀ i j, P i j = (W i ^ 2 * e j + W j ^ 2 * e i) / 2 +
      ∑ k ∈ Icc 1 (n - 1), (1 - (k : ℝ) / n) *
        ((W j ^ 2 * (f k ‖x i‖ / f k ‖x j‖) + W i ^ 2 * (f k ‖x j‖ / f k ‖x i‖)) *
            (dir (x i) ^ k * conj (dir (x j) ^ k)).re +
          f k ‖x i‖ * f k ‖x j‖ * (u k ‖x i‖ - u k ‖x j‖) ^ 2 * (dir (x i) ^ k * conj (dir (x j) ^ k)).re) :=
    ⟨_, fun _ _ => rfl⟩
  -- the value of `P i j`
  have hP1 : ∀ i j, x i ≠ 0 → x j ≠ 0 → ∃ θ : ℝ, P i j = W i * W j * pairVstar n w f u ‖x i‖ ‖x j‖ θ ∧
      (i = j → θ = 0) := by
    intro i j hi hj
    have hw1 : Complex.normSq (dir (x i) * conj (dir (x j))) = 1 := by
      have h : ((Complex.normSq (dir (x i) * conj (dir (x j))) : ℝ) : ℂ) = 1 := by
        rw [← Complex.mul_conj, map_mul, Complex.conj_conj]
        linear_combination dir (x j) * conj (dir (x j)) * dir_mul_conj hi + dir_mul_conj hj
      exact_mod_cast h
    obtain ⟨θ, hθ, hθ0⟩ : ∃ θ : ℝ, (∀ k : ℕ, ((dir (x i) * conj (dir (x j))) ^ k).re = Real.cos (k * θ)) ∧
        (i = j → θ = 0) := by
      by_cases hij : i = j
      · refine ⟨0, fun k => ?_, fun _ => rfl⟩
        rw [hij, dir_mul_conj hj, one_pow, Complex.one_re, mul_zero, Real.cos_zero]
      · obtain ⟨θ, hθ⟩ := exists_angle hw1
        exact ⟨θ, fun k => (hθ k).1, fun h => absurd h hij⟩
    refine ⟨θ, ?_, hθ0⟩
    have h1 : W i = w ‖x i‖ := by rw [hW, ite_eq_right hi]
    have h2 : W j = w ‖x j‖ := by rw [hW, ite_eq_right hj]
    have h3 : e i = 1 := by rw [he, ite_eq_right hi]
    have h4 : e j = 1 := by rw [he, ite_eq_right hj]
    rw [hP, h1, h2, h3, h4, mul_pairVstar (hw _ (hA' i hi)) (hw _ (hA' j hj))
      (fun k h1 h2 => hf k h1 h2 _ (hA' i hi)) (fun k h1 h2 => hf k h1 h2 _ (hA' j hj)), mul_one, mul_one]
    congr 1
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [← hθ k, mul_pow, map_pow]
  have hP2 : ∀ i j, x i = 0 ∨ x j = 0 → P i j = 0 := by
    intro i j hij
    rw [hP]
    rcases hij with h | h
    · have h1 : W i = 0 := by rw [hW, ite_eq_left h]
      have h2 : e i = 0 := by rw [he, ite_eq_left h]
      rw [h1, h2, Finset.sum_eq_zero]
      · ring
      · intro k hk
        have hk' := Finset.mem_Icc.1 hk
        rw [h, norm_zero, hf0 k hk'.1 hk'.2]
        ring
    · have h1 : W j = 0 := by rw [hW, ite_eq_left h]
      have h2 : e j = 0 := by rw [he, ite_eq_left h]
      rw [h1, h2, Finset.sum_eq_zero]
      · ring
      · intro k hk
        have hk' := Finset.mem_Icc.1 hk
        rw [h, norm_zero, hf0 k hk'.1 hk'.2]
        ring
  have hP3 : ∀ i, P i i = n * W i ^ 2 := by
    intro i
    by_cases hi : x i = 0
    · rw [hP2 i i (Or.inl hi), hW, ite_eq_left hi]; ring
    · obtain ⟨θ, h1, h2⟩ := hP1 i i hi hi
      rw [h1, h2 rfl, pairVstar_self (hw _ (hA' i hi)) (fun k h1 h2 => hf k h1 h2 _ (hA' i hi)), fejer_zero hn1]
      ring
  have hP4 : ∀ i j, 0 ≤ P i j ∧ (x i ≠ 0 → x j ≠ 0 → P i j = 0 → ‖x i‖ = ‖x j‖) := by
    intro i j
    by_cases hi : x i = 0
    · exact ⟨(hP2 i j (Or.inl hi)).ge, fun h => absurd hi h⟩
    by_cases hj : x j = 0
    · exact ⟨(hP2 i j (Or.inr hj)).ge, fun _ h => absurd hj h⟩
    obtain ⟨θ, h1, -⟩ := hP1 i j hi hj
    have h3 := mul_pos (hW0 i hi) (hW0 j hj)
    by_cases hr : ‖x i‖ = ‖x j‖
    · refine ⟨?_, fun _ _ _ => hr⟩
      rw [h1, hr, pairVstar_self (hw _ (hA' j hj)) (fun k h1 h2 => hf k h1 h2 _ (hA' j hj))]
      exact mul_nonneg h3.le (fejer_nonneg hn1 θ)
    · have h4 := mul_pos h3 (hV _ (hA' i hi) _ (hA' j hj) hr θ)
      rw [← h1] at h4
      exact ⟨h4.le, fun _ _ h => absurd h h4.ne'⟩
  -- the sum over all pairs
  have hck : ∀ k ∈ Icc 1 (n - 1), 0 ≤ 1 - (k : ℝ) / n := by
    intro k hk
    have hk' := Finset.mem_Icc.1 hk
    have h1 : (0 : ℝ) < n := by exact_mod_cast hn1
    have h2 : (k : ℝ) ≤ n := by exact_mod_cast (by omega : k ≤ n)
    rw [sub_nonneg, div_le_one h1]
    exact h2
  have hsum : ∑ i, ∑ j, P i j ≤ (∑ j, e j) * ∑ i, W i ^ 2 := by
    have h1 : ∑ i, ∑ j, (W i ^ 2 * e j + W j ^ 2 * e i) / 2 = (∑ j, e j) * ∑ i, W i ^ 2 := by
      have h2 : ∑ i, ∑ j, W i ^ 2 * e j = (∑ j, e j) * ∑ i, W i ^ 2 := by
        rw [mul_comm, Finset.sum_mul_sum]
      have h3 : ∑ i, ∑ j, W j ^ 2 * e i = (∑ j, e j) * ∑ i, W i ^ 2 := by
        rw [Finset.sum_mul_sum]
        exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => mul_comm _ _
      simp only [← Finset.sum_div, Finset.sum_add_distrib, h2, h3]
      ring
    have h4 : ∑ i, ∑ j, ∑ k ∈ Icc 1 (n - 1), (1 - (k : ℝ) / n) *
        ((W j ^ 2 * (f k ‖x i‖ / f k ‖x j‖) + W i ^ 2 * (f k ‖x j‖ / f k ‖x i‖)) *
            (dir (x i) ^ k * conj (dir (x j) ^ k)).re +
          f k ‖x i‖ * f k ‖x j‖ * (u k ‖x i‖ - u k ‖x j‖) ^ 2 * (dir (x i) ^ k * conj (dir (x j) ^ k)).re) ≤ 0 := by
      rw [Finset.sum_congr rfl fun i _ => Finset.sum_comm, Finset.sum_comm]
      refine Finset.sum_nonpos fun k hk => ?_
      have hk' := Finset.mem_Icc.1 hk
      simp only [← Finset.mul_sum, Finset.sum_add_distrib]
      refine mul_nonpos_of_nonneg_of_nonpos (hck k hk) ?_
      rw [criterion_quot_sum W (fun j => f k ‖x j‖) (fun j => dir (x j) ^ k) (hE k hk'.1 hk'.2), zero_add]
      exact criterion_square_sum (fun j => f k ‖x j‖) (fun j => u k ‖x j‖) (fun j => dir (x j) ^ k)
        (hE k hk'.1 hk'.2)
    simp only [hP, Finset.sum_add_distrib] at h1 h4 ⊢
    linarith
  have hWpos : 0 < ∑ i, W i ^ 2 := by
    obtain ⟨j, hj⟩ := Function.ne_iff.1 hx
    exact Finset.sum_pos' (fun i _ => sq_nonneg _) ⟨j, Finset.mem_univ j, pow_pos (hW0 j hj) 2⟩
  have he1 : ∀ j, e j ≤ 1 := fun j => by rw [he]; split_ifs <;> norm_num
  have hen : ∑ j, e j ≤ n := by
    refine (Finset.sum_le_sum fun j _ => he1 j).trans_eq ?_
    simp
  -- the diagonal exhausts the sum
  have hdiag : ∀ i, P i i ≤ ∑ j, P i j := fun i =>
    Finset.single_le_sum (f := fun j => P i j) (fun j _ => (hP4 i j).1) (Finset.mem_univ i)
  have hD : ∑ i, P i i = n * ∑ i, W i ^ 2 := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => hP3 i
  have hD2 := Finset.sum_le_sum fun i (_ : i ∈ (univ : Finset (Fin n))) => hdiag i
  have hen' : (n : ℝ) ≤ ∑ j, e j := by
    by_contra hcon
    push Not at hcon
    have := mul_lt_mul_of_pos_right hcon hWpos
    linarith
  have hx0 : ∀ j, x j ≠ 0 := by
    intro j hj
    have h1 : ∑ i, e i < ∑ _i : Fin n, (1 : ℝ) := by
      refine Finset.sum_lt_sum (fun i _ => he1 i) ⟨j, Finset.mem_univ j, ?_⟩
      rw [he, ite_eq_left hj]
      exact zero_lt_one
    simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, mul_one] at h1
    linarith
  have hoff : ∀ i j, i ≠ j → P i j = 0 := by
    intro i j hij
    have h1 : ∑ i, ∑ j, P i j = ∑ i, P i i := by
      refine le_antisymm (hsum.trans ?_) hD2
      rw [hD]
      exact mul_le_mul_of_nonneg_right hen hWpos.le
    have h2 : ∑ j, P i j = P i i :=
      ((Finset.sum_eq_sum_iff_of_le fun i _ => hdiag i).1 h1.symm i (Finset.mem_univ i)).symm
    have h3 : P i i + P i j ≤ ∑ j, P i j := by
      rw [← Finset.sum_pair hij (f := fun j => P i j)]
      exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _) fun l _ _ => (hP4 i l).1
    linarith [(hP4 i j).1]
  have hnorm : ∀ i j, ‖x i‖ = ‖x j‖ := by
    intro i j
    by_cases hij : i = j
    · rw [hij]
    · exact (hP4 i j).2 (hx0 i) (hx0 j) (hoff i j hij)
  -- all power sums vanish
  obtain ⟨i, hi⟩ := Function.ne_iff.1 hx
  have hps : ∀ k, 0 < k → k < n → ∑ j, x j ^ k = 0 := by
    intro k hk0 hkn
    have h1 := hE k hk0 (by omega)
    have h2 : ∀ j ∈ (univ : Finset (Fin n)), ((f k ‖x j‖ : ℝ) : ℂ) * dir (x j) ^ k =
        ((f k ‖x i‖ : ℝ) : ℂ) * dir (x j) ^ k := fun j _ => by rw [hnorm j i]
    rw [Finset.sum_congr rfl h2, ← Finset.mul_sum] at h1
    have h3 : ((f k ‖x i‖ : ℝ) : ℂ) ≠ 0 :=
      Complex.ofReal_ne_zero.2 (hf k hk0 (by omega) _ (hA' i hi)).ne'
    have h4 := (mul_eq_zero.1 h1).resolve_left h3
    have h5 : ∀ j ∈ (univ : Finset (Fin n)), x j ^ k = (‖x i‖ : ℂ) ^ k * dir (x j) ^ k := by
      intro j _
      rw [← mul_pow, ← hnorm j i, norm_mul_dir]
    rw [Finset.sum_congr rfl h5, ← Finset.mul_sum, h4, mul_zero]
  exact isRegularPolygon_of_psum_eq_zero hn x (injective_of_psum_eq_zero (by omega) x ⟨i, hi⟩ hps) hps

/-- **Proposition 3.1.** -/
theorem regular_of_pair_test {n : ℕ} (hn : 2 ≤ n) {A : Set ℝ} (_hA : ∀ r ∈ A, 0 < r) (w : ℝ → ℝ)
    (f : ℕ → ℝ → ℝ) (hw : ∀ r ∈ A, 0 < w r)
    (hf : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ r ∈ A, 0 < f k r) (hf0 : ∀ k, 1 ≤ k → k ≤ n - 1 → f k 0 = 0)
    (hV : ∀ r ∈ A, ∀ s ∈ A, r ≠ s → ∀ θ : ℝ, 0 < pairV n w f r s θ)
    {x : Fin n → ℂ} (hx : x ≠ 0) (hxA : ∀ j, x j = 0 ∨ ‖x j‖ ∈ A)
    (hE : ∀ k, 1 ≤ k → k ≤ n - 1 → ∑ j, ((f k ‖x j‖ : ℝ) : ℂ) * dir (x j) ^ k = 0) :
    IsRegularPolygon x := by
  refine regular_of_refined_pair_test hn _hA w f (fun _ _ => 0) hw hf hf0 ?_ hx hxA hE
  intro r hr s hs hrs θ
  simpa [pairVstar] using hV r hr s hs hrs θ

end NR
