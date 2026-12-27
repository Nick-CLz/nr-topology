module

public import NRConjecture.Degree
public import NRConjecture.KernelNeg
public import NRConjecture.ShiftAll
public import NRConjecture.Stability

@[expose] public section

/-!
# Stability for all shifts `H ≥ -1` (the estimate in Theorem 1.5(i) of the paper)

The chart of `Stability.lean` contains `α = 1/(1+H)` and is not suited to the range `H ≥ -1`.  Let `m = n - 1` and, for `x ≠ 0` and
`H ≥ -1`, let `a = x/‖x‖`, `D = 1 + H + ‖x‖²`, `β = (1+H)/D`, `c = ‖x‖²/D²` and `s = c/(1+c)`.  Then
`E_k(x; H) = ‖x‖^k D^(m-k) (1+c)^(l_k) Ψ_k(a; β, s)`, `l_k = ⌊(m-k)/2⌋` (`stabneg_E_eq`), where `Ψ_k(a; β, s) = sys (stabnegG m β s) k a` is a
polynomial in all variables.  The systems with `H ≥ -1` belong to `0 ≤ β < 1`, `0 < s < 1`.

* (A) `stabneg_regular_of_zero` (label `lem:square2` in the paper): for `(β, s)` in the closed square `[0,1]²` all zeros `a ≠ 0` of
  `Ψ(·; β, s)` are regular `n`-gons.  For `n ≤ 8` this is Proposition 8.5(i).  For `n ≥ 9` it is Theorem 1.4 if `0 < s < 1` and `β < 1`;
  the case `s = 0` is contained in Proposition 8.2; if `0 < s < 1` and `β = 1`, then the pair kernel is the one of `kernel_pos`; and
  for `s = 1` the pair kernel is estimated directly.
* (B) `stabneg_local_regular` (the local estimate near a regular `n`-gon, Lemma 8.3) and `stabneg_uniform_of` (compactness of
  `S × [0,1]²`) are stated for an abstract `C¹` family of maps with the properties of Lemma 8.1 and of (A).
* (C) `stabneg_chart` and the theorem `stability_of_ge_neg_one`.
-/

open Finset ComplexConjugate

namespace NR

/-! ### The compact family of systems -/

/-- The trinomial coefficient `γ_{k,l} = m!/(l! (l+k)! (m-2l-k)!)`. -/
noncomputable def stabnegC (m k l : ℕ) : ℝ :=
  (m.factorial : ℝ) / ((l.factorial : ℝ) * ((l + k).factorial : ℝ) * ((m - 2 * l - k).factorial : ℝ))

theorem stabneg_C_pos (m k l : ℕ) : 0 < stabnegC m k l := by
  unfold stabnegC
  positivity

/-- The radial functions of the second compact family (label `eq:Psi` in the paper): `Ψ_k(a; β, s) = sys (stabnegG (n-1) β s) k a`. -/
noncomputable def stabnegG (m : ℕ) (β s : ℝ) (k : ℕ) (y : ℝ) : ℝ :=
  ∑ l ∈ range ((m - k) / 2 + 1), stabnegC m k l * (s ^ l * (1 - s) ^ ((m - k) / 2 - l)) *
    (y ^ l * (β + (1 - β) * y) ^ (m - 2 * l - k))

/-- For `s < 1` and `c = s/(1-s)` this is, up to a constant factor, `coef m k (β + (1-β) y) (c y)`. -/
theorem stabneg_G_eq_coef {m k : ℕ} (hk : k ≤ m) (β : ℝ) {s c : ℝ} (hc : c * (1 - s) = s) (y : ℝ) :
    stabnegG m β s k y = (1 - s) ^ ((m - k) / 2) * coef m k (β + (1 - β) * y) (c * y) := by
  rw [coef_eq_sum' hk, Finset.mul_sum, stabnegG]
  refine Finset.sum_congr rfl fun l hl => ?_
  have hl' : l ≤ (m - k) / 2 := by have := Finset.mem_range.1 hl; omega
  have e1 : (1 - s) ^ ((m - k) / 2) = (1 - s) ^ l * (1 - s) ^ ((m - k) / 2 - l) := by
    rw [← pow_add, Nat.add_sub_cancel' hl']
  have e2 : s ^ l = c ^ l * (1 - s) ^ l := by rw [← mul_pow, hc]
  rw [e1, e2, mul_pow, stabnegC]
  ring

/-- For `s = 1` only the term with the largest `l` remains. -/
theorem stabneg_G_one (m : ℕ) (β : ℝ) (k : ℕ) (y : ℝ) :
    stabnegG m β 1 k y = stabnegC m k ((m - k) / 2) *
      (y ^ ((m - k) / 2) * (β + (1 - β) * y) ^ (m - 2 * ((m - k) / 2) - k)) := by
  rw [stabnegG, Finset.sum_eq_single ((m - k) / 2)]
  · rw [Nat.sub_self, pow_zero, one_pow, mul_one, mul_one]
  · intro l hl hne
    have hl' : l < (m - k) / 2 := by have := Finset.mem_range.1 hl; omega
    rw [sub_self, zero_pow (by omega), mul_zero, mul_zero, zero_mul]
  · intro h
    exact absurd (Finset.mem_range.2 (Nat.lt_succ_self _)) h

/-- The radial functions are positive on `(0, ∞)` for all `(β, s) ∈ [0,1]²`. -/
theorem stabneg_G_pos (m : ℕ) {β s : ℝ} (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1) (hs0 : 0 ≤ s) (hs1 : s ≤ 1) (k : ℕ)
    {y : ℝ} (hy : 0 < y) : 0 < stabnegG m β s k y := by
  have hβ' : 0 ≤ 1 - β := by linarith
  have hs' : 0 ≤ 1 - s := by linarith
  have hA : 0 < β + (1 - β) * y := by
    rcases hβ0.eq_or_lt with h | h
    · rw [← h]
      simpa using hy
    · positivity
  have h0 : ∀ l ∈ range ((m - k) / 2 + 1), 0 ≤ stabnegC m k l * (s ^ l * (1 - s) ^ ((m - k) / 2 - l)) *
      (y ^ l * (β + (1 - β) * y) ^ (m - 2 * l - k)) := by
    intro l _
    have h1 := (stabneg_C_pos m k l).le
    positivity
  rcases hs1.eq_or_lt with h | h
  · refine Finset.sum_pos' h0 ⟨(m - k) / 2, Finset.mem_range.2 (Nat.lt_succ_self _), ?_⟩
    have h1 := stabneg_C_pos m k ((m - k) / 2)
    rw [h, Nat.sub_self, pow_zero, one_pow]
    positivity
  · refine Finset.sum_pos' h0 ⟨0, Finset.mem_range.2 (Nat.succ_pos _), ?_⟩
    have h1 := stabneg_C_pos m k 0
    have h2 : 0 < 1 - s := by linarith
    rw [pow_zero, pow_zero]
    positivity

open Polynomial in
/-- The radial function `stabnegG m β s k` as a polynomial. -/
noncomputable def stabnegP (m : ℕ) (β s : ℝ) (k : ℕ) : ℝ[X] :=
  ∑ l ∈ range ((m - k) / 2 + 1), C (stabnegC m k l * (s ^ l * (1 - s) ^ ((m - k) / 2 - l))) *
    (X ^ l * (C β + C (1 - β) * X) ^ (m - 2 * l - k))

open Polynomial in
theorem stabneg_P_eval (m : ℕ) (β s : ℝ) (k : ℕ) (y : ℝ) : (stabnegP m β s k).eval y = stabnegG m β s k y := by
  simp only [stabnegP, stabnegG, eval_finsetSum, eval_mul, eval_C, eval_pow, eval_X, eval_add]

open Polynomial in
/-- The coefficients are nonnegative. -/
theorem stabneg_P_coeff_nonneg (m : ℕ) {β s : ℝ} (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1) (hs0 : 0 ≤ s) (hs1 : s ≤ 1) (k i : ℕ) :
    0 ≤ (stabnegP m β s k).coeff i := by
  have hβ' : 0 ≤ 1 - β := by linarith
  have hs' : 0 ≤ 1 - s := by linarith
  have h1 : ∀ i, 0 ≤ (C β + C (1 - β) * X : ℝ[X]).coeff i := by
    intro i
    rw [coeff_add, coeff_C, coeff_C_mul, coeff_X]
    split_ifs <;> positivity
  have h2 : ∀ e i, 0 ≤ ((C β + C (1 - β) * X : ℝ[X]) ^ e).coeff i := by
    intro e
    induction e with
    | zero => intro i; rw [pow_zero, coeff_one]; split_ifs <;> norm_num
    | succ e ih => intro i; rw [pow_succ]; exact coefPoly_mul_coeff_nonneg ih h1 i
  have h3 : ∀ l i, 0 ≤ (X ^ l : ℝ[X]).coeff i := by
    intro l i
    rw [coeff_X_pow]
    split_ifs <;> norm_num
  rw [stabnegP, finsetSum_coeff]
  refine Finset.sum_nonneg fun l _ => ?_
  rw [coeff_C_mul]
  exact mul_nonneg (mul_nonneg (stabneg_C_pos m k l).le (by positivity)) (coefPoly_mul_coeff_nonneg (h3 l) (h2 _) i)

open Polynomial in
/-- The degree is at most `m - k`. -/
theorem stabneg_P_natDegree_le {m k : ℕ} (hk : k ≤ m) (β s : ℝ) : (stabnegP m β s k).natDegree ≤ m - k := by
  refine natDegree_sum_le_of_forall_le _ _ fun l hl => ?_
  have hl' : l ≤ (m - k) / 2 := by have := Finset.mem_range.1 hl; omega
  have h1 : (C β + C (1 - β) * X : ℝ[X]).natDegree ≤ 1 := by
    rw [add_comm]
    exact natDegree_linear_le
  have h2 := natDegree_mul_le_of_le (natDegree_X_pow_le (R := ℝ) l) (natDegree_pow_le_of_le (m - 2 * l - k) h1)
  refine (natDegree_C_mul_le _ _).trans (h2.trans ?_)
  omega

/-- The derivatives of the radial functions are nonnegative on `(0, ∞)`. -/
theorem stabneg_G_deriv (m : ℕ) {β s : ℝ} (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1) (hs0 : 0 ≤ s) (hs1 : s ≤ 1) (k : ℕ)
    {y : ℝ} (hy : 0 < y) : HasDerivAt (stabnegG m β s k) ((stabnegP m β s k).derivative.eval y) y ∧
      0 ≤ (stabnegP m β s k).derivative.eval y := by
  have e : stabnegG m β s k = fun y => (stabnegP m β s k).eval y := funext fun y => (stabneg_P_eval m β s k y).symm
  rw [e]
  refine ⟨(stabnegP m β s k).hasDerivAt y, ?_⟩
  rw [Polynomial.eval_eq_sum_range]
  refine Finset.sum_nonneg fun i _ => mul_nonneg ?_ (pow_nonneg hy.le i)
  rw [Polynomial.coeff_derivative]
  exact mul_nonneg (stabneg_P_coeff_nonneg m hβ0 hβ1 hs0 hs1 k _) (by positivity)

/-- The relation between `E` and `Ψ` (label `eq:EPsi` in the paper): if `1 + H = D β`, `ρ² = D (1-β)`, `c = (ρ/D)²` and `s = c/(1+c)`,
then `E_k(ρ a; H) = ρ^k D^(m-k) (1+c)^(l_k) Ψ_k(a; β, s)` with `l_k = ⌊(m-k)/2⌋`.  Here it is written with `1 - s = 1/(1+c)`. -/
theorem stabneg_E_eq {n k : ℕ} (hk : k ≤ n - 1) {H ρ D β s : ℝ} (hD : D ≠ 0) (h1 : H + 1 = D * β)
    (h2 : ρ ^ 2 = D * (1 - β)) (h3 : (ρ / D) ^ 2 * (1 - s) = s) (a : Fin n → ℂ) :
    (((1 - s) ^ ((n - 1 - k) / 2) : ℝ) : ℂ) * E n H k (fun j => (ρ : ℂ) * a j) =
      ((ρ ^ k * D ^ (n - 1 - k) : ℝ) : ℂ) * sys (stabnegG (n - 1) β s) k a := by
  have e1 : (H + 1) / D = β := by rw [h1]; field_simp
  have e2 : ρ ^ 2 / D = 1 - β := by rw [h2]; field_simp
  have e3 : sys (stabnegG (n - 1) β s) k a = (((1 - s) ^ ((n - 1 - k) / 2) : ℝ) : ℂ) *
      sys (fun k y => coef (n - 1) k (β + (1 - β) * y) ((ρ / D) ^ 2 * y)) k a := by
    unfold sys
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [stabneg_G_eq_coef hk β h3, Complex.ofReal_mul]
    ring
  rw [E_scale hk H ρ hD a, e1, e2, e3, Complex.ofReal_mul, Complex.ofReal_pow ρ, Complex.ofReal_pow D]
  ring

/-! ### The pair kernels -/

/-- `cosh x ≤ cosh y` if `|x| ≤ |y|`. -/
theorem stabneg_cosh_le {x y : ℝ} (h : |x| ≤ |y|) : Real.cosh x ≤ Real.cosh y := by
  rw [← Real.cosh_abs x, ← Real.cosh_abs y]
  rcases h.eq_or_lt with h1 | h1
  · rw [h1]
  · exact (stab_cosh_lt (abs_nonneg x) h1).le

/-- `cosh (m l) > 1 + m (cosh l - 1)` for `m ≥ 2` and `l ≠ 0`, by induction on `m` as in the proof of Bernoulli's inequality. -/
theorem stabneg_lt_cosh_mul {l : ℝ} (hl : l ≠ 0) {m : ℕ} (hm : 2 ≤ m) :
    1 + m * (Real.cosh l - 1) < Real.cosh (m * l) := by
  wlog h0 : 0 < l generalizing l
  · have h1 := this (neg_ne_zero.2 hl) (neg_pos.2 (lt_of_le_of_ne (not_lt.1 h0) hl))
    rwa [mul_neg, Real.cosh_neg, Real.cosh_neg] at h1
  have hu : 0 < Real.cosh l - 1 := by
    have h1 := stab_cosh_lt le_rfl h0
    rw [Real.cosh_zero] at h1
    linarith
  have hs : ∀ x : ℝ, 0 ≤ x → 0 ≤ Real.sinh x := by
    intro x hx
    have h1 : Real.exp (-x) ≤ Real.exp x := Real.exp_le_exp.2 (by linarith)
    rw [Real.sinh_eq]
    linarith
  have hstep : ∀ k : ℕ, Real.cosh (k * l) * Real.cosh l ≤ Real.cosh (((k + 1 : ℕ) : ℝ) * l) := by
    intro k
    rw [Nat.cast_add_one, add_mul, one_mul, Real.cosh_add]
    have h1 := mul_nonneg (hs (k * l) (by positivity)) (hs l h0.le)
    linarith
  have hle : ∀ k : ℕ, 1 + k * (Real.cosh l - 1) ≤ Real.cosh (k * l) := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      have h1 := mul_le_mul_of_nonneg_right ih (Real.cosh_pos l).le
      have h2 : 0 ≤ (k : ℝ) * (Real.cosh l - 1) ^ 2 := by positivity
      have h3 := hstep k
      push_cast at h3 ⊢
      nlinarith
  obtain ⟨k, rfl⟩ : ∃ k, m = k + 1 := ⟨m - 1, by omega⟩
  have hk : (0 : ℝ) < k := Nat.cast_pos.2 (by omega)
  have h1 := mul_le_mul_of_nonneg_right (hle k) (Real.cosh_pos l).le
  have h2 : 0 < (k : ℝ) * (Real.cosh l - 1) ^ 2 := by positivity
  have h3 := hstep k
  push_cast at h3 ⊢
  nlinarith

/-- Positivity of the pair kernel if all `|L_k|` are at most `|l|`, `l ≠ 0`: it is at least `cosh (m l) - 1 - m (cosh l - 1)`. -/
theorem stabneg_simple_kernel {m : ℕ} (hm : 2 ≤ m) {l : ℝ} (hl : l ≠ 0) {L : ℕ → ℝ}
    (hL : ∀ k, 1 ≤ k → k ≤ m → |L k| ≤ |l|) (θ : ℝ) : 0 < Real.cosh (m * l) +
      2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * Real.cosh (L k) * Real.cos (k * θ) := by
  have h1 := fejer_nonneg (n := m + 1) (by omega) θ
  have h2 := fejer_zero (n := m + 1) (by omega)
  simp only [fejer, Nat.add_sub_cancel, Nat.cast_add_one, mul_zero, Real.cos_zero, mul_one] at h1 h2
  have h3 : ∀ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * Real.cos (k * θ) -
      (1 - (k : ℝ) / ((m : ℝ) + 1)) * (Real.cosh l - 1) ≤
      (1 - (k : ℝ) / ((m : ℝ) + 1)) * Real.cosh (L k) * Real.cos (k * θ) := by
    intro k hk
    obtain ⟨hk1, hk2⟩ := Finset.mem_Icc.1 hk
    have hk' : (k : ℝ) ≤ m := Nat.cast_le.2 hk2
    have hc : 0 ≤ 1 - (k : ℝ) / ((m : ℝ) + 1) := by
      rw [sub_nonneg, div_le_one (by positivity)]
      linarith
    have h4 := stabneg_cosh_le (hL k hk1 hk2)
    have h5 : 1 ≤ Real.cosh (L k) := by
      rw [← Real.cosh_zero]
      exact stabneg_cosh_le (by rw [abs_zero]; exact abs_nonneg _)
    have h6 : -(Real.cosh l - 1) ≤ (Real.cosh (L k) - 1) * Real.cos (k * θ) := by
      nlinarith [Real.neg_one_le_cos (k * θ)]
    have h7 := mul_le_mul_of_nonneg_left h6 hc
    linarith
  have h4 := Finset.sum_le_sum h3
  rw [Finset.sum_sub_distrib, ← Finset.sum_mul] at h4
  have h5 := stabneg_lt_cosh_mul hl hm
  have h6 : 2 * ((∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1))) * (Real.cosh l - 1)) = m * (Real.cosh l - 1) := by
    rw [← mul_assoc]
    congr 1
    linarith
  linarith

/-- `kernel_pos` for two different points in any order. -/
theorem stabneg_kernel_pos {m : ℕ} (hm : 8 ≤ m) {C D : ℝ} (hC : 0 < C) (hD : 0 < D) (hCD : C ≠ D) (θ : ℝ) :
    0 < Real.cosh (m * Real.log (C / D)) + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) *
      Real.cosh (Real.log (G m k C) - Real.log (G m k D)) * Real.cos (k * θ) := by
  rcases hCD.lt_or_gt with h | h
  · refine (kernel_pos hm hC h θ).trans_eq ?_
    rw [← inv_div C D, Real.log_inv, mul_neg, Real.cosh_neg]
    congr 2
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [← neg_sub (Real.log (G m k C)), Real.cosh_neg]
  · exact kernel_pos hm hD h θ

/-- The function `β/r + (1-β) r` changes at most as fast as `r` on the logarithmic scale; `stab_log_le` for `0 ≤ β ≤ 1`. -/
theorem stabneg_log_le {β : ℝ} (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1) {r s : ℝ} (hr : 0 < r) (hs : 0 < s) :
    |Real.log ((β / r + (1 - β) * r) / (β / s + (1 - β) * s))| ≤ |Real.log (r / s)| := by
  rcases hβ1.eq_or_lt with h | h
  · have e : (β / r + (1 - β) * r) / (β / s + (1 - β) * s) = (r / s)⁻¹ := by
      rw [h, sub_self, zero_mul, zero_mul, add_zero, add_zero]
      field_simp
    rw [e, Real.log_inv, abs_neg]
  · exact stab_log_le hβ0 h hr hs

/-- The paired Fejér test (Proposition 3.1 of the paper) for a system `∑_j a_j^k g_k(|a_j|²) = 0`, with the weight `w(r) = r^m`.
Here `Q_k(r, s)` is the quotient of the values of `r^k g_k(r²)/r^m` at `r` and at `s`. -/
theorem stabneg_pair_test {m : ℕ} (hm : 1 ≤ m) {g : ℕ → ℝ → ℝ} (hg : ∀ k, 1 ≤ k → k ≤ m → ∀ y, 0 < y → 0 < g k y)
    {Q : ℕ → ℝ → ℝ → ℝ} (hQ : ∀ k, 1 ≤ k → k ≤ m → ∀ r s, 0 < r → 0 < s →
      r ^ k * g k (r ^ 2) / r ^ m / (s ^ k * g k (s ^ 2) / s ^ m) = Q k r s)
    (hV : ∀ r s, 0 < r → 0 < s → r ≠ s → ∀ θ : ℝ, 0 < Real.cosh (m * Real.log (r / s)) +
      2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * Real.cosh (Real.log (Q k r s)) * Real.cos (k * θ))
    {a : Fin (m + 1) → ℂ} (ha : a ≠ 0) (h : ∀ k, 1 ≤ k → k ≤ m → sys g k a = 0) : IsRegularPolygon a := by
  refine regular_of_pair_test (A := Set.Ioi 0) (by omega) (fun r hr => hr) (fun r => r ^ m)
    (fun k r => r ^ k * g k (r ^ 2)) (fun r hr => pow_pos hr m)
    (fun k hk1 hk2 r hr => mul_pos (pow_pos hr k) (hg k hk1 hk2 _ (pow_pos hr 2)))
    (fun k hk1 _ => by rw [zero_pow (by omega), zero_mul]) (fun r hr s hs hrs θ => ?_) ha
    (fun j => (eq_or_ne (a j) 0).imp_right norm_pos_iff.2) fun k hk1 hk2 => ?_
  · have hr0 : 0 < r := hr
    have hs0 : 0 < s := hs
    refine (hV r s hr hs hrs θ).trans_eq ?_
    unfold pairV
    rw [← Real.log_pow, Real.cosh_log (by positivity), div_pow, inv_div, Nat.add_sub_cancel]
    congr 2
    refine Finset.sum_congr rfl fun k hk => ?_
    obtain ⟨hk1, hk2⟩ := Finset.mem_Icc.1 hk
    rw [hQ k hk1 hk2 r s hr hs, Nat.cast_add_one]
  · rw [← sys_eq_sum_dir]
    exact h k hk1 hk2

/-! ### The zeros of the systems -/

/-- The case `0 < s < 1`, `β < 1`: these are the systems `E(·; H)` with `H ≥ -1`. -/
theorem stabneg_regular_of_interior {n : ℕ} (hn : 2 ≤ n) {β s : ℝ} (hβ0 : 0 ≤ β) (hβ1 : β < 1) (hs0 : 0 < s) (hs1 : s < 1)
    {a : Fin n → ℂ} (ha : a ≠ 0) (h : ∀ k, 1 ≤ k → k ≤ n - 1 → sys (stabnegG (n - 1) β s) k a = 0) :
    IsRegularPolygon a := by
  have hs' : 0 < 1 - s := by linarith
  have hβ' : 0 < 1 - β := by linarith
  -- `q² = s/(1-s)`, `D = (1-β)/q²`, `ρ = q D`, `H = D β - 1`
  obtain ⟨q, hq0, hq⟩ : ∃ q : ℝ, 0 < q ∧ q ^ 2 * (1 - s) = s :=
    ⟨√(s / (1 - s)), Real.sqrt_pos.2 (by positivity), by rw [Real.sq_sqrt (by positivity)]; field_simp⟩
  obtain ⟨D, hD0, hD⟩ : ∃ D : ℝ, 0 < D ∧ q ^ 2 * D = 1 - β := ⟨(1 - β) / q ^ 2, by positivity, by field_simp⟩
  have hρ : ((q * D : ℝ) : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 (by positivity)
  have hE : ∀ k, 1 ≤ k → k ≤ n - 1 → E n (D * β - 1) k (fun j => ((q * D : ℝ) : ℂ) * a j) = 0 := by
    intro k hk1 hk2
    have h1 := stabneg_E_eq hk2 (H := D * β - 1) (ρ := q * D) (β := β) (s := s) hD0.ne' (by ring)
      (by rw [← hD]; ring) (by rw [mul_div_cancel_right₀ _ hD0.ne', hq]) a
    rw [h k hk1 hk2, mul_zero] at h1
    exact (mul_eq_zero.1 h1).resolve_left (Complex.ofReal_ne_zero.2 (by positivity))
  have hx : (fun j => ((q * D : ℝ) : ℂ) * a j) ≠ 0 := by
    obtain ⟨j, hj⟩ := Function.ne_iff.1 ha
    exact Function.ne_iff.2 ⟨j, mul_ne_zero hρ hj⟩
  have hH : -1 ≤ D * β - 1 := by linarith [mul_nonneg hD0.le hβ0]
  have h2 := stab_regular_mul ((constOnCircle_iff_of_ge_neg_one hn hH hx).1 ((constOnCircle_iff_E _ _ _).2 hE))
    (inv_ne_zero hρ)
  simpa only [inv_mul_cancel_left₀ hρ] using h2

/-- The case `0 < s < 1`, `β = 1`, `n ≥ 9`: the pair kernel is the one of `kernel_pos` at the points `C(r) = 1/(√c r)`,
`c = s/(1-s)`. -/
theorem stabneg_regular_of_beta_one {m : ℕ} (hm : 8 ≤ m) {s : ℝ} (hs0 : 0 < s) (hs1 : s < 1) {a : Fin (m + 1) → ℂ}
    (ha : a ≠ 0) (h : ∀ k, 1 ≤ k → k ≤ m → sys (stabnegG m 1 s) k a = 0) : IsRegularPolygon a := by
  have hs' : 0 < 1 - s := by linarith
  obtain ⟨q, hq0, hq⟩ : ∃ q : ℝ, 0 < q ∧ q ^ 2 * (1 - s) = s :=
    ⟨√(s / (1 - s)), Real.sqrt_pos.2 (by positivity), by rw [Real.sq_sqrt (by positivity)]; field_simp⟩
  -- the value of `r^k g_k(r²)/r^m`
  have hf : ∀ k, k ≤ m → ∀ r : ℝ, 0 < r → r ^ k * stabnegG m 1 s k (r ^ 2) / r ^ m =
      (1 - s) ^ ((m - k) / 2) * q ^ m / q ^ k * G m k (1 / (q * r)) := by
    intro k hk r hr
    have h1 := coef_pow_mul_G (mul_pos hq0 hr).ne' 1 m k
    have h2 : stabnegG m 1 s k (r ^ 2) = (1 - s) ^ ((m - k) / 2) * coef m k 1 ((q * r) ^ 2) := by
      rw [stabneg_G_eq_coef hk 1 hq, sub_self, zero_mul, add_zero, mul_pow]
    rw [h2, div_eq_iff (pow_pos hr m).ne']
    generalize coef m k 1 ((q * r) ^ 2) = c at h1
    generalize G m k (1 / (q * r)) = g at h1
    rw [mul_pow, mul_pow] at h1
    field_simp
    linear_combination (-1 : ℝ) * h1
  refine stabneg_pair_test (by omega) (fun k _ _ y hy => stabneg_G_pos m zero_le_one le_rfl hs0.le hs1.le k hy)
    (Q := fun k r r' => G m k (1 / (q * r)) / G m k (1 / (q * r'))) (fun k _ hk r r' hr hr' => ?_)
    (fun r r' hr hr' hrr θ => ?_) ha h
  · rw [hf k hk r hr, hf k hk r' hr']
    exact mul_div_mul_left _ _ (by positivity)
  · have hC : 0 < 1 / (q * r) := by positivity
    have hC' : 0 < 1 / (q * r') := by positivity
    have hne : 1 / (q * r) ≠ 1 / (q * r') := by
      intro e
      rw [one_div, one_div, inv_inj] at e
      exact hrr (mul_left_cancel₀ hq0.ne' e)
    refine (stabneg_kernel_pos hm hC hC' hne θ).trans_eq ?_
    have e1 : 1 / (q * r) / (1 / (q * r')) = (r / r')⁻¹ := by field_simp
    rw [e1, Real.log_inv, mul_neg, Real.cosh_neg]
    congr 2
    refine Finset.sum_congr rfl fun k hk => ?_
    have hk2 := (Finset.mem_Icc.1 hk).2
    rw [Real.log_div (G_pos hC m k hk2).ne' (G_pos hC' m k hk2).ne']

/-- The case `s = 1`: here `|L_k| ≤ |log (r/r')|` for all `k`, and the elementary kernel suffices. -/
theorem stabneg_regular_of_one {m : ℕ} (hm : 2 ≤ m) {β : ℝ} (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1) {a : Fin (m + 1) → ℂ}
    (ha : a ≠ 0) (h : ∀ k, 1 ≤ k → k ≤ m → sys (stabnegG m β 1) k a = 0) : IsRegularPolygon a := by
  -- the value of `r^k g_k(r²)/r^m`; the exponent is `0` or `1`
  have hf : ∀ k, k ≤ m → ∀ r : ℝ, 0 < r → r ^ k * stabnegG m β 1 k (r ^ 2) / r ^ m =
      stabnegC m k ((m - k) / 2) * (β / r + (1 - β) * r) ^ (m - 2 * ((m - k) / 2) - k) := by
    intro k hk r hr
    obtain ⟨L, hL⟩ : ∃ L, L = (m - k) / 2 := ⟨_, rfl⟩
    obtain ⟨e, he⟩ : ∃ e, e = m - 2 * L - k := ⟨_, rfl⟩
    have h1 : r ^ m = r ^ k * (r ^ 2) ^ L * r ^ e := by
      rw [← pow_mul, ← pow_add, ← pow_add]
      congr 1
      omega
    have h2 : β / r + (1 - β) * r = (β + (1 - β) * r ^ 2) / r := by field_simp
    rw [stabneg_G_one, ← hL, ← he, h1, h2, div_pow]
    field_simp
  refine stabneg_pair_test (by omega) (fun k _ _ y hy => stabneg_G_pos m hβ0 hβ1 zero_le_one le_rfl k hy)
    (Q := fun k r r' => ((β / r + (1 - β) * r) / (β / r' + (1 - β) * r')) ^ (m - 2 * ((m - k) / 2) - k))
    (fun k _ hk r r' hr hr' => ?_) (fun r r' hr hr' hrr θ => ?_) ha h
  · rw [hf k hk r hr, hf k hk r' hr', mul_div_mul_left _ _ (stabneg_C_pos _ _ _).ne', div_pow]
  · refine stabneg_simple_kernel hm ?_ (fun k _ hk => ?_) θ
    · refine Real.log_ne_zero_of_pos_of_ne_one (by positivity) ?_
      rw [Ne, div_eq_one_iff_eq hr'.ne']
      exact hrr
    · have h1 : ((m - 2 * ((m - k) / 2) - k : ℕ) : ℝ) ≤ 1 := by
        exact_mod_cast (by omega : m - 2 * ((m - k) / 2) - k ≤ 1)
      rw [Real.log_pow, abs_mul, Nat.abs_cast]
      exact (mul_le_of_le_one_left (abs_nonneg _) h1).trans (stabneg_log_le hβ0 hβ1 hr hr')

/-- **The lemma on the zeros** (label `lem:square2` in the paper): for `(β, s)` in the closed square `[0,1]²` the zeros `a ≠ 0` of
`Ψ(·; β, s)` are regular `n`-gons. -/
theorem stabneg_regular_of_zero {n : ℕ} (hn : 2 ≤ n) {β s : ℝ} (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1) (hs0 : 0 ≤ s) (hs1 : s ≤ 1)
    {a : Fin n → ℂ} (ha : a ≠ 0) (h : ∀ k, 1 ≤ k → k ≤ n - 1 → sys (stabnegG (n - 1) β s) k a = 0) :
    IsRegularPolygon a := by
  rcases le_or_gt n 8 with hn' | hn'
  · -- polynomials with nonnegative coefficients and degree at most `n - 1 - k`
    refine (regular_of_bounded_degree hn (by omega) (stabnegP (n - 1) β s) (fun k _ _ h0 => ?_)
      (fun k _ _ => stabneg_P_coeff_nonneg _ hβ0 hβ1 hs0 hs1 k) (fun k _ hk => stabneg_P_natDegree_le hk β s) ha).1
      fun k hk1 hk2 => ?_
    · have h1 := stabneg_G_pos (n - 1) hβ0 hβ1 hs0 hs1 k one_pos
      rw [← stabneg_P_eval, h0, Polynomial.eval_zero] at h1
      exact lt_irrefl _ h1
    · simpa only [sys, stabneg_P_eval] using h k hk1 hk2
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  rcases hs1.eq_or_lt with hs | hs
  · subst hs
    exact stabneg_regular_of_one (by omega) hβ0 hβ1 ha h
  rcases hs0.eq_or_lt with hs' | hs'
  · -- `s = 0`: the systems `Φ(·; 0, β)` of `Stability.lean`
    refine stab_regular_of_zero hn le_rfl zero_le_one hβ0 hβ1 ha fun k hk1 hk2 => ?_
    rw [← h k hk1 hk2]
    unfold sys
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [stabneg_G_eq_coef hk2 β (c := 0) (by rw [← hs', zero_mul]), ← hs', sub_zero, one_pow, one_mul, stabG]
    simp only [zero_mul]
  rcases hβ1.eq_or_lt with hβ | hβ
  · subst hβ
    exact stabneg_regular_of_beta_one (by omega) hs' hs ha h
  · exact stabneg_regular_of_interior hn hβ0 hβ hs' hs ha h

/-! ### The local estimate and compactness, for an abstract family of maps -/

open Topology in
/-- **Lemma 8.3 of the paper for an abstract family.**  Let `F(a; q)` be a `C¹` function of all variables which vanishes if `a` is a
regular polygon, and let the kernel of the differential of `F(·; q₀)` at the regular polygon `a₀` be the complex line through `a₀`.
Then near `(a₀, q₀)` the distance of `a` to the regular polygons is at most a constant times `‖F(a; q)‖`. -/
theorem stabneg_local_regular {n : ℕ} (hn : 2 ≤ n) {F : (Fin n → ℂ) × ℝ × ℝ → Fin (n - 1) → ℂ} (hF : ContDiff ℝ 1 F)
    (hreg : ∀ a, IsRegularPolygon a → ∀ q, F (a, q) = 0) {a₀ : Fin n → ℂ} (ha : IsRegularPolygon a₀) {q₀ : ℝ × ℝ}
    {L : (Fin n → ℂ) →L[ℝ] (Fin (n - 1) → ℂ)} (hL : HasFDerivAt (fun a => F (a, q₀)) L a₀)
    (hker : ∀ v, L v = 0 ↔ ∃ c : ℂ, v = fun j => c * a₀ j) :
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ p in 𝓝 (a₀, q₀), ∃ b, IsRegularPolygon b ∧ ‖p.1 - b‖ ≤ C * ‖F p‖ := by
  -- `L` is the differential of `F` in the direction of `a`
  obtain ⟨F', hF'⟩ : ∃ F' : ((Fin n → ℂ) × ℝ × ℝ) →L[ℝ] (Fin (n - 1) → ℂ), HasStrictFDerivAt F F' (a₀, q₀) :=
    ⟨_, hF.hasStrictFDerivAt one_ne_zero⟩
  have hLF : ∀ v : Fin n → ℂ, F' (v, 0) = L v := by
    intro v
    have h1 : HasFDerivAt (fun a : Fin n → ℂ => F (a, q₀))
        (F'.comp (ContinuousLinearMap.inl ℝ (Fin n → ℂ) (ℝ × ℝ))) a₀ :=
      HasFDerivAt.comp (g := F) (f := fun a => (a, q₀)) a₀ hF'.hasFDerivAt (hasFDerivAt_prodMk_left a₀ q₀)
    rw [← h1.unique hL]
    rfl
  -- the coordinate `s v / S` of `v` along `a₀`
  obtain ⟨S, hS⟩ : ∃ S : ℂ, S = ∑ j, a₀ j * conj (a₀ j) := ⟨_, rfl⟩
  have ha0 : a₀ ≠ 0 := by
    rintro rfl
    have h : (⟨0, by omega⟩ : Fin n) = ⟨1, by omega⟩ := ha.1 rfl
    exact absurd (Fin.mk.inj h) (by decide)
  have hS0 : S ≠ 0 := by
    have h1 : S = ((enorm2 a₀ ^ 2 : ℝ) : ℂ) := by
      rw [hS, stab_enorm2_sq, Complex.ofReal_sum]
      exact Finset.sum_congr rfl fun j _ => Complex.mul_conj _
    rw [h1]
    exact Complex.ofReal_ne_zero.2 (pow_pos (stab_enorm2_pos ha0) 2).ne'
  obtain ⟨s, hs⟩ : ∃ s : (Fin n → ℂ) →ₗ[ℝ] ℂ, ∀ v, s v = ∑ j, v j * conj (a₀ j) :=
    ⟨{ toFun := fun v => ∑ j, v j * conj (a₀ j)
       map_add' := fun v w => by simp only [Pi.add_apply, add_mul, Finset.sum_add_distrib]
       map_smul' := fun c v => by
         simp only [Pi.smul_apply, smul_mul_assoc, Finset.smul_sum, RingHom.id_apply] }, fun _ => rfl⟩
  have hsa : ∀ c : ℂ, s (fun j => c * a₀ j) = c * S := by
    intro c
    rw [hs, hS, Finset.mul_sum]
    exact Finset.sum_congr rfl fun j _ => mul_assoc _ _ _
  have hsa1 : s a₀ / S = 1 := by rw [hs, ← hS, div_self hS0]
  -- `L` is bounded below on the complement `s v = 0` of the line through `a₀`
  obtain ⟨K, hK0, hK⟩ : ∃ K : ℝ, 0 < K ∧ ∀ v, s v = 0 → ‖v‖ ≤ K * ‖L v‖ := by
    have hinj : LinearMap.ker ((L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)).prod s) = ⊥ := by
      rw [LinearMap.ker_eq_bot']
      intro v hv
      obtain ⟨c, rfl⟩ := (hker v).1 (congrArg Prod.fst hv)
      have h2 : s (fun j => c * a₀ j) = 0 := congrArg Prod.snd hv
      have h4 : c = 0 := (mul_eq_zero.1 ((hsa c).symm.trans h2)).resolve_right hS0
      funext j
      simp [h4]
    obtain ⟨K, hK0, hK⟩ := LinearMap.exists_antilipschitzWith _ hinj
    refine ⟨K, hK0, fun v hv => ?_⟩
    have h1 := hK.le_mul_dist v 0
    simp only [map_zero, dist_zero_right] at h1
    have h2 : ((L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)).prod s) v = (L v, s v) := rfl
    rwa [h2, hv, Prod.norm_mk, norm_zero, max_eq_left (norm_nonneg _)] at h1
  -- compare `p = (a, q)` with `(b, q)`, where `b = (s a / S) a₀`
  have hcont : Continuous (fun p : (Fin n → ℂ) × ℝ × ℝ => s p.1 / S) := by
    simp only [hs]
    fun_prop
  have hproj : Filter.Tendsto (fun p : (Fin n → ℂ) × ℝ × ℝ => (p, ((fun j => s p.1 / S * a₀ j : Fin n → ℂ), p.2)))
      (𝓝 (a₀, q₀)) (𝓝 ((a₀, q₀), (a₀, q₀))) := by
    have h1 : Continuous (fun p : (Fin n → ℂ) × ℝ × ℝ => (p, ((fun j => s p.1 / S * a₀ j : Fin n → ℂ), p.2))) :=
      continuous_id.prodMk (Continuous.prodMk (continuous_pi fun j => hcont.mul continuous_const) continuous_snd)
    simpa only [hsa1, one_mul] using h1.tendsto (a₀, q₀)
  have hz : ∀ᶠ p in 𝓝 ((a₀, q₀) : (Fin n → ℂ) × ℝ × ℝ), s p.1 / S ≠ 0 :=
    hcont.continuousAt.eventually_ne (by rw [hsa1]; exact one_ne_zero)
  have hlit := hproj.eventually (hF'.isLittleO.def (show (0 : ℝ) < 1 / (2 * K) by positivity))
  refine ⟨2 * K, by positivity, ?_⟩
  filter_upwards [hz, hlit] with p hp1 hp2
  have hb : IsRegularPolygon (fun j => s p.1 / S * a₀ j) := stab_regular_mul ha hp1
  refine ⟨_, hb, ?_⟩
  have e1 : p - ((fun j => s p.1 / S * a₀ j : Fin n → ℂ), p.2) = (p.1 - (fun j => s p.1 / S * a₀ j), 0) := by
    ext <;> simp
  rw [hreg _ hb, sub_zero, e1, hLF, Prod.norm_mk, norm_zero, max_eq_left (norm_nonneg _)] at hp2
  have h1 : s (p.1 - (fun j => s p.1 / S * a₀ j)) = 0 := by
    rw [map_sub, hsa, div_mul_cancel₀ _ hS0, sub_self]
  have h3 := hK _ h1
  generalize p.1 - (fun j => s p.1 / S * a₀ j) = v at hp2 h3 ⊢
  -- `‖v‖ ≤ K ‖L v‖` and `‖F p - L v‖ ≤ ‖v‖/(2 K)`
  have h4 : ‖L v‖ ≤ ‖F p‖ + 1 / (2 * K) * ‖v‖ := by
    have h5 := norm_sub_norm_le (L v) (F p)
    rw [norm_sub_rev] at h5
    linarith
  have h6 := mul_le_mul_of_nonneg_left h4 hK0.le
  have h7 : K * (‖F p‖ + 1 / (2 * K) * ‖v‖) = K * ‖F p‖ + ‖v‖ / 2 := by field_simp
  linarith

open Topology in
/-- **Compactness of `S × [0,1]²`** (`S` is the unit sphere of `ℂ^n`).  Suppose in addition that for `q ∈ [0,1]²` the zeros `a ≠ 0` of
`F(·; q)` are regular polygons, with the kernel of the differential as in the local estimate.  Then the estimate holds with one constant
on `S × [0,1]²`. -/
theorem stabneg_uniform_of {n : ℕ} (hn : 2 ≤ n) {F : (Fin n → ℂ) × ℝ × ℝ → Fin (n - 1) → ℂ} (hF : ContDiff ℝ 1 F)
    (hreg : ∀ a, IsRegularPolygon a → ∀ q, F (a, q) = 0)
    (hker : ∀ a, IsRegularPolygon a → ∀ q ∈ Set.Icc (0 : ℝ) 1 ×ˢ Set.Icc (0 : ℝ) 1,
      ∃ L : (Fin n → ℂ) →L[ℝ] (Fin (n - 1) → ℂ), HasFDerivAt (fun a => F (a, q)) L a ∧
        ∀ v, L v = 0 ↔ ∃ c : ℂ, v = fun j => c * a j)
    (hzero : ∀ a, a ≠ 0 → ∀ q ∈ Set.Icc (0 : ℝ) 1 ×ˢ Set.Icc (0 : ℝ) 1, F (a, q) = 0 → IsRegularPolygon a) :
    ∃ C : ℝ, 0 < C ∧ ∀ p ∈ stabK n, ∃ b, IsRegularPolygon b ∧ ‖p.1 - b‖ ≤ C * ‖F p‖ := by
  refine (stabK_isCompact n).induction_on (p := fun T => ∃ C : ℝ, 0 < C ∧ ∀ p ∈ T, ∃ b, IsRegularPolygon b ∧
    ‖p.1 - b‖ ≤ C * ‖F p‖) ?_ ?_ ?_ ?_
  · exact ⟨1, one_pos, fun p hp => absurd hp (Set.notMem_empty p)⟩
  · rintro T T' hT ⟨C, hC, h⟩
    exact ⟨C, hC, fun p hp => h p (hT hp)⟩
  · rintro T T' ⟨C, hC, h⟩ ⟨C', -, h'⟩
    refine ⟨max C C', lt_max_of_lt_left hC, ?_⟩
    rintro p (hp | hp)
    · obtain ⟨b, hb, hb'⟩ := h p hp
      exact ⟨b, hb, hb'.trans (mul_le_mul_of_nonneg_right (le_max_left _ _) (norm_nonneg _))⟩
    · obtain ⟨b, hb, hb'⟩ := h' p hp
      exact ⟨b, hb, hb'.trans (mul_le_mul_of_nonneg_right (le_max_right _ _) (norm_nonneg _))⟩
  · rintro ⟨a, q⟩ ⟨h1, hq⟩
    have ha : a ≠ 0 := by
      rintro rfl
      simp at h1
    obtain ⟨C, hC, hev⟩ : ∃ C : ℝ, 0 < C ∧ ∀ᶠ p in 𝓝 (a, q), ∃ b, IsRegularPolygon b ∧ ‖p.1 - b‖ ≤ C * ‖F p‖ := by
      by_cases hr : IsRegularPolygon a
      · obtain ⟨L, hL, hL'⟩ := hker a hr q hq
        exact stabneg_local_regular hn hF hreg hr hL hL'
      · -- `F` is bounded away from `0`, and the distance to a fixed regular polygon is bounded
        have h2 : 0 < ‖F (a, q)‖ := norm_pos_iff.2 fun h => hr (hzero a ha q hq h)
        obtain ⟨b, hb⟩ := stab_exists_regular hn
        have hc1 : ContinuousAt (fun p : (Fin n → ℂ) × ℝ × ℝ => ‖F p‖) (a, q) := hF.continuous.norm.continuousAt
        have hc2 : ContinuousAt (fun p : (Fin n → ℂ) × ℝ × ℝ => ‖p.1 - b‖) (a, q) := by fun_prop
        refine ⟨(‖a - b‖ + 1) / (‖F (a, q)‖ / 2), by positivity, ?_⟩
        filter_upwards [hc1.eventually_const_lt (half_lt_self h2), hc2.eventually_lt_const (lt_add_one ‖a - b‖)]
          with p hp1 hp2
        refine ⟨b, hb, ?_⟩
        rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity)]
        exact mul_le_mul hp2.le hp1.le (by positivity) (by positivity)
    exact ⟨_, mem_nhdsWithin_of_mem_nhds hev, C, hC, fun p hp => hp⟩

/-! ### The estimate for the family `Ψ` -/

/-- The family `Ψ(a; β, s)` as a map of all variables. -/
noncomputable def stabnegF (n : ℕ) (p : (Fin n → ℂ) × ℝ × ℝ) : Fin (n - 1) → ℂ :=
  sysMap (stabnegG (n - 1) p.2.1 p.2.2) p.1

/-- `Ψ` is smooth in all variables (it is a polynomial in the real coordinates). -/
theorem stabneg_F_contDiff (n : ℕ) : ContDiff ℝ 1 (stabnegF n) := by
  rw [contDiff_pi]
  intro i
  unfold stabnegF sysMap sys
  refine ContDiff.sum fun j _ => ?_
  have h1 : ContDiff ℝ 1 (fun p : (Fin n → ℂ) × ℝ × ℝ => p.1 j) := by fun_prop
  have hβ : ContDiff ℝ 1 (fun p : (Fin n → ℂ) × ℝ × ℝ => p.2.1) := contDiff_fst.comp contDiff_snd
  have hs : ContDiff ℝ 1 (fun p : (Fin n → ℂ) × ℝ × ℝ => p.2.2) := contDiff_snd.comp contDiff_snd
  have h2 : ContDiff ℝ 1 (fun p : (Fin n → ℂ) × ℝ × ℝ => Complex.normSq (p.1 j)) := by
    simp only [Complex.normSq_apply]
    have hr := Complex.reCLM.contDiff.comp h1
    have hi := Complex.imCLM.contDiff.comp h1
    exact (hr.mul hr).add (hi.mul hi)
  have h3 : ContDiff ℝ 1 (fun p : (Fin n → ℂ) × ℝ × ℝ =>
      stabnegG (n - 1) p.2.1 p.2.2 (i + 1) (Complex.normSq (p.1 j))) := by
    unfold stabnegG
    exact ContDiff.sum fun l _ => (contDiff_const.mul ((hs.pow _).mul ((contDiff_const.sub hs).pow _))).mul
      ((h2.pow _).mul ((hβ.add ((contDiff_const.sub hβ).mul h2)).pow _))
  exact (h1.pow _).mul (Complex.ofRealCLM.contDiff.comp h3)

/-- The uniform estimate for `Ψ` on `S × [0,1]²`. -/
theorem stabneg_uniform {n : ℕ} (hn : 2 ≤ n) :
    ∃ C : ℝ, 0 < C ∧ ∀ p ∈ stabK n, ∃ b, IsRegularPolygon b ∧ ‖p.1 - b‖ ≤ C * ‖stabnegF n p‖ := by
  refine stabneg_uniform_of hn (stabneg_F_contDiff n) ?_ ?_ ?_
  · intro a ha q
    funext i
    exact stab_sys_regular ha _ (by omega) (by have := i.2; omega)
  · -- Lemma 8.1 of the paper
    rintro a ha ⟨β, s⟩ ⟨⟨hβ0, hβ1⟩, hs0, hs1⟩
    obtain ⟨-, L, hL, hker, -⟩ := nondegenerate hn (g := stabnegG (n - 1) β s)
      (g' := fun k y => (stabnegP (n - 1) β s k).derivative.eval y)
      (fun k _ _ y hy => (stabneg_G_deriv _ hβ0 hβ1 hs0 hs1 k hy).1)
      (fun k _ _ y hy => stabneg_G_pos _ hβ0 hβ1 hs0 hs1 k hy)
      (fun k _ _ y hy => (stabneg_G_deriv _ hβ0 hβ1 hs0 hs1 k hy).2) ha
    exact ⟨L, hL, hker⟩
  · rintro a ha ⟨β, s⟩ ⟨⟨hβ0, hβ1⟩, hs0, hs1⟩ h
    refine stabneg_regular_of_zero hn hβ0 hβ1 hs0 hs1 ha fun k hk1 hk2 => ?_
    have h1 : sys (stabnegG (n - 1) β s) (k - 1 + 1) a = 0 := congrFun h ⟨k - 1, by omega⟩
    rwa [Nat.sub_add_cancel hk1] at h1

/-! ### Proof of the theorem -/

/-- The chart `x = ‖x‖ a`, `D = 1 + H + ‖x‖²`, `β = (1+H)/D`, `c = ‖x‖²/D²`, `s = c/(1+c)`, for `H ≥ -1`.  By `stabneg_E_eq` the
components of `Ψ` are at most as large as the normalised components of `E`. -/
theorem stabneg_chart {n : ℕ} {H : ℝ} (hH : -1 ≤ H) {x : Fin n → ℂ} (hx : x ≠ 0) :
    ∃ p ∈ stabK n, (∀ j, x j = (enorm2 x : ℂ) * p.1 j) ∧ ∀ k, k ≤ n - 1 →
      Complex.normSq (sys (stabnegG (n - 1) p.2.1 p.2.2) k p.1) ≤
        Complex.normSq (E n H k x) / (enorm2 x ^ (2 * k) * (1 + H + enorm2 x ^ 2) ^ (2 * (n - 1 - k))) := by
  have hρ := stab_enorm2_pos hx
  have hρ0 : (enorm2 x : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 hρ.ne'
  have hH1 : 0 ≤ 1 + H := by linarith
  obtain ⟨D, hD⟩ : ∃ D, D = 1 + H + enorm2 x ^ 2 := ⟨_, rfl⟩
  have hD0 : 0 < D := by rw [hD]; positivity
  obtain ⟨c, hc⟩ : ∃ c, c = (enorm2 x / D) ^ 2 := ⟨_, rfl⟩
  have hc0 : 0 ≤ c := by rw [hc]; positivity
  have hs : 1 - c / (1 + c) = (1 + c)⁻¹ := by field_simp; ring
  have hxa : ∀ j, x j = (enorm2 x : ℂ) * ((enorm2 x : ℂ)⁻¹ * x j) := fun j => (mul_inv_cancel_left₀ hρ0 _).symm
  rw [← hD]
  refine ⟨(fun j => (enorm2 x : ℂ)⁻¹ * x j, (1 + H) / D, c / (1 + c)), ⟨?_, ⟨by positivity, ?_⟩, by positivity, ?_⟩, hxa,
    fun k hk => ?_⟩
  · simp only [map_mul, map_inv₀, Complex.normSq_ofReal, ← Finset.mul_sum]
    rw [← stab_enorm2_sq, ← sq]
    exact inv_mul_cancel₀ (by positivity)
  · exact (div_le_one hD0).2 (by rw [hD]; linarith [sq_nonneg (enorm2 x)])
  · exact (div_le_one (by positivity)).2 (by linarith)
  · have h1 := stabneg_E_eq hk (H := H) (ρ := enorm2 x) (β := (1 + H) / D) (s := c / (1 + c)) hD0.ne'
      (by field_simp; ring) (by field_simp; rw [hD]; ring) (by rw [hs, ← hc]; rfl) (fun j => (enorm2 x : ℂ)⁻¹ * x j)
    simp only [← hxa] at h1
    have h2 := congrArg Complex.normSq h1
    rw [map_mul, map_mul, Complex.normSq_ofReal, Complex.normSq_ofReal, hs, ← pow_add] at h2
    have h3 : (1 + c)⁻¹ ^ ((n - 1 - k) / 2 + (n - 1 - k) / 2) ≤ 1 :=
      pow_le_one₀ (by positivity) (inv_le_one_of_one_le₀ (by linarith))
    rw [le_div_iff₀ (by positivity)]
    refine (Eq.trans ?_ h2.symm).trans_le (mul_le_of_le_one_left (Complex.normSq_nonneg _) h3)
    ring

/-- **The stability estimate of Theorem 1.5(i) of the paper**, for the whole range `H ≥ -1`: there is a constant `C`, which depends only
on `n`, such that for all `H ≥ -1` and all `x ≠ 0` there is a regular `n`-gon `y` whose distance from `x` is at most `C ‖x‖` times the
normalised size of `(E_1, …, E_{n-1})`. -/
theorem stability_of_ge_neg_one {n : ℕ} (hn : 2 ≤ n) : ∃ C : ℝ, 0 < C ∧ ∀ H : ℝ, -1 ≤ H → ∀ x : Fin n → ℂ, x ≠ 0 →
    ∃ y : Fin n → ℂ, IsRegularPolygon y ∧ enorm2 (fun j => x j - y j) ≤ C * enorm2 x *
      √(∑ k ∈ Icc 1 (n - 1), Complex.normSq (E n H k x) /
        (enorm2 x ^ (2 * k) * (1 + H + enorm2 x ^ 2) ^ (2 * (n - 1 - k)))) := by
  obtain ⟨C, hC, h⟩ := stabneg_uniform hn
  have hn0 : (0 : ℝ) < n := Nat.cast_pos.2 (by omega)
  refine ⟨√n * C, mul_pos (Real.sqrt_pos.2 hn0) hC, fun H hH x hx => ?_⟩
  obtain ⟨p, hp, hxp, hE⟩ := stabneg_chart hH hx
  obtain ⟨b, hb, hpb⟩ := h p hp
  have hρ := stab_enorm2_pos hx
  have hD : 0 ≤ 1 + H + enorm2 x ^ 2 := by linarith [sq_nonneg (enorm2 x)]
  refine ⟨fun j => (enorm2 x : ℂ) * b j, stab_regular_mul hb (Complex.ofReal_ne_zero.2 hρ.ne'), ?_⟩
  have hF : ‖stabnegF n p‖ ≤ √(∑ k ∈ Icc 1 (n - 1), Complex.normSq (E n H k x) /
      (enorm2 x ^ (2 * k) * (1 + H + enorm2 x ^ 2) ^ (2 * (n - 1 - k)))) := by
    refine (pi_norm_le_iff_of_nonneg (Real.sqrt_nonneg _)).2 fun i => Real.le_sqrt_of_sq_le ?_
    have hi : (i : ℕ) + 1 ∈ Icc 1 (n - 1) := Finset.mem_Icc.2 ⟨by omega, by have := i.2; omega⟩
    rw [← Complex.normSq_eq_norm_sq]
    refine (hE (i + 1) (Finset.mem_Icc.1 hi).2).trans ?_
    exact Finset.single_le_sum (f := fun k => Complex.normSq (E n H k x) /
      (enorm2 x ^ (2 * k) * (1 + H + enorm2 x ^ 2) ^ (2 * (n - 1 - k)))) (fun k _ =>
        div_nonneg (Complex.normSq_nonneg _) (mul_nonneg (pow_nonneg hρ.le _) (pow_nonneg hD _))) hi
  have e1 : enorm2 (fun j => x j - (enorm2 x : ℂ) * b j) = enorm2 x * enorm2 (p.1 - b) := by
    rw [← stab_enorm2_mul hρ.le]
    congr 1
    funext j
    rw [Pi.sub_apply, mul_sub, ← hxp]
  rw [e1]
  calc enorm2 x * enorm2 (p.1 - b) ≤ enorm2 x * (√n * (C * ‖stabnegF n p‖)) :=
        mul_le_mul_of_nonneg_left ((stab_enorm2_le _).trans
          (mul_le_mul_of_nonneg_left hpb (Real.sqrt_nonneg _))) hρ.le
    _ = √n * C * enorm2 x * ‖stabnegF n p‖ := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left hF (by positivity)

end NR
