module

public import NRConjecture.Cone
public import Mathlib.Algebra.Polynomial.BigOperators
public import Mathlib.Analysis.Calculus.Deriv.Polynomial
public import Mathlib.Analysis.Calculus.IteratedDeriv.Defs
public import Mathlib.Analysis.Calculus.LocalExtr.Rolle

@[expose] public section

/-!
# The cosine sums of Theorem 1.2 of the paper

As in Section 4 of the paper, `φ` is interpolated at the nodes `m^2, (m-1)^2, …, 1, 0` by Newton's formula.  The mean value
theorem for divided differences (`cosine_mean_value`, by Rolle's theorem) gives the signs of the divided differences; so the
sequence `k ↦ φ (k^2)` lies in the cone of `Cone.lean` (`cosine_cone`), and the cosine sum is a combination with nonnegative
coefficients of the nonnegative polynomials of `Kernel.lean`.  The polynomial of highest order is a positive constant; this
gives the lower bound `cosine_sum_ge` and the strict inequality.
-/

open Finset

namespace NR

/-! ### Rolle's theorem, iterated -/

/-- A sequence that decreases on `0, …, j + 1`. -/
theorem cosine_antitone {z : ℕ → ℝ} {j : ℕ} (hz : ∀ i ≤ j, z (i + 1) < z i) {i k : ℕ} (hik : i ≤ k)
    (hk : k ≤ j + 1) : z k ≤ z i := by
  induction k, hik using Nat.le_induction with
  | base => exact le_rfl
  | succ k _ ih => exact (hz k (by omega)).le.trans (ih (by omega))

/-- **Rolle's theorem, iterated.**  Let `F 0` be continuous on `[a, b]`, let `F (i + 1)` be the derivative of `F i` on `(a, b)`
for `i ≤ j`, and let `F 0` have the `j + 2` zeros `z 0 > z 1 > … > z (j + 1)` in `[a, b]`.  Then `F (j + 1)` has a zero in the
open interval `(a, b)`. -/
theorem cosine_rolle (j : ℕ) : ∀ (F : ℕ → ℝ → ℝ) (a b : ℝ) (z : ℕ → ℝ), ContinuousOn (F 0) (Set.Icc a b) →
    (∀ i ≤ j, ∀ y ∈ Set.Ioo a b, HasDerivAt (F i) (F (i + 1) y) y) →
    (∀ i ≤ j, z (i + 1) < z i) → a ≤ z (j + 1) → z 0 ≤ b → (∀ i ≤ j + 1, F 0 (z i) = 0) →
    ∃ ξ ∈ Set.Ioo a b, F (j + 1) ξ = 0 := by
  induction j with
  | zero =>
    intro F a b z hc hF hz ha hb h0
    obtain ⟨ξ, hξ, h⟩ := exists_hasDerivAt_eq_zero (f := F 0) (f' := F 1) (hz 0 le_rfl)
      (hc.mono (Set.Icc_subset_Icc ha hb)) (by rw [h0 _ le_rfl, h0 0 (by omega)])
      (fun y hy => hF 0 le_rfl y (Set.Ioo_subset_Ioo ha hb hy))
    exact ⟨ξ, Set.Ioo_subset_Ioo ha hb hξ, h⟩
  | succ j ih =>
    intro F a b z hc hF hz ha hb h0
    -- a zero of the derivative between two neighbouring zeros
    have key : ∀ i, ∃ w, i ≤ j + 1 → w ∈ Set.Ioo (z (i + 1)) (z i) ∧ w ∈ Set.Ioo a b ∧ F 1 w = 0 := by
      intro i
      by_cases hi : i ≤ j + 1
      · have h1 : a ≤ z (i + 1) := ha.trans (cosine_antitone hz (by omega) le_rfl)
        have h2 : z i ≤ b := (cosine_antitone hz (Nat.zero_le i) (by omega)).trans hb
        obtain ⟨w, hw, h⟩ := exists_hasDerivAt_eq_zero (f := F 0) (f' := F 1) (hz i hi)
          (hc.mono (Set.Icc_subset_Icc h1 h2)) (by rw [h0 _ (by omega), h0 i (by omega)])
          (fun y hy => hF 0 (Nat.zero_le _) y (Set.Ioo_subset_Ioo h1 h2 hy))
        exact ⟨w, fun _ => ⟨hw, Set.Ioo_subset_Ioo h1 h2 hw, h⟩⟩
      · exact ⟨0, fun h => absurd h hi⟩
    choose w hw using key
    have hsub : Set.Icc (w (j + 1)) (w 0) ⊆ Set.Ioo a b := fun y hy =>
      ⟨(hw (j + 1) le_rfl).2.1.1.trans_le hy.1, hy.2.trans_lt (hw 0 (Nat.zero_le _)).2.1.2⟩
    obtain ⟨ξ, hξ, h⟩ := ih (fun i => F (i + 1)) (w (j + 1)) (w 0) w
      (fun y hy => (hF 1 (by omega) y (hsub hy)).continuousAt.continuousWithinAt)
      (fun i hi y hy => hF (i + 1) (by omega) y (hsub (Set.Ioo_subset_Icc_self hy)))
      (fun i hi => (hw (i + 1) (by omega)).1.2.trans (hw i (by omega)).1.1)
      le_rfl le_rfl (fun i hi => (hw i hi).2.2)
    exact ⟨ξ, hsub (Set.Ioo_subset_Icc_self hξ), h⟩

/-! ### The mean value theorem for divided differences -/

open Polynomial in
/-- The Newton polynomial `∏_{s<j} (ν s - X)` has degree at most `j` and the coefficient `(-1)^j` at `X^j`. -/
theorem cosine_newton_poly (ν : ℕ → ℝ) (j : ℕ) :
    (∏ s ∈ range j, (C (ν s) - X) : ℝ[X]).natDegree ≤ j ∧
      (∏ s ∈ range j, (C (ν s) - X) : ℝ[X]).coeff j = (-1) ^ j := by
  have h1 : ∀ s ∈ range j, (C (ν s) - X : ℝ[X]).natDegree ≤ 1 := fun s _ =>
    natDegree_sub_le_of_le ((natDegree_C _).le.trans zero_le_one) natDegree_X_le
  constructor
  · refine (natDegree_prod_le _ _).trans ((Finset.sum_le_sum h1).trans ?_)
    simp
  · have h2 := coeff_prod_of_natDegree_le (range j) (fun s => (C (ν s) - X : ℝ[X])) 1 h1
    rw [Finset.card_range, mul_one] at h2
    rw [h2, Finset.prod_congr rfl fun s _ => show (C (ν s) - X : ℝ[X]).coeff 1 = -1 by
      rw [coeff_sub, coeff_C_succ, coeff_X_one, zero_sub], Finset.prod_const, Finset.card_range]

open Polynomial in
/-- **Mean value theorem for divided differences.**  Let `ν 0 > ν 1 > … > ν (l + 1)`, let `φ` be continuous on
`[ν (l + 1), ν 0]` and `l + 1` times differentiable on the open interval, and let
`φ (ν i) = ∑_{j ≤ l+1} A j ∏_{s<j} (ν s - ν i)` for `i ≤ l + 1`, so that `A j = (-1)^j φ[ν 0, …, ν j]`.  Then
`φ^(l+1)(ξ) = (-1)^(l+1) (l+1)! A (l+1)` for some `ξ` in the open interval. -/
theorem cosine_mean_value {φ : ℝ → ℝ} {ν A : ℕ → ℝ} {l : ℕ} (hν : ∀ i ≤ l, ν (i + 1) < ν i)
    (hc : ContinuousOn φ (Set.Icc (ν (l + 1)) (ν 0)))
    (hd : ∀ i ≤ l, ∀ y ∈ Set.Ioo (ν (l + 1)) (ν 0), DifferentiableAt ℝ (iteratedDeriv i φ) y)
    (hA : ∀ i ≤ l + 1, φ (ν i) = ∑ j ∈ range (l + 2), A j * ∏ s ∈ range j, (ν s - ν i)) :
    ∃ ξ ∈ Set.Ioo (ν (l + 1)) (ν 0),
      iteratedDeriv (l + 1) φ ξ = (-1) ^ (l + 1) * ((l + 1).factorial : ℝ) * A (l + 1) := by
  -- the interpolation polynomial
  obtain ⟨P, hP⟩ : ∃ P : ℝ[X], P = ∑ j ∈ range (l + 2), C (A j) * ∏ s ∈ range j, (C (ν s) - X) := ⟨_, rfl⟩
  have hdeg : P.natDegree ≤ l + 1 := by
    rw [hP]
    refine natDegree_sum_le_of_forall_le _ _ fun j hj => ?_
    have hj' := Finset.mem_range.1 hj
    exact ((natDegree_C_mul_le _ _).trans (cosine_newton_poly ν j).1).trans (by omega)
  have hcoeff : P.coeff (l + 1) = (-1) ^ (l + 1) * A (l + 1) := by
    rw [hP, finsetSum_coeff, Finset.sum_eq_single (l + 1)]
    · rw [coeff_C_mul, (cosine_newton_poly ν (l + 1)).2, mul_comm]
    · intro j hj hjl
      have hj' := Finset.mem_range.1 hj
      rw [coeff_C_mul, coeff_eq_zero_of_natDegree_lt ((cosine_newton_poly ν j).1.trans_lt (by omega)), mul_zero]
    · intro h
      exact absurd (Finset.mem_range.2 (by omega)) h
  have heval : ∀ y, P.eval y = ∑ j ∈ range (l + 2), A j * ∏ s ∈ range j, (ν s - y) := by
    intro y
    rw [hP, eval_finsetSum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [eval_mul, eval_C, eval_prod]
    simp only [eval_sub, eval_C, eval_X]
  -- its derivative of order `l + 1` is a constant
  have htop : ∀ y, (derivative^[l + 1] P).eval y = (-1) ^ (l + 1) * ((l + 1).factorial : ℝ) * A (l + 1) := by
    intro y
    have h1 : (derivative^[l + 1] P).natDegree ≤ 0 :=
      (natDegree_iterate_derivative P (l + 1)).trans (by omega)
    rw [eq_C_of_natDegree_le_zero h1, eval_C, coeff_iterate_derivative, zero_add, Nat.descFactorial_self, hcoeff,
      nsmul_eq_mul]
    ring
  obtain ⟨ξ, hξ, h⟩ := cosine_rolle l (fun i y => iteratedDeriv i φ y - (derivative^[i] P).eval y) (ν (l + 1)) (ν 0) ν
    (by
      simp only [iteratedDeriv_zero, Function.iterate_zero, id]
      exact hc.sub fun y _ => (P.hasDerivAt y).continuousAt.continuousWithinAt)
    (fun i hi y hy => by
      have h1 := (hd i hi y hy).hasDerivAt.sub ((derivative^[i] P).hasDerivAt y)
      rw [← iteratedDeriv_succ, ← Function.iterate_succ_apply' derivative] at h1
      exact h1)
    hν le_rfl le_rfl
    (fun i hi => by
      simp only [iteratedDeriv_zero, Function.iterate_zero, id]
      rw [hA i hi, heval, sub_self])
  exact ⟨ξ, hξ, (sub_eq_zero.1 h).trans (htop ξ)⟩

/-! ### The table of divided differences at the nodes `k^2` -/

/-- The signed divided differences of `φ` at the nodes `k^2`: `cosineTable φ l a = (-1)^l φ[a^2, (a+1)^2, …, (a+l)^2]`. -/
noncomputable def cosineTable (φ : ℝ → ℝ) : ℕ → ℕ → ℝ
  | 0, a => φ ((a : ℝ) ^ 2)
  | l + 1, a => (cosineTable φ l a - cosineTable φ l (a + 1)) / (((a : ℝ) + l + 1) ^ 2 - (a : ℝ) ^ 2)

/-- The recursion for the table, without division. -/
theorem cosineTable_succ (φ : ℝ → ℝ) (l a : ℕ) :
    cosineTable φ (l + 1) a * (((a : ℝ) + l + 1) ^ 2 - (a : ℝ) ^ 2) = cosineTable φ l a - cosineTable φ l (a + 1) := by
  have h : ((a : ℝ) + l + 1) ^ 2 - (a : ℝ) ^ 2 ≠ 0 := by
    have h2 : (0 : ℝ) ≤ a := Nat.cast_nonneg a
    have h3 : (0 : ℝ) ≤ l := Nat.cast_nonneg l
    nlinarith [mul_nonneg h2 h3]
  rw [cosineTable, div_mul_cancel₀ _ h]

/-- Newton's formula from the top node `m^2` downwards. -/
theorem cosineTable_newton (φ : ℝ → ℝ) (m k : ℕ) (hk : k ≤ m) :
    φ ((k : ℝ) ^ 2) = ∑ j ∈ range (m + 1), cosineTable φ j (m - j) * nodeProd m j k :=
  newton_of_table (φ := fun k => φ ((k : ℝ) ^ 2)) (d := cosineTable φ) (fun _ => rfl) (cosineTable_succ φ) m k hk

/-- The mean value theorem for the table: `φ^(l+1)(ξ) = (-1)^(l+1) (l+1)! · cosineTable φ (l+1) a` for some `ξ` between
`a^2` and `(a+l+1)^2`. -/
theorem cosineTable_mean_value {φ : ℝ → ℝ} (l a : ℕ)
    (hc : ContinuousOn φ (Set.Icc ((a : ℝ) ^ 2) (((a + l + 1 : ℕ) : ℝ) ^ 2)))
    (hd : ∀ i ≤ l, ∀ y ∈ Set.Ioo ((a : ℝ) ^ 2) (((a + l + 1 : ℕ) : ℝ) ^ 2),
      DifferentiableAt ℝ (iteratedDeriv i φ) y) :
    ∃ ξ ∈ Set.Ioo ((a : ℝ) ^ 2) (((a + l + 1 : ℕ) : ℝ) ^ 2),
      iteratedDeriv (l + 1) φ ξ = (-1) ^ (l + 1) * ((l + 1).factorial : ℝ) * cosineTable φ (l + 1) a := by
  obtain ⟨m, hm⟩ : ∃ m, m = a + l + 1 := ⟨_, rfl⟩
  have e0 : ((m : ℝ) - ((0 : ℕ) : ℝ)) ^ 2 = ((a + l + 1 : ℕ) : ℝ) ^ 2 := by rw [hm, Nat.cast_zero, sub_zero]
  have e1 : ((m : ℝ) - ((l + 1 : ℕ) : ℝ)) ^ 2 = (a : ℝ) ^ 2 := by rw [hm]; push_cast; ring
  have h := cosine_mean_value (φ := φ) (ν := fun i => ((m : ℝ) - (i : ℝ)) ^ 2)
    (A := fun j => cosineTable φ j (m - j)) (l := l)
    (fun i hi => by
      have h1 : ((i + 1 : ℕ) : ℝ) ≤ m := by exact_mod_cast (by omega : i + 1 ≤ m)
      push_cast at h1 ⊢
      nlinarith)
    (by rw [e0, e1]; exact hc) (by rw [e0, e1]; exact hd)
    (fun i hi => by
      have h1 : ((m - i : ℕ) : ℝ) = (m : ℝ) - i := Nat.cast_sub (by omega)
      have h2 := cosineTable_newton φ m (m - i) (by omega)
      rw [h1] at h2
      rw [h2]
      symm
      refine (Finset.sum_congr rfl fun j _ => ?_).trans (Finset.sum_subset (Finset.range_subset_range.2 (by omega)) ?_)
      · unfold nodeProd
        rw [h1]
      · intro j _ hj
        have hj' : ¬ j < l + 2 := fun h => hj (Finset.mem_range.2 h)
        rw [nodeProd_eq_zero m j (m - i) (by omega) (by omega), mul_zero])
  rw [e0, e1] at h
  have e2 : m - (l + 1) = a := by omega
  simpa only [e2] using h

/-! ### Theorem 1.2 -/

/-- The values of `φ` at the end points of the interval are nonnegative, by continuity. -/
theorem cosine_nonneg_Icc {φ : ℝ → ℝ} {a b : ℝ} (hab : a < b) (hc : ContinuousOn φ (Set.Icc a b))
    (h : ∀ y ∈ Set.Ioo a b, 0 ≤ φ y) : ∀ y ∈ Set.Icc a b, 0 ≤ φ y := by
  have h1 : IsClosed (Set.Icc a b ∩ φ ⁻¹' Set.Ici 0) := hc.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Ici
  have h2 : closure (Set.Ioo a b) ⊆ Set.Icc a b ∩ φ ⁻¹' Set.Ici 0 :=
    closure_minimal (fun y hy => ⟨Set.Ioo_subset_Icc_self hy, h y hy⟩) h1
  rw [closure_Ioo hab.ne] at h2
  exact fun y hy => (h2 hy).2

/-- A signed divided difference of order `l + 1` is `(-1)^(l+1) φ^(l+1)(ξ) / (l+1)!` for some `ξ` in `(0, m^2)`. -/
theorem cosineTable_eq {m : ℕ} {φ : ℝ → ℝ} (hc : ContinuousOn φ (Set.Icc 0 ((m : ℝ) ^ 2)))
    (hd : ∀ j < m, ∀ y ∈ Set.Ioo 0 ((m : ℝ) ^ 2), DifferentiableAt ℝ (iteratedDeriv j φ) y)
    {l a : ℕ} (h : a + (l + 1) ≤ m) : ∃ ξ ∈ Set.Ioo 0 ((m : ℝ) ^ 2),
      cosineTable φ (l + 1) a = (-1) ^ (l + 1) * iteratedDeriv (l + 1) φ ξ / ((l + 1).factorial : ℝ) := by
  have h1 : (0 : ℝ) ≤ (a : ℝ) ^ 2 := by positivity
  have h2 : (((a + l + 1 : ℕ) : ℝ)) ^ 2 ≤ (m : ℝ) ^ 2 :=
    pow_le_pow_left₀ (Nat.cast_nonneg _) (by exact_mod_cast h) 2
  obtain ⟨ξ, hξ, e⟩ := cosineTable_mean_value l a (hc.mono (Set.Icc_subset_Icc h1 h2))
    (fun i hi y hy => hd i (by omega) y (Set.Ioo_subset_Ioo h1 h2 hy))
  refine ⟨ξ, Set.Ioo_subset_Ioo h1 h2 hξ, ?_⟩
  have h3 : ((l + 1).factorial : ℝ) ≠ 0 := Nat.cast_ne_zero.2 (Nat.factorial_ne_zero _)
  have h4 : ((-1 : ℝ) ^ (l + 1)) * (-1) ^ (l + 1) = 1 := by rw [← mul_pow]; norm_num
  rw [eq_div_iff h3, e]
  linear_combination (-(((l + 1).factorial : ℝ) * cosineTable φ (l + 1) a)) * h4

/-- All signed divided differences at the nodes `0, 1, 4, …, m^2` are nonnegative. -/
theorem cosineTable_nonneg {m : ℕ} (hm : 1 ≤ m) {φ : ℝ → ℝ} (hc : ContinuousOn φ (Set.Icc 0 ((m : ℝ) ^ 2)))
    (hd : ∀ j < m, ∀ y ∈ Set.Ioo 0 ((m : ℝ) ^ 2), DifferentiableAt ℝ (iteratedDeriv j φ) y)
    (hs : ∀ j ≤ m, ∀ y ∈ Set.Ioo 0 ((m : ℝ) ^ 2), 0 ≤ (-1) ^ j * iteratedDeriv j φ y) (l a : ℕ) (h : a + l ≤ m) :
    0 ≤ cosineTable φ l a := by
  cases l with
  | zero =>
    have hm0 : (0 : ℝ) < (m : ℝ) ^ 2 := by
      have : (0 : ℝ) < m := by exact_mod_cast hm
      positivity
    refine cosine_nonneg_Icc hm0 hc (fun y hy => ?_) _
      ⟨by positivity, pow_le_pow_left₀ (Nat.cast_nonneg _) (by exact_mod_cast h) 2⟩
    simpa only [pow_zero, one_mul, iteratedDeriv_zero] using hs 0 (Nat.zero_le m) y hy
  | succ l =>
    obtain ⟨ξ, hξ, e⟩ := cosineTable_eq hc hd h
    rw [e]
    exact div_nonneg (hs (l + 1) (by omega) ξ hξ) (Nat.cast_nonneg _)

/-- **Reduction to the discrete statement**: under the hypotheses of Theorem 1.2 the sequence `k ↦ φ (k^2)` lies in the cone. -/
theorem cosine_cone {m : ℕ} (hm : 1 ≤ m) {φ : ℝ → ℝ} (hc : ContinuousOn φ (Set.Icc 0 ((m : ℝ) ^ 2)))
    (hd : ∀ j < m, ∀ y ∈ Set.Ioo 0 ((m : ℝ) ^ 2), DifferentiableAt ℝ (iteratedDeriv j φ) y)
    (hs : ∀ j ≤ m, ∀ y ∈ Set.Ioo 0 ((m : ℝ) ^ 2), 0 ≤ (-1) ^ j * iteratedDeriv j φ y) :
    Cone m (fun k => φ ((k : ℝ) ^ 2)) :=
  cone_of_table (d := cosineTable φ) (fun _ => rfl) (cosineTable_succ φ) (cosineTable_nonneg hm hc hd hs)

/-- Shift of the summation index. -/
theorem cosine_sum_Icc (g : ℕ → ℝ) (M : ℕ) : ∑ k ∈ Icc 1 M, g k = ∑ k ∈ range M, g (k + 1) := by
  induction M with
  | zero => simp
  | succ M ih => rw [Finset.sum_Icc_succ_top (by omega), ih, Finset.sum_range_succ]

/-- The cosine sum of Theorem 1.2 in the notation of `Kernel.lean`, multiplied by `n = m + 1`. -/
theorem cosine_sum_eq (m : ℕ) (φ : ℝ → ℝ) (θ : ℝ) :
    cosPoly (fun k => ((m : ℝ) + 1 - k) * φ ((k : ℝ) ^ 2)) m θ =
      ((m : ℝ) + 1) * (φ 0 + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / (m + 1)) * φ ((k : ℝ) ^ 2) * Real.cos (k * θ)) := by
  have hm : (m : ℝ) + 1 ≠ 0 := by positivity
  rw [cosine_sum_Icc, cosPoly, mul_add, mul_left_comm, Finset.mul_sum _ _ ((m : ℝ) + 1)]
  congr 1
  · norm_num
  · congr 1
    refine Finset.sum_congr rfl fun k _ => ?_
    field_simp

/-- `∏_{i<m} (m - i)^2 = m!^2`. -/
theorem cosine_nodeProd_self (m : ℕ) : nodeProd m m 0 = (m.factorial : ℝ) ^ 2 := by
  rw [← Nat.descFactorial_self, Nat.descFactorial_eq_prod_range, Nat.cast_prod, ← Finset.prod_pow]
  refine Finset.prod_congr rfl fun i hi => ?_
  rw [Nat.cast_sub (Finset.mem_range.1 hi).le, Nat.cast_zero]
  ring

/-- **The quantitative form.**  The cosine sum is at least `m!^2 a_m`, where `a_m = (-1)^m φ[m^2, …, 1, 0]`; this is the constant
term `j = m` of the decomposition (12) of the paper. -/
theorem cosine_sum_ge {m : ℕ} (hm : 1 ≤ m) {φ : ℝ → ℝ} (hc : ContinuousOn φ (Set.Icc 0 ((m : ℝ) ^ 2)))
    (hd : ∀ j < m, ∀ y ∈ Set.Ioo 0 ((m : ℝ) ^ 2), DifferentiableAt ℝ (iteratedDeriv j φ) y)
    (hs : ∀ j ≤ m, ∀ y ∈ Set.Ioo 0 ((m : ℝ) ^ 2), 0 ≤ (-1) ^ j * iteratedDeriv j φ y) (θ : ℝ) :
    (m.factorial : ℝ) ^ 2 * cosineTable φ m 0 ≤
      φ 0 + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / (m + 1)) * φ ((k : ℝ) ^ 2) * Real.cos (k * θ) := by
  have h := newton_cosPoly_ge m (fun j => cosineTable φ j (m - j)) (fun k => φ ((k : ℝ) ^ 2))
    (fun j hj => cosineTable_nonneg hm hc hd hs j (m - j) (by omega)) (cosineTable_newton φ m) θ
  have hm0 : (0 : ℝ) < (m : ℝ) + 1 := by positivity
  rw [cosine_sum_eq, Nat.sub_self, mul_left_comm, cosine_nodeProd_self, mul_comm (cosineTable φ m 0)] at h
  exact le_of_mul_le_mul_left h hm0

/-- **Theorem 1.2**, `m = n - 1`: let `φ` be continuous on `[0, m²]` and `m` times differentiable on `(0, m²)` with
`(-1)^j φ^(j) ≥ 0` there for `0 ≤ j ≤ m`.  Then `φ(0) + 2 ∑_{k=1}^m (1 - k/n) φ(k²) cos(kθ) ≥ 0` for all `θ`. -/
theorem cosine_sum_nonneg {m : ℕ} (hm : 1 ≤ m) {φ : ℝ → ℝ} (hc : ContinuousOn φ (Set.Icc 0 ((m : ℝ) ^ 2)))
    (hd : ∀ j < m, ∀ y ∈ Set.Ioo 0 ((m : ℝ) ^ 2), DifferentiableAt ℝ (iteratedDeriv j φ) y)
    (hs : ∀ j ≤ m, ∀ y ∈ Set.Ioo 0 ((m : ℝ) ^ 2), 0 ≤ (-1) ^ j * iteratedDeriv j φ y) (θ : ℝ) :
    0 ≤ φ 0 + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / (m + 1)) * φ ((k : ℝ) ^ 2) * Real.cos (k * θ) :=
  (mul_nonneg (by positivity) (cosineTable_nonneg hm hc hd hs m 0 (by omega))).trans (cosine_sum_ge hm hc hd hs θ)

/-- **Theorem 1.2, the strict inequality.** -/
theorem cosine_sum_pos {m : ℕ} (hm : 1 ≤ m) {φ : ℝ → ℝ} (hc : ContinuousOn φ (Set.Icc 0 ((m : ℝ) ^ 2)))
    (hd : ∀ j < m, ∀ y ∈ Set.Ioo 0 ((m : ℝ) ^ 2), DifferentiableAt ℝ (iteratedDeriv j φ) y)
    (hs : ∀ j ≤ m, ∀ y ∈ Set.Ioo 0 ((m : ℝ) ^ 2), 0 ≤ (-1) ^ j * iteratedDeriv j φ y)
    (hpos : ∀ y ∈ Set.Ioo 0 ((m : ℝ) ^ 2), 0 < (-1) ^ m * iteratedDeriv m φ y) (θ : ℝ) :
    0 < φ 0 + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / (m + 1)) * φ ((k : ℝ) ^ 2) * Real.cos (k * θ) := by
  refine lt_of_lt_of_le (mul_pos (by positivity) ?_) (cosine_sum_ge hm hc hd hs θ)
  obtain ⟨l, rfl⟩ : ∃ l, m = l + 1 := ⟨m - 1, by omega⟩
  obtain ⟨ξ, hξ, e⟩ := cosineTable_eq hc hd (l := l) (a := 0) (by omega)
  rw [e]
  exact div_pos (hpos ξ hξ) (Nat.cast_pos.2 (Nat.factorial_pos _))

/-- The cosine sum of the last two theorems is literally the sum (2) of the paper: with `n = m + 1`
`∑_{|k|<n} (1 - |k|/n) φ(k²) e^{ikθ} = φ(0) + 2 ∑_{k=1}^m (1 - k/n) φ(k²) cos(kθ)`. -/
theorem cosine_sum_eq_exp (m : ℕ) (φ : ℝ → ℝ) (θ : ℝ) :
    ∑ k ∈ Finset.Ioo (-((m + 1 : ℕ) : ℤ)) ((m + 1 : ℕ) : ℤ),
      (((1 - |(k : ℝ)| / (m + 1)) * φ ((k : ℝ) ^ 2) : ℝ) : ℂ) * Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I) =
    ((φ 0 + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / (m + 1)) * φ ((k : ℝ) ^ 2) * Real.cos (k * θ) : ℝ) : ℂ) := by
  have hc : ∀ x : ℝ, Complex.exp ((x : ℂ) * Complex.I) + Complex.exp (((-x : ℝ) : ℂ) * Complex.I) =
      ((2 * Real.cos x : ℝ) : ℂ) := by
    intro x
    rw [Complex.ofReal_neg, Complex.exp_mul_I, Complex.exp_mul_I, Complex.cos_neg, Complex.sin_neg]
    push_cast
    ring
  rw [sum_Ioo_int, cosine_sum_Icc, Complex.ofReal_add, Finset.mul_sum, Complex.ofReal_sum]
  congr 1
  · norm_num
  · refine Finset.sum_congr rfl fun k _ => ?_
    have h1 : (((k + 1 : ℕ) : ℤ) : ℝ) = ((k + 1 : ℕ) : ℝ) := Int.cast_natCast _
    have h2 : ((-((k + 1 : ℕ) : ℤ) : ℤ) : ℝ) = -((k + 1 : ℕ) : ℝ) := by rw [Int.cast_neg, h1]
    have h3 : |((k + 1 : ℕ) : ℝ)| = ((k + 1 : ℕ) : ℝ) := abs_of_nonneg (Nat.cast_nonneg _)
    rw [h1, h2, abs_neg, h3, neg_sq, neg_mul, ← mul_add, hc, ← Complex.ofReal_mul]
    congr 1
    ring

end NR
