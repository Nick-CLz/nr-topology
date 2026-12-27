import NRConjecture.Literal

/-! V2, test 2: Theorem 1.6 and Proposition 8.5 in the wording of the paper, derived from `NR.Literal` -/

open Finset

/-- the paper: "x_1, ..., x_n are, in some order, the vertices of a regular n-gon of positive radius centred at the origin" -/
def Reg {n : ℕ} (x : Fin n → ℂ) : Prop := ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
  x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)

/-- the class of the functions `g_k` in Theorem 1.6: functions `[0,∞) → [0,∞)`, given here as functions on the subtype,
nondecreasing, `C¹`, positive on `(0,∞)` -/
structure Cls (g : Set.Ici (0 : ℝ) → Set.Ici (0 : ℝ)) : Prop where
  mono : Monotone g
  c1 : ContDiffOn ℝ 1 (fun y => ((g (Set.projIci 0 y) : Set.Ici (0 : ℝ)) : ℝ)) (Set.Ici 0)
  pos : ∀ y : Set.Ici (0 : ℝ), 0 < (y : ℝ) → 0 < ((g y : Set.Ici (0 : ℝ)) : ℝ)

/-- the system of the paper, `𝓔_k(x) = ∑_j x_j^k g_k(|x_j|²)`, with `g_k : [0,∞) → [0,∞)`, `k = i + 1`, `i : Fin (n-1)` -/
noncomputable def Sys {n : ℕ} (g : Fin (n - 1) → Set.Ici (0 : ℝ) → Set.Ici (0 : ℝ)) (x : Fin n → ℂ) (i : Fin (n - 1)) : ℂ :=
  ∑ j, x j ^ ((i : ℕ) + 1) * (((g i ⟨‖x j‖ ^ 2, Set.mem_Ici.2 (sq_nonneg _)⟩ : Set.Ici (0 : ℝ)) : ℝ) : ℂ)

/-- Theorem 1.6(i) literally: functions on `[0,∞)` with values in `[0,∞)`, indexed by `1, …, n-1`. -/
theorem paper_1_6_i {n : ℕ} (hn : 2 ≤ n) (hn4 : n ≤ 4) (g : Fin (n - 1) → Set.Ici (0 : ℝ) → Set.Ici (0 : ℝ)) (hg : ∀ i, Cls (g i))
    (x : Fin n → ℂ) (hx : x ≠ 0) : (∀ i, Sys g x i = 0) ↔ Reg x := by
  classical
  let G : ℕ → ℝ → ℝ := fun k y => if h : k - 1 < n - 1 then ((g ⟨k - 1, h⟩ (Set.projIci 0 y) : Set.Ici (0 : ℝ)) : ℝ) else 1
  have hG : ∀ k (h1 : 1 ≤ k) (h2 : k ≤ n - 1) y, G k y = ((g ⟨k - 1, by omega⟩ (Set.projIci 0 y) : Set.Ici (0 : ℝ)) : ℝ) := by
    intro k h1 h2 y
    simp only [G]
    rw [dite_eq_left (by omega : k - 1 < n - 1)]
  have key := NR.Literal.theorem_1_6_i hn hn4 (g := G)
    (fun k h1 h2 y hy => by
      rw [hG k h1 h2]
      exact (hg _).pos _ (by rw [Set.projIci_of_mem (Set.mem_Ici.2 hy.le)]; exact hy))
    (fun k h1 h2 a ha b hb hab => by
      rw [hG k h1 h2, hG k h1 h2]
      exact (hg _).mono (Set.monotone_projIci hab)) hx
  unfold Reg
  rw [← key]
  constructor
  · intro h k h1 h2
    have := h ⟨k - 1, by omega⟩
    simp only [Sys] at this
    rw [← this]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [hG k h1 h2, Set.projIci_of_mem (Set.mem_Ici.2 (sq_nonneg _))]
    simp only [Nat.sub_add_cancel h1]
  · intro h i
    have := h (i + 1) (by omega) (by omega)
    simp only [Sys]
    rw [← this]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [hG (i + 1) (by omega) (by omega), Set.projIci_of_mem (Set.mem_Ici.2 (sq_nonneg _))]
    simp

/-- a polynomial with nonnegative coefficients is nondecreasing and nonnegative on `[0,∞)`; if it is not `0`, it is positive on `(0,∞)` -/
theorem poly_mono (q : Polynomial ℝ) (hq : ∀ i, 0 ≤ q.coeff i) : MonotoneOn (fun y => q.eval y) (Set.Ici 0) := by
  intro a ha b hb hab
  simp only [Polynomial.eval_eq_sum_range]
  exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (pow_le_pow_left₀ ha hab i) (hq i)

theorem poly_nonneg (q : Polynomial ℝ) (hq : ∀ i, 0 ≤ q.coeff i) (y : ℝ) (hy : 0 ≤ y) : 0 ≤ q.eval y := by
  rw [Polynomial.eval_eq_sum_range]
  exact Finset.sum_nonneg fun i _ => mul_nonneg (hq i) (pow_nonneg hy i)

theorem poly_pos (q : Polynomial ℝ) (hq : ∀ i, 0 ≤ q.coeff i) (h0 : q ≠ 0) (y : ℝ) (hy : 0 < y) : 0 < q.eval y := by
  rw [Polynomial.eval_eq_sum_range]
  refine Finset.sum_pos' (fun i _ => mul_nonneg (hq i) (pow_nonneg hy.le i)) ⟨q.natDegree, by simp, ?_⟩
  exact mul_pos (lt_of_le_of_ne (hq _) (Ne.symm (by simpa using h0))) (pow_pos hy _)

theorem poly_contDiff (q : Polynomial ℝ) : ContDiff ℝ 1 (fun y => q.eval y) := by
  simp only [Polynomial.eval_eq_sum_range]
  exact ContDiff.sum fun i _ => contDiff_const.mul (contDiff_id.pow i)

/-- so the systems of Theorem 1.6(ii) and Proposition 8.5 belong to the class of Theorem 1.6 -/
theorem poly_class (q : Polynomial ℝ) (hq : ∀ i, 0 ≤ q.coeff i) (h0 : q ≠ 0) :
    MonotoneOn (fun y => q.eval y) (Set.Ici 0) ∧ ContDiffOn ℝ 1 (fun y => q.eval y) (Set.Ici 0) ∧
      (∀ y, 0 ≤ y → 0 ≤ q.eval y) ∧ ∀ y, 0 < y → 0 < q.eval y :=
  ⟨poly_mono q hq, (poly_contDiff q).contDiffOn, poly_nonneg q hq, poly_pos q hq h0⟩

/-- Theorem 1.6(ii) as in the paper, with the remark that `x ≠ 0` and that the system is one of those considered there. -/
theorem paper_1_6_ii {n : ℕ} (hn : 5 ≤ n) : ∃ g : Fin (n - 1) → Polynomial ℝ,
    (∀ i, (∀ l, 0 ≤ (g i).coeff l) ∧ 0 < (g i).eval 0 ∧ MonotoneOn (fun y => (g i).eval y) (Set.Ici 0) ∧
      ContDiffOn ℝ 1 (fun y => (g i).eval y) (Set.Ici 0) ∧ (∀ y, 0 ≤ y → 0 ≤ (g i).eval y) ∧ ∀ y, 0 < y → 0 < (g i).eval y) ∧
    ∃ x : Fin n → ℂ, x ≠ 0 ∧ Function.Injective x ∧ (∀ i : Fin (n - 1), ∑ j, x j ^ ((i : ℕ) + 1) * (((g i).eval (‖x j‖ ^ 2) : ℝ) : ℂ) = 0) ∧
      ¬ Reg x := by
  obtain ⟨g, x, h1, h2, h3, h4⟩ := NR.Literal.theorem_1_6_ii hn
  refine ⟨fun i => g (i + 1), fun i => ?_, x, ?_, ?_, fun i => h3 _ (by omega) (by omega), h4⟩
  · obtain ⟨a, b⟩ := h1 (i + 1) (by omega) (by omega)
    exact ⟨a, b, poly_class _ a (fun h => by dsimp only at h; rw [h] at b; simp at b)⟩
  · intro h0
    exact h2 ⟨0, by omega⟩ ⟨1, by omega⟩ (by simp) (by rw [h0]; rfl)
  · intro a b hab
    by_contra h
    exact h2 a b h hab

/-- "exactly for n ≤ 4" -/
theorem paper_1_6_dichotomy {n : ℕ} (hn : 2 ≤ n) : (∀ g : ℕ → ℝ → ℝ,
    (∀ k, 1 ≤ k → k ≤ n - 1 → ContDiffOn ℝ 1 (g k) (Set.Ici 0) ∧ MonotoneOn (g k) (Set.Ici 0) ∧ (∀ y, 0 ≤ y → 0 ≤ g k y) ∧
      ∀ y, 0 < y → 0 < g k y) → ∀ x : Fin n → ℂ, x ≠ 0 →
    ((∀ k, 1 ≤ k → k ≤ n - 1 → ∑ j, x j ^ k * ((g k (‖x j‖ ^ 2) : ℝ) : ℂ) = 0) ↔ Reg x)) ↔ n ≤ 4 := by
  constructor
  · intro h
    by_contra hn5
    obtain ⟨g, x, h1, h2, h3, h4⟩ := NR.Literal.theorem_1_6_ii (n := n) (by omega)
    refine h4 ((h (fun k y => (g k).eval y) (fun k hk hk' => ?_) x ?_).1 h3)
    · obtain ⟨a, b⟩ := h1 k hk hk'
      obtain ⟨c1, c2, c3, c4⟩ := poly_class (g k) a (fun h => by rw [h] at b; simp at b)
      exact ⟨c2, c1, c3, c4⟩
    · intro h0
      exact h2 ⟨0, by omega⟩ ⟨1, by omega⟩ (by simp) (by rw [h0]; rfl)
  · intro hn4 g hg x hx
    exact NR.Literal.theorem_1_6_i hn hn4 (fun k h1 h2 => (hg k h1 h2).2.2.2) (fun k h1 h2 => (hg k h1 h2).2.1) hx

/-- the hypotheses of Theorem 1.6(i) can be satisfied: g_k = 1, and the regular polygon is a zero -/
example : (∀ k, 1 ≤ k → k ≤ 4 - 1 → ∑ j : Fin 4, (fun j : Fin 4 => (1 : ℂ) * Complex.exp (((0 + 2 * Real.pi * ((j : ℕ) : ℝ) / (4 : ℕ) : ℝ) : ℂ) * Complex.I)) j ^ k *
    (((fun _ _ => 1 : ℕ → ℝ → ℝ) k (‖(fun j : Fin 4 => (1 : ℂ) * Complex.exp (((0 + 2 * Real.pi * ((j : ℕ) : ℝ) / (4 : ℕ) : ℝ) : ℂ) * Complex.I)) j‖ ^ 2) : ℝ) : ℂ) = 0) := by
  refine (NR.Literal.theorem_1_6_i (n := 4) (by norm_num) le_rfl (g := fun _ _ => 1) (fun _ _ _ _ _ => one_pos)
    (fun _ _ _ _ _ _ _ _ => le_rfl) ?_).2 ⟨1, 0, Equiv.refl _, one_pos, fun j => by simp⟩
  intro h
  have := congrFun h 0
  simp at this

/-- Proposition 8.5(i) with `deg` of a nonzero polynomial as `WithBot ℕ`, functions indexed by `Fin (n-1)` -/
theorem paper_8_5_i {n : ℕ} (hn : 2 ≤ n) (hn' : n ≤ 10) (g : Fin (n - 1) → Polynomial ℝ)
    (hg : ∀ i, g i ≠ 0 ∧ (∀ l, 0 ≤ (g i).coeff l) ∧ (g i).degree ≤ ((n - 1 - ((i : ℕ) + 1) : ℕ) : WithBot ℕ)) (x : Fin n → ℂ) (hx : x ≠ 0) :
    (∀ i : Fin (n - 1), ∑ j, x j ^ ((i : ℕ) + 1) * (((g i).eval (‖x j‖ ^ 2) : ℝ) : ℂ) = 0) ↔ Reg x := by
  classical
  let G : ℕ → Polynomial ℝ := fun k => if h : k - 1 < n - 1 then g ⟨k - 1, h⟩ else 1
  have hG : ∀ k (h1 : 1 ≤ k) (h2 : k ≤ n - 1), G k = g ⟨k - 1, by omega⟩ := by
    intro k h1 h2
    simp only [G]
    rw [dite_eq_left (by omega : k - 1 < n - 1)]
  have key := NR.Literal.proposition_8_5_i hn hn' G (fun k h1 h2 => by rw [hG k h1 h2]; exact (hg _).1)
    (fun k h1 h2 => by rw [hG k h1 h2]; exact (hg _).2.1)
    (fun k h1 h2 => by
      rw [hG k h1 h2]
      have := Polynomial.natDegree_le_of_degree_le (hg ⟨k - 1, by omega⟩).2.2
      simpa only [Nat.sub_add_cancel h1] using this) hx
  unfold Reg
  rw [← key]
  constructor
  · intro h k h1 h2
    have := h ⟨k - 1, by omega⟩
    rw [← this]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [hG k h1 h2]
    simp only [Nat.sub_add_cancel h1]
  · intro h i
    have := h (i + 1) (by omega) (by omega)
    rw [← this]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [hG (i + 1) (by omega) (by omega)]
    simp

/-- Proposition 8.5(ii): such a system, even with `g_k(0) > 0` -/
theorem paper_8_5_ii {n : ℕ} (hn : 45 ≤ n) : ∃ g : Fin (n - 1) → Polynomial ℝ,
    (∀ i, g i ≠ 0 ∧ (∀ l, 0 ≤ (g i).coeff l) ∧ (g i).degree ≤ ((n - 1 - ((i : ℕ) + 1) : ℕ) : WithBot ℕ) ∧ 0 < (g i).eval 0) ∧
    ∃ x : Fin n → ℂ, x ≠ 0 ∧ (∀ i : Fin (n - 1), ∑ j, x j ^ ((i : ℕ) + 1) * (((g i).eval (‖x j‖ ^ 2) : ℝ) : ℂ) = 0) ∧ ¬ Reg x := by
  obtain ⟨g, x, h1, h2, h3, h4⟩ := NR.Literal.proposition_8_5_ii hn
  refine ⟨fun i => g (i + 1), fun i => ?_, x, h2, fun i => h3 _ (by omega) (by omega), h4⟩
  obtain ⟨a, b, c⟩ := h1 (i + 1) (by omega) (by omega)
  refine ⟨fun h => ?_, a, Polynomial.degree_le_of_natDegree_le c, b⟩
  dsimp only at h
  rw [h] at b; simp at b

#print axioms paper_1_6_i
#print axioms paper_1_6_ii
#print axioms paper_1_6_dichotomy
#print axioms paper_8_5_i
#print axioms paper_8_5_ii
