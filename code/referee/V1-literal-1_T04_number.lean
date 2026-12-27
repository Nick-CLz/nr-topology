import NRConjecture.Literal
import Mathlib.Data.Set.Card

/-! Test 4: the statements about the number of solutions (`theorem_1_5_i_number`, `theorem_1_5_last`, `theorem_1_5_ii`).
"The number of solutions modulo rotation" is here the cardinality of the set of all classes `{u x : |u| = 1}` of solutions `x` of
norm `ρ`; only the statements of the file `Literal` are used, no definition or lemma of the project. -/

open Finset

abbrev EC (n : ℕ) := EuclideanSpace ℂ (Fin n)

/-- the sum of Theorem 1.1 is constant on the unit circle -/
def Const (n : ℕ) (H : ℝ) (x : EC n) : Prop := ∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c

/-- labelled regular `n`-gon -/
def Reg {n : ℕ} (x : EC n) : Prop :=
  ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
    x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)

/-- the solutions of norm `ρ` -/
def SolSet (n : ℕ) (H ρ : ℝ) : Set (EC n) := {x | ‖x‖ = ρ ∧ Const n H x}

/-- the class of `x` modulo rotation -/
def orb {n : ℕ} (x : EC n) : Set (EC n) := {y | ∃ u : ℂ, ‖u‖ = 1 ∧ y = u • x}

/-- the solutions of norm `ρ` modulo rotation -/
def Classes (n : ℕ) (H ρ : ℝ) : Set (Set (EC n)) := orb '' SolSet n H ρ

theorem self_mem_orb {n : ℕ} (x : EC n) : x ∈ orb x := ⟨1, by simp, by simp⟩

/-- the classes form a partition: two classes with a common element are equal -/
theorem orb_eq {n : ℕ} {x y : EC n} (h : y ∈ orb x) : orb y = orb x := by
  obtain ⟨u, hu, rfl⟩ := h
  have hu0 : u ≠ 0 := norm_ne_zero_iff.1 (by rw [hu]; exact one_ne_zero)
  ext w
  constructor
  · rintro ⟨v, hv, rfl⟩; exact ⟨v * u, by rw [norm_mul, hu, hv, one_mul], by rw [smul_smul]⟩
  · rintro ⟨v, hv, rfl⟩
    exact ⟨v * u⁻¹, by rw [norm_mul, norm_inv, hu, hv, inv_one, one_mul], by rw [smul_smul, inv_mul_cancel_right₀ hu0]⟩

/-- a class consists of solutions of the same norm (so the number of classes is the number of solutions modulo rotation) -/
theorem orb_subset {n : ℕ} {H ρ : ℝ} {x : EC n} (hx : x ∈ SolSet n H ρ) : orb x ⊆ SolSet n H ρ := by
  rintro _ ⟨u, hu, rfl⟩
  have hu0 : u ≠ 0 := norm_ne_zero_iff.1 (by rw [hu]; exact one_ne_zero)
  refine ⟨by rw [norm_smul, hu, one_mul]; exact hx.1, ?_⟩
  obtain ⟨c, hc⟩ := hx.2
  refine ⟨c, fun z hz => ?_⟩
  rw [← hc (z * u⁻¹) (by rw [norm_mul, norm_inv, hu, hz, inv_one, one_mul])]
  refine Finset.sum_congr rfl fun j _ => ?_
  have : z - (u • x) j = u * (z * u⁻¹ - x j) := by
    simp only [PiLp.smul_apply, smul_eq_mul]; field_simp
  rw [this, norm_mul, hu, one_mul]

/-- The formula of the file `Literal` says exactly: there are finitely many classes, and their number is `N`. -/
theorem system_iff {n : ℕ} {H ρ : ℝ} {N : ℕ} :
    (∃ S : Finset (EC n), S.card = N ∧ (∀ x ∈ S, ‖x‖ = ρ ∧ Const n H x) ∧
      ∀ y : EC n, ‖y‖ = ρ → Const n H y → ∃! x, x ∈ S ∧ ∃ u : ℂ, ‖u‖ = 1 ∧ y = u • x) ↔
    (Classes n H ρ).Finite ∧ (Classes n H ρ).ncard = N := by
  classical
  constructor
  · rintro ⟨S, hS, h1, h2⟩
    have hinj : Set.InjOn orb (S : Set (EC n)) := by
      intro x hx y hy hxy
      have h3 : y ∈ orb x := hxy ▸ self_mem_orb y
      obtain ⟨w, -, hw⟩ := h2 y (h1 y hy).1 (h1 y hy).2
      exact (hw x ⟨hx, h3⟩).trans (hw y ⟨hy, 1, by simp, by simp⟩).symm
    have himg : Classes n H ρ = orb '' (S : Set (EC n)) := by
      apply Set.Subset.antisymm
      · rintro _ ⟨y, hy, rfl⟩
        obtain ⟨x, ⟨hx, hu⟩, -⟩ := h2 y hy.1 hy.2
        exact ⟨x, hx, (orb_eq hu).symm⟩
      · rintro _ ⟨x, hx, rfl⟩; exact ⟨x, h1 x hx, rfl⟩
    rw [himg]
    exact ⟨S.finite_toSet.image _, by rw [hinj.ncard_image, Set.ncard_coe_finset, hS]⟩
  · rintro ⟨hf, hN⟩
    have hrep : ∀ O : Set (EC n), ∃ x : EC n, O ∈ Classes n H ρ → x ∈ SolSet n H ρ ∧ orb x = O := by
      intro O
      by_cases h : O ∈ Classes n H ρ
      · obtain ⟨x, hx, h⟩ := h; exact ⟨x, fun _ => ⟨hx, h⟩⟩
      · exact ⟨0, fun h' => absurd h' h⟩
    choose f hf' using hrep
    have hinj : Set.InjOn f (Classes n H ρ) := fun O hO O' hO' h => by
      rw [← (hf' O hO).2, ← (hf' O' hO').2, h]
    refine ⟨(hf.image f).toFinset, ?_, ?_, ?_⟩
    · rw [← Set.ncard_eq_toFinset_card _ (hf.image f), hinj.ncard_image, hN]
    · intro x hx
      obtain ⟨O, hO, rfl⟩ := (hf.image f).mem_toFinset.1 hx
      exact (hf' O hO).1
    · intro y hy1 hy2
      have hO : orb y ∈ Classes n H ρ := ⟨y, ⟨hy1, hy2⟩, rfl⟩
      refine ⟨f (orb y), ⟨(hf.image f).mem_toFinset.2 ⟨_, hO, rfl⟩, ?_⟩, ?_⟩
      · have : y ∈ orb (f (orb y)) := by rw [(hf' _ hO).2]; exact self_mem_orb y
        exact this
      · rintro x ⟨hx, hu⟩
        obtain ⟨O, hO', rfl⟩ := (hf.image f).mem_toFinset.1 hx
        have h3 : orb y = orb (f O) := orb_eq hu
        rw [h3, (hf' O hO').2]

/-- **Theorem 1.3(i)/1.5(i), the number**: there are exactly `(n-1)!` solutions of norm `ρ` modulo rotation. -/
theorem number_of_classes {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : -1 ≤ H) {ρ : ℝ} (hρ : 0 < ρ) :
    (Classes n H ρ).Finite ∧ (Classes n H ρ).ncard = (n - 1).factorial :=
  system_iff.1 (NR.Literal.theorem_1_5_i_number hn hH hρ)

/-- the solutions of norm `ρ` are the labelled regular `n`-gons of norm `ρ`, for every `n ≥ 2` and `H ≥ -1` -/
theorem solSet_eq {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : -1 ≤ H) {ρ : ℝ} (hρ : 0 < ρ) : SolSet n H ρ = {x | ‖x‖ = ρ ∧ Reg x} := by
  ext x
  refine and_congr_right fun hx => ?_
  have hx0 : x.ofLp ≠ 0 := fun h => by
    have : x = 0 := by ext j; simpa using congrFun h j
    rw [this, norm_zero] at hx; exact hρ.ne hx
  have h := NR.Literal.theorem_1_5_i_nondegenerate hn hH (fun _ _ => rfl) hx0
  exact h.1.symm.trans h.2.1

/-- the classes of the labelled regular `n`-gons of norm `ρ`: their number is `(n-1)!` (Theorem 1.3(i)) -/
theorem number_of_polygons {n : ℕ} (hn : 2 ≤ n) {ρ : ℝ} (hρ : 0 < ρ) :
    (orb '' {x : EC n | ‖x‖ = ρ ∧ Reg x}).ncard = (n - 1).factorial := by
  rw [← solSet_eq hn (H := 0) (by norm_num) hρ]
  exact (number_of_classes hn (by norm_num) hρ).2

/-- **Theorem 1.5, last sentence**, with the number of classes -/
theorem last_sentence {n : ℕ} (hn : 3 ≤ n) (H : ℝ) :
    (∀ ρ : ℝ, 0 < ρ → (Classes n H ρ).Finite ∧ (Classes n H ρ).ncard = (n - 1).factorial) ↔ -1 ≤ H := by
  rw [← NR.Literal.theorem_1_5_last hn H]
  exact forall_congr' fun ρ => forall_congr' fun _ => system_iff.symm

/-- the formula in `theorem_1_5_ii` for even `n` says exactly: there are infinitely many classes -/
theorem infinite_iff {n : ℕ} {H ρ : ℝ} :
    (∀ S : Finset (EC n), ∃ y : EC n, ‖y‖ = ρ ∧ Const n H y ∧ ¬ ∃ x ∈ S, ∃ u : ℂ, ‖u‖ = 1 ∧ y = u • x) ↔ (Classes n H ρ).Infinite := by
  classical
  constructor
  · intro h hf
    obtain ⟨S, -, -, hS⟩ := system_iff.2 ⟨hf, rfl⟩
    obtain ⟨y, h1, h2, h3⟩ := h S
    obtain ⟨x, ⟨hx, hu⟩, -⟩ := hS y h1 h2
    exact h3 ⟨x, hx, hu⟩
  · intro hinf S
    by_contra! h
    refine hinf ((S.finite_toSet.image orb).subset ?_)
    rintro _ ⟨y, hy, rfl⟩
    obtain ⟨x, hx, hu⟩ := h y hy.1 hy.2
    exact ⟨x, hx, (orb_eq hu).symm⟩

/-- **Theorem 1.5(ii)** in terms of classes; the condition on `ρ` alone, `ρ = √(n(-1-H))` -/
theorem part_ii {n : ℕ} (hn : 3 ≤ n) {H : ℝ} (hH : H < -1) :
    (∃ x ∈ SolSet n H √(n * (-1 - H)), ¬ Reg x) ∧ (Even n → (Classes n H √(n * (-1 - H))).Infinite) := by
  have h0 : 0 < (n : ℝ) * (-1 - H) := mul_pos (by exact_mod_cast (by omega : 0 < n)) (by linarith)
  obtain ⟨⟨x, h1, h2, h3⟩, h4⟩ := NR.Literal.theorem_1_5_ii hn hH (Real.sqrt_pos.2 h0) (Real.sq_sqrt h0.le)
  exact ⟨⟨x, ⟨h1, h2⟩, h3⟩, fun he => infinite_iff.1 (h4 he)⟩

/-- the hypotheses of `theorem_1_5_ii` can be satisfied: `n = 4`, `H = -2`, `ρ = 2` -/
example : (Classes 4 (-2) 2).Infinite :=
  infinite_iff.1 ((NR.Literal.theorem_1_5_ii (n := 4) (by norm_num) (H := -2) (ρ := 2) (by norm_num) (by norm_num) (by norm_num)).2 (by decide))

/-- small case: for `n = 2` there is one class, for `n = 3` there are two (the two orientations of the triangle) -/
example : (Classes 2 0 1).ncard = 1 := (number_of_classes (n := 2) le_rfl (by norm_num) one_pos).2
example : (Classes 3 0 1).ncard = 2 := (number_of_classes (n := 3) (by norm_num) (by norm_num) one_pos).2

#print axioms number_of_classes
#print axioms number_of_polygons
#print axioms last_sentence
#print axioms part_ii
