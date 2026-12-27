import NRConjecture.Literal

/-! Test 2: Theorems 1.1, 1.3(iii), 1.4.  The description of "regular n-gon" in the Lean file against the words of the paper
("x_1, ..., x_n are, in some order, the vertices of a regular n-gon of positive radius centred at the origin (for n = 2: x_2 = -x_1 ≠ 0)"). -/

open Finset

/-- the formula of the file `Literal` -/
def Reg {n : ℕ} (x : Fin n → ℂ) : Prop :=
  ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
    x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)

/-- the vertices of the regular `n`-gon with centre `0`, radius `r` and one vertex in the direction `t` -/
noncomputable def vertex (n : ℕ) (r t : ℝ) (l : Fin n) : ℂ :=
  (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((l : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)

/-- the vertices are pairwise different -/
theorem vertex_injective {n : ℕ} {r : ℝ} (hr : 0 < r) (t : ℝ) : Function.Injective (vertex n r t) := by
  intro a b hab
  have hn : 0 < n := a.pos
  have hn' : (n : ℝ) ≠ 0 := by positivity
  have hr' : (r : ℂ) ≠ 0 := by exact_mod_cast hr.ne'
  have h1 := mul_left_cancel₀ hr' hab
  rw [Complex.exp_eq_exp_iff_exists_int] at h1
  obtain ⟨q, hq⟩ := h1
  have h2 : ((t + 2 * Real.pi * ((a : ℕ) : ℝ) / n : ℝ) : ℂ) = ((t + 2 * Real.pi * ((b : ℕ) : ℝ) / n + q * (2 * Real.pi) : ℝ) : ℂ) := by
    have := mul_right_cancel₀ Complex.I_ne_zero (show _ * Complex.I = ((t + 2 * Real.pi * ((b : ℕ) : ℝ) / n + q * (2 * Real.pi) : ℝ) : ℂ) * Complex.I by
      rw [hq]; push_cast; ring)
    exact this
  have h3 : t + 2 * Real.pi * ((a : ℕ) : ℝ) / n = t + 2 * Real.pi * ((b : ℕ) : ℝ) / n + q * (2 * Real.pi) := by exact_mod_cast h2
  have hpi := Real.pi_pos
  have h4 : ((a : ℕ) : ℝ) = ((b : ℕ) : ℝ) + q * n := by
    field_simp at h3
    have : (2 * Real.pi) * (((a : ℕ) : ℝ) - (((b : ℕ) : ℝ) + q * n)) = 0 := by nlinarith
    rcases mul_eq_zero.1 this with h | h
    · exact absurd h (by positivity)
    · linarith
  have h5 : ((a : ℕ) : ℤ) = ((b : ℕ) : ℤ) + q * n := by exact_mod_cast h4
  have ha := a.2; have hb := b.2
  have hq0 : q = 0 := by
    rcases lt_trichotomy q 0 with h | h | h
    · have : q * n ≤ -n := by nlinarith
      omega
    · exact h
    · have : (n : ℤ) ≤ q * n := by nlinarith
      omega
  subst hq0
  ext; simp only [zero_mul, add_zero] at h5; exact_mod_cast h5

/-- the paper: the `x_j` are, in some order, the vertices of a regular `n`-gon with positive radius and centre `0`:
the points `x_j` are pairwise different and the set of the points is the set of the vertices -/
theorem reg_iff_set {n : ℕ} (x : Fin n → ℂ) :
    Reg x ↔ Function.Injective x ∧ ∃ r t : ℝ, 0 < r ∧ Set.range x = Set.range (vertex n r t) := by
  constructor
  · rintro ⟨r, t, σ, hr, h⟩
    have hx : x = vertex n r t ∘ σ := funext h
    refine ⟨hx ▸ (vertex_injective hr t).comp σ.injective, r, t, hr, ?_⟩
    rw [hx, Set.range_comp, σ.surjective.range_eq, Set.image_univ]
  · rintro ⟨hinj, r, t, hr, h⟩
    have h1 : ∀ j, ∃ l, vertex n r t l = x j := fun j => by
      have : x j ∈ Set.range (vertex n r t) := h ▸ Set.mem_range_self j
      exact this
    choose s hs using h1
    have hsi : Function.Injective s := fun a b hab => hinj (by rw [← hs a, ← hs b, hab])
    exact ⟨r, t, Equiv.ofBijective s (Finite.injective_iff_bijective.1 hsi), hr, fun j => (hs j).symm⟩

/-- the paper: "for n = 2: x_2 = -x_1 ≠ 0" -/
theorem reg_two (x : Fin 2 → ℂ) : Reg x ↔ x 1 = -x 0 ∧ x 0 ≠ 0 := by
  constructor
  · rintro ⟨r, t, σ, hr, h⟩
    have hr' : (r : ℂ) ≠ 0 := by exact_mod_cast hr.ne'
    refine ⟨?_, by rw [h]; exact mul_ne_zero hr' (Complex.exp_ne_zero _)⟩
    have hs : (σ 0 = 0 ∧ σ 1 = 1) ∨ (σ 0 = 1 ∧ σ 1 = 0) := by
      have h01 : σ 0 ≠ σ 1 := fun h => absurd (σ.injective h) (by decide)
      revert h01
      generalize σ 0 = a; generalize σ 1 = b
      revert a b; decide
    have key : Complex.exp (((t + 2 * Real.pi * ((1 : ℕ) : ℝ) / (2 : ℕ) : ℝ) : ℂ) * Complex.I) =
        -Complex.exp (((t + 2 * Real.pi * ((0 : ℕ) : ℝ) / (2 : ℕ) : ℝ) : ℂ) * Complex.I) := by
      have : (((t + 2 * Real.pi * ((1 : ℕ) : ℝ) / (2 : ℕ) : ℝ) : ℂ) * Complex.I) =
          (((t + 2 * Real.pi * ((0 : ℕ) : ℝ) / (2 : ℕ) : ℝ) : ℂ) * Complex.I) + Real.pi * Complex.I := by
        push_cast; ring
      rw [this, Complex.exp_add, Complex.exp_pi_mul_I]; ring
    rcases hs with ⟨h0, h1⟩ | ⟨h0, h1⟩
    · rw [h 0, h 1, h0, h1]
      simp only [Fin.val_zero, Fin.val_one] at key ⊢
      rw [key]; ring
    · rw [h 0, h 1, h0, h1]
      simp only [Fin.val_zero, Fin.val_one] at key ⊢
      rw [key]; ring
  · rintro ⟨h1, h0⟩
    refine ⟨‖x 0‖, Complex.arg (x 0), 1, norm_pos_iff.2 h0, fun j => ?_⟩
    have e : x 0 = (‖x 0‖ : ℂ) * Complex.exp (Complex.arg (x 0) * Complex.I) := (Complex.norm_mul_exp_arg_mul_I _).symm
    fin_cases j
    · simp
    · have : ((Complex.arg (x 0) + 2 * Real.pi * (((1 : Fin 2) : ℕ) : ℝ) / (2 : ℕ) : ℝ) : ℂ) * Complex.I =
          Complex.arg (x 0) * Complex.I + Real.pi * Complex.I := by
        push_cast; simp only [Fin.val_one, Nat.cast_one]; ring
      simp only [Fin.mk_one, Equiv.Perm.coe_one, id_eq, Fin.isValue]
      rw [this, Complex.exp_add, Complex.exp_pi_mul_I, h1]
      nth_rewrite 1 [e]
      ring

/-- the literal wording of Theorem 1.1, first statement, with the words of the paper on both sides -/
example {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : 0 ≤ H) {x : Fin n → ℂ} (hx : x ≠ 0) :
    (∀ z ∈ Metric.sphere (0 : ℂ) 1, ∀ w ∈ Metric.sphere (0 : ℂ) 1,
      ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = ∑ j, (H + ‖w - x j‖ ^ 2) ^ (n - 1)) ↔
    Function.Injective x ∧ ∃ r t : ℝ, 0 < r ∧ Set.range x = Set.range (vertex n r t) := by
  rw [← reg_iff_set]
  refine Iff.trans ?_ (NR.Literal.theorem_1_1 hn hH hx)
  constructor
  · intro h
    exact ⟨_, fun z hz => h z (by simpa using hz) 1 (by simp)⟩
  · rintro ⟨c, h⟩ z hz w hw
    rw [h z (by simpa using hz), h w (by simpa using hw)]

/-- the second statement of Theorem 1.1: the hypothesis `p > n - 1`, with the real number `n - 1` -/
example {n : ℕ} (hn : 2 ≤ n) {p : ℝ} (hp : ((n - 1 : ℕ) : ℝ) < p) {H : ℝ} (hH : 0 ≤ H) {x : Fin n → ℂ} (hx : x ≠ 0) :
    ¬ ∃ c : ℝ, ∀ z ∈ Metric.sphere (0 : ℂ) 1, ∑ j, (H + ‖z - x j‖ ^ 2) ^ p = c := by
  have h := NR.Literal.theorem_1_1_real_exponent hn (p := p) (by rw [Nat.cast_sub (by omega)] at hp; simpa using hp) hH hx
  simpa using h

/-- the bases of the real powers are nonnegative, so `Real.rpow` has its usual meaning -/
example {n : ℕ} {H : ℝ} (hH : 0 ≤ H) (x : Fin n → ℂ) (z : ℂ) (j : Fin n) : 0 ≤ H + ‖z - x j‖ ^ 2 := by positivity

/-- Theorem 1.3(iii) in the words of the paper: there is `η > 0` such that the first statement of Theorem 1.1 holds for all `H > -η`;
the bound may be used for every smaller `η` as well -/
example {n : ℕ} (hn : 2 ≤ n) : ∃ η : ℝ, 0 < η ∧ ∀ H : ℝ, -η < H → ∀ x : Fin n → ℂ, x ≠ 0 →
    ((∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c) ↔ Reg x) := NR.Literal.theorem_1_3_iii hn

/-- Theorem 1.4, `H ≥ -1`: both directions for a single `x`; and `H < -1`: there is a counterexample -/
example {n : ℕ} (hn : 3 ≤ n) {H : ℝ} (hH : H < -1) : ∃ x : Fin n → ℂ, x ≠ 0 ∧
    ¬ ((∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c) ↔ Reg x) := by
  by_contra! h
  exact absurd ((NR.Literal.theorem_1_4 hn H).1 h) (by linarith)

#print axioms reg_iff_set
