import NRConjecture.Literal

/-! Test 3: Theorem 1.2 in the words of the paper, derived from the statements of the file `Literal` only.

The paper: `φ : [0, m²] → ℝ` is continuous on `[0, m²]` and `m` times differentiable on `(0, m²)`, `(-1)^j φ^(j) ≥ 0` on `(0, m²)`
for `j = 0, …, m`.  Here the derivatives are given as functions `d 0 = φ, d 1, …, d m` on the open interval with
`HasDerivAt (d j) (d (j+1) y) y` for `j < m`; this is the most literal reading and it does not mention `iteratedDeriv`. -/

open Finset

/-- on the open interval `iteratedDeriv j φ` is the `j`-th function of the chain of derivatives -/
theorem iter_eq {m : ℕ} {φ : ℝ → ℝ} {d : ℕ → ℝ → ℝ} {I : Set ℝ} (hI : IsOpen I) (h0 : Set.EqOn φ (d 0) I)
    (hd : ∀ j < m, ∀ y ∈ I, HasDerivAt (d j) (d (j + 1) y) y) : ∀ j ≤ m, Set.EqOn (iteratedDeriv j φ) (d j) I := by
  intro j
  induction j with
  | zero => intro _ y hy; rw [iteratedDeriv_zero]; exact h0 hy
  | succ j ih =>
    intro hj y hy
    have h := ih (by omega)
    rw [iteratedDeriv_succ]
    have : iteratedDeriv j φ =ᶠ[nhds y] d j := Filter.eventuallyEq_of_mem (hI.mem_nhds hy) h
    rw [this.deriv_eq]
    exact (hd j (by omega) y hy).deriv

/-- **Theorem 1.2 in the words of the paper.**  `φ` is a function on the closed interval only; `≥ 0` for the complex number on the left
means: real and nonnegative (the order of `ℂ` in Mathlib).  -/
theorem thm12_paper {n : ℕ} (hn : 2 ≤ n) (φ : Set.Icc (0 : ℝ) (((n - 1 : ℕ) : ℝ) ^ 2) → ℝ) (hc : Continuous φ) (d : ℕ → ℝ → ℝ)
    (h0 : ∀ y : Set.Icc (0 : ℝ) (((n - 1 : ℕ) : ℝ) ^ 2), (y : ℝ) ∈ Set.Ioo (0 : ℝ) (((n - 1 : ℕ) : ℝ) ^ 2) → d 0 y = φ y)
    (hd : ∀ j < n - 1, ∀ y ∈ Set.Ioo (0 : ℝ) (((n - 1 : ℕ) : ℝ) ^ 2), HasDerivAt (d j) (d (j + 1) y) y)
    (hs : ∀ j ≤ n - 1, ∀ y ∈ Set.Ioo (0 : ℝ) (((n - 1 : ℕ) : ℝ) ^ 2), 0 ≤ (-1) ^ j * d j y)
    (hk : ∀ k ∈ Icc (-((n - 1 : ℕ) : ℤ)) ((n - 1 : ℕ) : ℤ), (k : ℝ) ^ 2 ∈ Set.Icc (0 : ℝ) (((n - 1 : ℕ) : ℝ) ^ 2)) (θ : ℝ) :
    (∃ s : ℝ, 0 ≤ s ∧ ∑ k ∈ (Icc (-((n - 1 : ℕ) : ℤ)) ((n - 1 : ℕ) : ℤ)).attach,
      (((1 - |((k : ℤ) : ℝ)| / n) * φ ⟨((k : ℤ) : ℝ) ^ 2, hk k k.2⟩ : ℝ) : ℂ) * Complex.exp (Complex.I * ((k : ℤ) : ℂ) * θ) = (s : ℂ)) ∧
    ((∀ y ∈ Set.Ioo (0 : ℝ) (((n - 1 : ℕ) : ℝ) ^ 2), 0 < (-1) ^ (n - 1) * d (n - 1) y) →
      ∃ s : ℝ, 0 < s ∧ ∑ k ∈ (Icc (-((n - 1 : ℕ) : ℤ)) ((n - 1 : ℕ) : ℤ)).attach,
      (((1 - |((k : ℤ) : ℝ)| / n) * φ ⟨((k : ℤ) : ℝ) ^ 2, hk k k.2⟩ : ℝ) : ℂ) * Complex.exp (Complex.I * ((k : ℤ) : ℂ) * θ) = (s : ℂ)) := by
  classical
  -- extend `φ` by `0`
  let ψ : ℝ → ℝ := fun y => if h : y ∈ Set.Icc (0 : ℝ) (((n - 1 : ℕ) : ℝ) ^ 2) then φ ⟨y, h⟩ else 0
  have hψ : ∀ y (h : y ∈ Set.Icc (0 : ℝ) (((n - 1 : ℕ) : ℝ) ^ 2)), ψ y = φ ⟨y, h⟩ := fun y h => dite_eq_left h
  have hψc : ContinuousOn ψ (Set.Icc 0 (((n - 1 : ℕ) : ℝ) ^ 2)) := by
    rw [continuousOn_iff_continuous_domRestrict]
    have : Set.domRestrict (Set.Icc (0 : ℝ) (((n - 1 : ℕ) : ℝ) ^ 2)) ψ = φ := by
      funext y; exact hψ y.1 y.2
    rw [this]; exact hc
  have h0' : Set.EqOn ψ (d 0) (Set.Ioo (0 : ℝ) (((n - 1 : ℕ) : ℝ) ^ 2)) := fun y hy => by
    rw [hψ y (Set.Ioo_subset_Icc_self hy)]; exact (h0 ⟨y, Set.Ioo_subset_Icc_self hy⟩ hy).symm
  have hit := iter_eq isOpen_Ioo h0' hd
  have hD : ∀ j < n - 1, ∀ y ∈ Set.Ioo (0 : ℝ) (((n - 1 : ℕ) : ℝ) ^ 2), DifferentiableAt ℝ (iteratedDeriv j ψ) y := by
    intro j hj y hy
    have : iteratedDeriv j ψ =ᶠ[nhds y] d j := Filter.eventuallyEq_of_mem (isOpen_Ioo.mem_nhds hy) (hit j hj.le)
    exact this.differentiableAt_iff.2 (hd j hj y hy).differentiableAt
  have hS : ∀ j ≤ n - 1, ∀ y ∈ Set.Ioo (0 : ℝ) (((n - 1 : ℕ) : ℝ) ^ 2), 0 ≤ (-1) ^ j * iteratedDeriv j ψ y := by
    intro j hj y hy; rw [hit j hj hy]; exact hs j hj y hy
  have key : ∑ k ∈ (Icc (-((n - 1 : ℕ) : ℤ)) ((n - 1 : ℕ) : ℤ)).attach,
      (((1 - |((k : ℤ) : ℝ)| / n) * φ ⟨((k : ℤ) : ℝ) ^ 2, hk k k.2⟩ : ℝ) : ℂ) * Complex.exp (Complex.I * ((k : ℤ) : ℂ) * θ) =
      ∑ k ∈ Icc (-((n - 1 : ℕ) : ℤ)) ((n - 1 : ℕ) : ℤ), (((1 - |(k : ℝ)| / n) * ψ ((k : ℝ) ^ 2) : ℝ) : ℂ) *
        Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I) := by
    rw [← Finset.sum_attach (Icc (-((n - 1 : ℕ) : ℤ)) ((n - 1 : ℕ) : ℤ))]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [hψ _ (hk k k.2)]
    congr 2
    push_cast; ring
  rw [key]
  exact ⟨NR.Literal.theorem_1_2 hn rfl hψc hD hS θ,
    fun hpos => NR.Literal.theorem_1_2_strict hn rfl hψc hD hS (fun y hy => by rw [hit _ le_rfl hy]; exact hpos y hy) θ⟩

/-- the numbers `k²`, `|k| ≤ m`, lie in the interval -/
theorem sq_mem (m : ℕ) : ∀ k ∈ Icc (-(m : ℤ)) (m : ℤ), (k : ℝ) ^ 2 ∈ Set.Icc (0 : ℝ) ((m : ℝ) ^ 2) := by
  intro k hk
  rw [Finset.mem_Icc] at hk
  have h1 : (-(m : ℝ)) ≤ k := by exact_mod_cast hk.1
  have h2 : (k : ℝ) ≤ m := by exact_mod_cast hk.2
  exact ⟨by positivity, by nlinarith⟩

/-- the order of `ℂ` -/
example (z : ℂ) : (∃ s : ℝ, 0 ≤ s ∧ z = (s : ℂ)) ↔ 0 ≤ z.re ∧ z.im = 0 := by
  constructor
  · rintro ⟨s, h, rfl⟩; exact ⟨by simpa using h, by simp⟩
  · rintro ⟨h1, h2⟩; exact ⟨z.re, h1, Complex.ext (by simp) (by simp [h2])⟩

/-- the hypotheses can be satisfied, also those of the strict form: `φ(y) = e^{-y}` -/
theorem iter_exp (j : ℕ) : iteratedDeriv j (fun y : ℝ => Real.exp (-y)) = fun y => (-1) ^ j * Real.exp (-y) := by
  induction j with
  | zero => funext y; simp
  | succ j ih =>
    rw [iteratedDeriv_succ, ih]
    funext y
    have : HasDerivAt (fun y : ℝ => (-1) ^ j * Real.exp (-y)) ((-1) ^ j * (Real.exp (-y) * (-1))) y :=
      ((Real.hasDerivAt_exp (-y)).comp y (hasDerivAt_neg y)).const_mul _
    rw [this.deriv]; ring

example {n : ℕ} (hn : 2 ≤ n) (θ : ℝ) : ∃ s : ℝ, 0 < s ∧ ∑ k ∈ Icc (-((n - 1 : ℕ) : ℤ)) ((n - 1 : ℕ) : ℤ),
    (((1 - |(k : ℝ)| / n) * Real.exp (-(k : ℝ) ^ 2) : ℝ) : ℂ) * Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I) = (s : ℂ) := by
  have hsq : ∀ j : ℕ, ((-1 : ℝ) ^ j) * (-1) ^ j = 1 := fun j => by rw [← mul_pow]; simp
  refine NR.Literal.theorem_1_2_strict hn rfl (φ := fun y => Real.exp (-y)) (by fun_prop) (fun j _ y _ => ?_) (fun j _ y _ => ?_)
    (fun y _ => ?_) θ
  · rw [iter_exp]; fun_prop
  · rw [iter_exp]; simp only; rw [← mul_assoc, hsq, one_mul]; positivity
  · rw [iter_exp]; simp only; rw [← mul_assoc, hsq, one_mul]; positivity

/-- the boundary case of the weak form: `φ = 1` gives the Fejér kernel, which vanishes at `θ = 2π/n`; so `≥ 0` cannot be improved -/
example (θ : ℝ) {n : ℕ} (hn : 2 ≤ n) : ∃ s : ℝ, 0 ≤ s ∧ ∑ k ∈ Icc (-((n - 1 : ℕ) : ℤ)) ((n - 1 : ℕ) : ℤ),
    (((1 - |(k : ℝ)| / n) * 1 : ℝ) : ℂ) * Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I) = (s : ℂ) := by
  refine NR.Literal.theorem_1_2 hn rfl (φ := fun _ => 1) (by fun_prop) (fun j _ y _ => ?_) (fun j _ y _ => ?_) θ
  · have : iteratedDeriv j (fun _ : ℝ => (1 : ℝ)) = fun _ => if j = 0 then 1 else 0 := funext fun _ => iteratedDeriv_const ..
    rw [this]; fun_prop
  · rw [iteratedDeriv_const]; split_ifs with h
    · subst h; simp
    · simp

#print axioms thm12_paper
