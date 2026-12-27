import NRConjecture.Literal
import Mathlib.LinearAlgebra.Determinant
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.InnerProductSpace.Projection.FiniteDimensional

/-! Test 6: what the paper says about the section, and whether it follows from the file `Literal`.

(a) the derivative on the orthogonal complement `(ℂ x)^⊥` (the formulation of Lemma 8.1), from the literal statement;
(b) `F(u x)_k = u^k F(x)_k` for `|u| = 1`: this makes `F` a section of `O(1) ⊕ … ⊕ O(n-1)`.  It is NOT part of a statement in `Literal`;
    here it is proved with lemmas of the project;
(c) for every real `H` (also `H < -1`): the zeros of `F` are the solutions.  In `Literal` this is stated for `H ≥ -1` only, but
    Theorem 1.5(ii) of the paper speaks of the zeros of the section for `H < -1`.  Proved here with lemmas of the project. -/

open Finset Module

noncomputable section

/-- labelled regular `n`-gon -/
def Reg {n : ℕ} (x : Fin n → ℂ) : Prop :=
  ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
    x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)

/-- the function of `theorem_1_5_i_nondegenerate` -/
def FF (n : ℕ) (H : ℝ) (x : Fin n → ℂ) (i : Fin (n - 1)) : ℂ :=
  (-1) ^ ((i : ℕ) + 1) * ((1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi),
      ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ (n - 1) : ℝ) : ℂ) *
        Complex.exp ((((i : ℕ) + 1 : ℕ) : ℂ) * t * Complex.I))

/-- (a) Lemma 8.1 for the section: at a zero `x` the restriction of the derivative to the orthogonal complement of `ℂ x`, written in an
arbitrary complex basis `b` of the complement, has a positive determinant.  `L` is the real derivative of `F` on `ℂ^n` with the
Euclidean norm. -/
theorem orthogonal_complement {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : -1 ≤ H) {x : EuclideanSpace ℂ (Fin n)} (hx : x ≠ 0)
    (h0 : FF n H x.ofLp = 0) :
    ∃ L : EuclideanSpace ℂ (Fin n) →L[ℝ] (Fin (n - 1) → ℂ), HasFDerivAt (fun y : EuclideanSpace ℂ (Fin n) => FF n H y.ofLp) L x ∧
      (∀ v, L v = 0 ↔ v ∈ Submodule.span ℂ {x}) ∧
      ∀ b : Basis (Fin (n - 1)) ℂ (Submodule.span ℂ {x})ᗮ, 0 < LinearMap.det
        ((L : EuclideanSpace ℂ (Fin n) →ₗ[ℝ] (Fin (n - 1) → ℂ)) ∘ₗ
          (((Submodule.span ℂ {x})ᗮ).subtype ∘ₗ (b.equivFun.symm : (Fin (n - 1) → ℂ) →ₗ[ℂ] _)).restrictScalars ℝ) := by
  have hx' : x.ofLp ≠ 0 := fun h => hx (by ext j; simpa using congrFun h j)
  obtain ⟨-, -, h⟩ := NR.Literal.theorem_1_5_i_nondegenerate hn hH (F := FF n H) (fun _ _ => rfl) hx'
  obtain ⟨L, hL, hker, hdet⟩ := h h0
  let ι : EuclideanSpace ℂ (Fin n) →L[ℝ] (Fin n → ℂ) := (PiLp.continuousLinearEquiv 2 ℝ (fun _ : Fin n => ℂ) : _ →L[ℝ] _)
  have hι : ∀ y, ι y = y.ofLp := fun y => rfl
  refine ⟨L.comp ι, ?_, fun v => ?_, fun b => ?_⟩
  · exact (show HasFDerivAt (FF n H) L (ι x) from hL).comp x ι.hasFDerivAt
  · rw [ContinuousLinearMap.comp_apply, hker, Submodule.mem_span_singleton]
    constructor
    · rintro ⟨c, hc⟩; exact ⟨c, by ext j; exact (congrFun hc j).symm⟩
    · rintro ⟨c, rfl⟩; exact ⟨c, rfl⟩
  · let e : EuclideanSpace ℂ (Fin n) →ₗ[ℂ] (Fin n → ℂ) := (WithLp.linearEquiv 2 ℂ (Fin n → ℂ) : _ →ₗ[ℂ] _)
    have he : Function.Injective e := (WithLp.linearEquiv 2 ℂ (Fin n → ℂ)).injective
    let ψ : (Fin (n - 1) → ℂ) →ₗ[ℂ] (Fin n → ℂ) :=
      e ∘ₗ (((Submodule.span ℂ {x})ᗮ).subtype ∘ₗ (b.equivFun.symm : (Fin (n - 1) → ℂ) →ₗ[ℂ] _))
    refine hdet ψ (he.comp ((Submodule.injective_subtype _).comp b.equivFun.symm.injective)) ?_
    rintro ⟨y, hy⟩
    have h1 : ((b.equivFun.symm y : (Submodule.span ℂ {x})ᗮ) : EuclideanSpace ℂ (Fin n)) = x := he hy
    have h2 : x ∈ (Submodule.span ℂ {x})ᗮ := by
      have := (b.equivFun.symm y).2
      rw [h1] at this; exact this
    have h3 := (Submodule.mem_orthogonal_singleton_iff_inner_right.1 h2)
    exact hx (inner_self_eq_zero.1 h3)

/-- a complex basis of the orthogonal complement with `n - 1` elements exists, so the last statement is not empty -/
example {n : ℕ} (hn : 2 ≤ n) {x : EuclideanSpace ℂ (Fin n)} (hx : x ≠ 0) : Nonempty (Basis (Fin (n - 1)) ℂ (Submodule.span ℂ {x})ᗮ) := by
  have h1 : finrank ℂ (Submodule.span ℂ {x})ᗮ = n - 1 := by
    have h2 := Submodule.finrank_add_finrank_orthogonal (Submodule.span ℂ {x})
    rw [finrank_span_singleton hx, finrank_euclideanSpace, Fintype.card_fin] at h2
    omega
  exact ⟨(finBasisOfFinrankEq ℂ _ h1)⟩

/-- the zeros exist: `x_j = exp(2πij/n)` is a zero of `F` for every `H ≥ -1` -/
example {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : -1 ≤ H) : ∃ x : Fin n → ℂ, x ≠ 0 ∧ FF n H x = 0 := by
  let x : Fin n → ℂ := fun j => ((1 : ℝ) : ℂ) * Complex.exp (((0 + 2 * Real.pi * ((j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)
  have hx : x ≠ 0 := fun h => by
    have h1 := congrFun h ⟨0, by omega⟩
    simp [x] at h1
  exact ⟨x, hx, (NR.Literal.theorem_1_5_i_nondegenerate hn hH (F := FF n H) (fun _ _ => rfl) hx).2.1.2 ⟨1, 0, 1, one_pos, fun j => rfl⟩⟩

theorem FF_eq (n : ℕ) (H : ℝ) (x : Fin n → ℂ) (i : Fin (n - 1)) : FF n H x i = NR.E n H (i + 1) x := by
  rw [NR.Literal.E_eq_integral H x (by omega) (by omega)]; rfl

/-- (b) the section property -/
theorem equivariance (n : ℕ) (H : ℝ) (x : Fin n → ℂ) {u : ℂ} (hu : ‖u‖ = 1) (i : Fin (n - 1)) :
    FF n H (u • x) i = u ^ ((i : ℕ) + 1) * FF n H x i := by
  rw [FF_eq, FF_eq]
  exact NR.sys_rotate _ _ x ((NR.Literal.norm_eq_one_iff u).1 hu)

/-- (c) the zeros of `F` are the solutions, for every real `H` -/
theorem zeros_iff (n : ℕ) (H : ℝ) (x : Fin n → ℂ) :
    FF n H x = 0 ↔ ∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c := by
  rw [NR.Literal.const_iff, NR.constOnCircle_iff_E]
  constructor
  · intro h k hk hk'
    have := congrFun h ⟨k - 1, by omega⟩
    rw [FF_eq] at this
    simpa [Nat.sub_add_cancel hk] using this
  · intro h; funext i; rw [FF_eq]; exact h _ (by omega) (by omega)

/-- **Theorem 1.5(ii) in the words of the paper**: the zeros of the section on the sphere of radius `ρ`, for `H < -1` -/
theorem part_ii_section {n : ℕ} (hn : 3 ≤ n) {H ρ : ℝ} (hH : H < -1) (hρ : 0 < ρ) (hρH : ρ ^ 2 = n * (-1 - H)) :
    (∃ x : EuclideanSpace ℂ (Fin n), ‖x‖ = ρ ∧ FF n H x.ofLp = 0 ∧ ¬ Reg x.ofLp) ∧
    (Even n → ∀ S : Finset (EuclideanSpace ℂ (Fin n)), ∃ y : EuclideanSpace ℂ (Fin n), ‖y‖ = ρ ∧ FF n H y.ofLp = 0 ∧
      ¬ ∃ x ∈ S, ∃ u : ℂ, ‖u‖ = 1 ∧ y = u • x) := by
  simp only [zeros_iff]
  exact NR.Literal.theorem_1_5_ii hn hH hρ hρH

#print axioms orthogonal_complement
#print axioms equivariance
#print axioms zeros_iff
#print axioms part_ii_section
