import NRConjecture.Literal
import Mathlib.LinearAlgebra.Complex.Module
import Mathlib.LinearAlgebra.Determinant
import Mathlib.RingTheory.Norm.Transitivity
import Lean

/-! Test 8.
(a) "positive determinant on every complex complement of `ℂ x`" is not stronger than the same for one complement (for instance the
    orthogonal one, which the paper uses): pure linear algebra, without the project.
(b) the theorems of the file whose statements mention constants of the project (the header says that there are none);
(c) the Mathlib constants in the statements about the derivative and the stability. -/

open Module

theorem norm_complex (z : ℂ) : Algebra.norm ℝ z = Complex.normSq z := by
  have h : Algebra.leftMulMatrix Complex.basisOneI z = !![z.re, -z.im; z.im, z.re] := by
    ext i j
    rw [Algebra.leftMulMatrix_eq_repr_mul, Complex.coe_basisOneI_repr, Complex.coe_basisOneI]
    fin_cases i <;> fin_cases j <;> simp
  rw [Algebra.norm_eq_matrix_det Complex.basisOneI, h, Matrix.det_fin_two_of, Complex.normSq_apply]
  ring

/-- (a) If the real linear map `L` vanishes on `ℂ x` and has a positive determinant on ONE complex complement `range ψ₀` of `ℂ x`, then it
has a positive determinant on every complex complement `range ψ`. -/
theorem one_complement_suffices {n : ℕ} (hn : 1 ≤ n) (L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)) {x : Fin n → ℂ}
    (hL : ∀ c : ℂ, L (c • x) = 0) {ψ₀ ψ : (Fin (n - 1) → ℂ) →ₗ[ℂ] (Fin n → ℂ)} (h0 : Function.Injective ψ₀)
    (hx0 : x ∉ LinearMap.range ψ₀) (h : Function.Injective ψ) (hx : x ∉ LinearMap.range ψ)
    (hpos : 0 < LinearMap.det (L ∘ₗ ψ₀.restrictScalars ℝ)) : 0 < LinearMap.det (L ∘ₗ ψ.restrictScalars ℝ) := by
  -- `(v, c) ↦ ψ₀ v + c x` is an isomorphism
  let Φ : ((Fin (n - 1) → ℂ) × ℂ) →ₗ[ℂ] (Fin n → ℂ) := ψ₀.coprod (LinearMap.toSpanSingleton ℂ _ x)
  have hΦ : ∀ v c, Φ (v, c) = ψ₀ v + c • x := fun v c => by simp [Φ, LinearMap.toSpanSingleton_apply]
  have hinj : Function.Injective Φ := by
    rw [injective_iff_map_eq_zero]
    rintro ⟨v, c⟩ hvc
    rw [hΦ] at hvc
    have hc : c = 0 := by
      by_contra hne
      refine hx0 ⟨-(c⁻¹ • v), ?_⟩
      rw [map_neg, map_smul, eq_neg_of_add_eq_zero_left hvc, smul_neg, neg_neg, smul_smul, inv_mul_cancel₀ hne, one_smul]
    subst hc
    rw [zero_smul, add_zero] at hvc
    have : v = 0 := h0 (by rw [hvc, map_zero])
    rw [this]; rfl
  have hdim : finrank ℂ ((Fin (n - 1) → ℂ) × ℂ) = finrank ℂ (Fin n → ℂ) := by
    rw [Module.finrank_prod, finrank_fin_fun, finrank_fin_fun, finrank_self]; omega
  let e := LinearEquiv.ofInjectiveOfFinrankEq Φ hinj hdim
  have he : ∀ w, Φ (e.symm w) = w := fun w => e.apply_symm_apply w
  let A : (Fin (n - 1) → ℂ) →ₗ[ℂ] (Fin (n - 1) → ℂ) := LinearMap.fst ℂ (Fin (n - 1) → ℂ) ℂ ∘ₗ
    (e.symm : (Fin n → ℂ) →ₗ[ℂ] (Fin (n - 1) → ℂ) × ℂ) ∘ₗ ψ
  have hA : ∀ v, ψ v = ψ₀ (A v) + (e.symm (ψ v)).2 • x := fun v => by rw [← hΦ]; exact (he (ψ v)).symm
  have hAinj : Function.Injective A := by
    rw [injective_iff_map_eq_zero]
    intro v hv
    have h1 := hA v
    rw [hv, map_zero, zero_add] at h1
    obtain ⟨c, hcdef⟩ : ∃ c, c = (e.symm (ψ v)).2 := ⟨_, rfl⟩
    rw [← hcdef] at h1
    have hc : c = 0 := by
      by_contra hne
      exact hx ⟨c⁻¹ • v, by rw [map_smul, h1, smul_smul, inv_mul_cancel₀ hne, one_smul]⟩
    rw [hc, zero_smul] at h1
    exact h (by rw [h1, map_zero])
  have hdet : 0 < LinearMap.det (A.restrictScalars ℝ) := by
    rw [LinearMap.det_restrictScalars, norm_complex]
    refine Complex.normSq_pos.2 ?_
    have : IsUnit A := (LinearMap.isUnit_iff_ker_eq_bot A).2 (LinearMap.ker_eq_bot.2 hAinj)
    exact ((LinearMap.isUnit_iff_isUnit_det A).1 this).ne_zero
  have key : L ∘ₗ ψ.restrictScalars ℝ = (L ∘ₗ ψ₀.restrictScalars ℝ) ∘ₗ A.restrictScalars ℝ := by
    refine LinearMap.ext fun v => ?_
    change L (ψ v) = L (ψ₀ (A v))
    rw [hA v, map_add, hL, add_zero]
  rw [key, LinearMap.det_comp]
  exact mul_pos hpos hdet

#print axioms one_complement_suffices

open Lean Meta Elab Command

def modOf (env : Environment) (c : Name) : Name :=
  match env.getModuleIdxFor? c with
  | some i => env.header.moduleNames[i.toNat]!
  | none => `thisFile

-- (b)
run_cmd do
  let env ← getEnv
  let some idx := env.getModuleIdx? `NRConjecture.Literal | throwError "module not found"
  for n in env.header.moduleData[idx.toNat]!.constNames do
    if n.isInternal then continue
    let some ci := env.find? n | continue
    unless ci matches .thmInfo _ do continue
    let bad := ci.type.getUsedConstants.filter fun c => (`NRConjecture).isPrefixOf (modOf env c)
    if bad.size > 0 then logInfo m!"statement with constants of the project: {n}: {bad}"

-- (c)
run_cmd do
  let env ← getEnv
  for t in [``NR.Literal.theorem_1_5_i_nondegenerate, ``NR.Literal.theorem_1_5_i_stability, ``NR.Literal.theorem_1_2] do
    let some ci := env.find? t | throwError "missing"
    logInfo m!"{t}: {ci.type.getUsedConstants}"
