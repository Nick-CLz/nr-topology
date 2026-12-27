import NRConjecture.Literal
import Mathlib.LinearAlgebra.Complex.Module
import Mathlib.LinearAlgebra.Determinant
import Mathlib.RingTheory.AlgebraTower
import Mathlib.RingTheory.Norm.Transitivity
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.InnerProductSpace.Projection.FiniteDimensional

/-! Test 5: "nondegenerate zero of index +1" as the paper defines it, derived from `theorem_1_5_i_nondegenerate`.

The paper (after Lemma 8.1): "The determinant of a real linear map between complex vector spaces of the same dimension `m` is formed with
respect to the real bases `e_1, i e_1, …, e_m, i e_m` that belong to complex bases `e_1, …, e_m` of the two spaces."  The index of the zero is
the sign of the determinant of the restriction of the real derivative to the orthogonal complement of `ℂ x`. -/

open Finset Module

noncomputable section

/-- the real basis `e_1, i e_1, …, e_m, i e_m` which belongs to a complex basis `e_1, …, e_m` -/
abbrev realBasis {m : ℕ} {W : Type*} [AddCommGroup W] [Module ℂ W] [Module ℝ W] [IsScalarTower ℝ ℂ W] (b : Basis (Fin m) ℂ W) :
    Basis (Fin 2 × Fin m) ℝ W := Complex.basisOneI.smulTower b

example {m : ℕ} {W : Type*} [AddCommGroup W] [Module ℂ W] [Module ℝ W] [IsScalarTower ℝ ℂ W] (b : Basis (Fin m) ℂ W) (i : Fin m) :
    realBasis b (0, i) = b i ∧ realBasis b (1, i) = Complex.I • b i := by
  simp [realBasis, Basis.smulTower_apply]

/-- (`Mathlib.RingTheory.Complex` is not compiled in this project, so its lemma is proved here) -/
theorem norm_complex (z : ℂ) : Algebra.norm ℝ z = Complex.normSq z := by
  have h : Algebra.leftMulMatrix Complex.basisOneI z = !![z.re, -z.im; z.im, z.re] := by
    ext i j
    rw [Algebra.leftMulMatrix_eq_repr_mul, Complex.coe_basisOneI_repr, Complex.coe_basisOneI]
    fin_cases i <;> fin_cases j <;> simp
  rw [Algebra.norm_eq_matrix_det Complex.basisOneI, h, Matrix.det_fin_two_of, Complex.normSq_apply]
  ring

/-- a complex linear automorphism of `ℂ^m` has a positive real determinant -/
theorem det_complex_pos {m : ℕ} (A : (Fin m → ℂ) ≃ₗ[ℂ] (Fin m → ℂ)) :
    0 < LinearMap.det ((A : (Fin m → ℂ) →ₗ[ℂ] (Fin m → ℂ)).restrictScalars ℝ) := by
  rw [LinearMap.det_restrictScalars, norm_complex]
  exact Complex.normSq_pos.2 (LinearEquiv.isUnit_det' A).ne_zero

/-- the determinant in the sense of the paper, for a real linear map `T : W → ℂ^m`, a complex basis `b` of `W` and a complex basis `c` of
`ℂ^m`, in terms of the determinant of an endomorphism of `ℂ^m` -/
theorem det_realBasis {m : ℕ} {W : Type*} [AddCommGroup W] [Module ℂ W] [Module ℝ W] [IsScalarTower ℝ ℂ W] (b : Basis (Fin m) ℂ W)
    (c : Basis (Fin m) ℂ (Fin m → ℂ)) (T : W →ₗ[ℝ] (Fin m → ℂ)) :
    (LinearMap.toMatrix (realBasis b) (realBasis c) T).det =
      LinearMap.det ((c.equivFun : (Fin m → ℂ) →ₗ[ℂ] (Fin m → ℂ)).restrictScalars ℝ) *
        LinearMap.det (T ∘ₗ (b.equivFun.symm : (Fin m → ℂ) →ₗ[ℂ] W).restrictScalars ℝ) := by
  rw [← LinearMap.det_comp, ← LinearMap.det_toMatrix (realBasis (Pi.basisFun ℂ (Fin m)))]
  congr 1
  ext i j
  obtain ⟨i1, i2⟩ := i
  obtain ⟨j1, j2⟩ := j
  rw [LinearMap.toMatrix_apply, LinearMap.toMatrix_apply]
  have h1 : (T ∘ₗ (b.equivFun.symm : (Fin m → ℂ) →ₗ[ℂ] W).restrictScalars ℝ) (realBasis (Pi.basisFun ℂ (Fin m)) (j1, j2)) =
      T (realBasis b (j1, j2)) := by
    simp [realBasis, Basis.smulTower_apply]
  have h2 : ∀ w : Fin m → ℂ, (realBasis (Pi.basisFun ℂ (Fin m))).repr (c.equivFun w) (i1, i2) = (realBasis c).repr w (i1, i2) := by
    intro w
    simp [realBasis, Basis.smulTower_repr]
  rw [← h2]
  congr 2
  rw [LinearMap.comp_apply, h1]
  rfl

/-- the function of the theorem -/
def FF (n : ℕ) (H : ℝ) (x : Fin n → ℂ) (i : Fin (n - 1)) : ℂ :=
  (-1) ^ ((i : ℕ) + 1) * ((1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi),
      ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ (n - 1) : ℝ) : ℂ) *
        Complex.exp ((((i : ℕ) + 1 : ℕ) : ℂ) * t * Complex.I))

/-- the same without the sign `(-1)^k` -/
def FF' (n : ℕ) (H : ℝ) (x : Fin n → ℂ) (i : Fin (n - 1)) : ℂ :=
  (1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi),
      ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ (n - 1) : ℝ) : ℂ) *
        Complex.exp ((((i : ℕ) + 1 : ℕ) : ℂ) * t * Complex.I)

/-- **Every complement, all complex bases.**  Let `x ≠ 0` be a zero of `F`, `L` the derivative, `W` a complex subspace of dimension `n - 1`
with `x ∉ W`.  Then `L|_W : W → ℂ^(n-1)` is bijective and has a positive determinant with respect to the real bases that belong to
arbitrary complex bases `b` of `W` and `c` of `ℂ^(n-1)`. -/
theorem index_all_complements {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : -1 ≤ H) {x : Fin n → ℂ} (hx : x ≠ 0) (h0 : FF n H x = 0) :
    ∃ L : (Fin n → ℂ) →L[ℝ] (Fin (n - 1) → ℂ), HasFDerivAt (FF n H) L x ∧ (∀ v, L v = 0 ↔ v ∈ Submodule.span ℂ {x}) ∧
      ∀ (W : Submodule ℂ (Fin n → ℂ)) (_ : x ∉ W) (b : Basis (Fin (n - 1)) ℂ W) (c : Basis (Fin (n - 1)) ℂ (Fin (n - 1) → ℂ)),
        Function.Bijective (fun w : W => L w) ∧
        0 < (LinearMap.toMatrix (realBasis b) (realBasis c)
          ((L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)) ∘ₗ W.subtype.restrictScalars ℝ)).det := by
  obtain ⟨-, -, h⟩ := NR.Literal.theorem_1_5_i_nondegenerate hn hH (F := FF n H) (fun _ _ => rfl) hx
  obtain ⟨L, hL, hker, hdet⟩ := h h0
  refine ⟨L, hL, fun v => ?_, fun W hW b c => ?_⟩
  · rw [hker, Submodule.mem_span_singleton]; exact ⟨fun ⟨c, h⟩ => ⟨c, h.symm⟩, fun ⟨c, h⟩ => ⟨c, h.symm⟩⟩
  · have hψ : Function.Injective (W.subtype ∘ₗ (b.equivFun.symm : (Fin (n - 1) → ℂ) →ₗ[ℂ] W)) :=
      W.injective_subtype.comp b.equivFun.symm.injective
    have hrange : x ∉ LinearMap.range (W.subtype ∘ₗ (b.equivFun.symm : (Fin (n - 1) → ℂ) →ₗ[ℂ] W)) := by
      rintro ⟨y, rfl⟩; exact hW (b.equivFun.symm y).2
    have hpos := hdet _ hψ hrange
    have key := det_realBasis b c ((L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)) ∘ₗ W.subtype.restrictScalars ℝ)
    have hpos2 : 0 < (LinearMap.toMatrix (realBasis b) (realBasis c)
          ((L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)) ∘ₗ W.subtype.restrictScalars ℝ)).det := by
      rw [key]
      exact mul_pos (det_complex_pos c.equivFun) hpos
    refine ⟨⟨?_, ?_⟩, hpos2⟩
    · intro w w' hww
      have h1 : L ((w : Fin n → ℂ) - w') = 0 := by rw [map_sub]; exact sub_eq_zero.2 hww
      obtain ⟨a, ha⟩ := (hker _).1 h1
      have h2 : a • x ∈ W := ha ▸ W.sub_mem w.2 w'.2
      have ha0 : a = 0 := by
        by_contra hne
        exact hW (by simpa [smul_smul, inv_mul_cancel₀ hne] using W.smul_mem a⁻¹ h2)
      rw [ha0, zero_smul, sub_eq_zero] at ha
      exact Subtype.ext ha
    · intro y
      let T : (Fin (n - 1) → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ) := (L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)) ∘ₗ
        (W.subtype ∘ₗ (b.equivFun.symm : (Fin (n - 1) → ℂ) →ₗ[ℂ] W)).restrictScalars ℝ
      have hT : IsUnit (LinearMap.det T) := hpos.ne'.isUnit
      obtain ⟨w, hw⟩ := (LinearMap.isUnit_iff_range_eq_top T).1 ((LinearMap.isUnit_iff_isUnit_det T).2 hT) ▸ (Submodule.mem_top (x := y))
      exact ⟨b.equivFun.symm w, hw⟩

/-- the sign `(-1)^k` in the definition of `F` is harmless: the same for `F'`, the vector of the coefficients without the sign -/
theorem without_sign {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : -1 ≤ H) {x : Fin n → ℂ} (hx : x ≠ 0) (h0 : FF' n H x = 0) :
    ∃ L : (Fin n → ℂ) →L[ℝ] (Fin (n - 1) → ℂ), HasFDerivAt (FF' n H) L x ∧ (∀ v, L v = 0 ↔ ∃ c : ℂ, v = c • x) ∧
      ∀ ψ : (Fin (n - 1) → ℂ) →ₗ[ℂ] (Fin n → ℂ), Function.Injective ψ → x ∉ LinearMap.range ψ →
        0 < LinearMap.det ((L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)) ∘ₗ ψ.restrictScalars ℝ) := by
  have hsq : ∀ k : ℕ, ((-1 : ℂ) ^ k) * (-1) ^ k = 1 := fun k => by rw [← mul_pow]; simp
  -- the complex linear map `diag((-1)^k)`
  let D : (Fin (n - 1) → ℂ) ≃ₗ[ℂ] (Fin (n - 1) → ℂ) := LinearEquiv.ofLinearMap
    (LinearMap.pi fun i => ((-1 : ℂ) ^ ((i : ℕ) + 1)) • LinearMap.proj i) (LinearMap.pi fun i => ((-1 : ℂ) ^ ((i : ℕ) + 1)) • LinearMap.proj i)
    (by ext i j; simp [← mul_assoc, hsq]) (by ext i j; simp [← mul_assoc, hsq])
  have hD : ∀ w i, D w i = (-1) ^ ((i : ℕ) + 1) * w i := fun w i => by simp [D]
  have e1 : FF n H = fun y => D (FF' n H y) := by funext y i; rw [hD]; rfl
  have e2 : FF' n H = fun y => D (FF n H y) := by
    funext y i; rw [hD, e1]; simp only; rw [hD, ← mul_assoc, hsq, one_mul]
  have h0' : FF n H x = 0 := by rw [e1]; simp only; rw [h0, map_zero]
  obtain ⟨-, -, h⟩ := NR.Literal.theorem_1_5_i_nondegenerate hn hH (F := FF n H) (fun _ _ => rfl) hx
  obtain ⟨L, hL, hker, hdet⟩ := h h0'
  let Dc : (Fin (n - 1) → ℂ) →L[ℝ] (Fin (n - 1) → ℂ) := LinearMap.toContinuousLinearMap ((D : (Fin (n - 1) → ℂ) →ₗ[ℂ] _).restrictScalars ℝ)
  refine ⟨Dc.comp L, ?_, fun v => ?_, fun ψ h1 h2 => ?_⟩
  · rw [e2]; exact Dc.hasFDerivAt.comp x hL
  · rw [← hker]
    change D (L v) = 0 ↔ _
    exact D.map_eq_zero_iff
  · have : ((Dc.comp L : (Fin n → ℂ) →L[ℝ] (Fin (n - 1) → ℂ)) : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)) ∘ₗ ψ.restrictScalars ℝ =
        ((D : (Fin (n - 1) → ℂ) →ₗ[ℂ] (Fin (n - 1) → ℂ)).restrictScalars ℝ) ∘ₗ
          ((L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)) ∘ₗ ψ.restrictScalars ℝ) := by
      ext; rfl
    rw [this, LinearMap.det_comp]
    exact mul_pos (det_complex_pos D) (hdet ψ h1 h2)

#print axioms index_all_complements
#print axioms without_sign
