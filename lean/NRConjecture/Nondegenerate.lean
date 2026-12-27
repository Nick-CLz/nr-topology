module

public import NRConjecture.System
public import Mathlib.RingTheory.Norm.Transitivity
public import Mathlib.Topology.Instances.Matrix

@[expose] public section

/-!
# Regular polygons are nondegenerate solutions of index `+1` (Lemma 8.1 and part of Theorem 1.3(i))

At a regular `n`-gon with `|x_j|^2 = R` the differential of the `k`-th component is
`v ↦ ∑_j (a_k x_j^(k-1) v_j + b_k x_j^(k+1) conj v_j)`, where `a_k = k g_k(R) + R g_k'(R)`, `b_k = g_k'(R)`, so that
`0 ≤ R b_k < a_k`; see `nondeg_map` and `nondeg_hasFDerivAt`.  For all such coefficients the kernel is the line through `x`
(`nondeg_ker`: compare the components `k` and `n - k`).  So the real determinant on a complex complement of this line does not
vanish if `b` is replaced by `t b`, `0 ≤ t ≤ 1`; for `t = 0` it is positive, because the map is complex linear
(`nondeg_det_pos`).
-/

open Finset ComplexConjugate

namespace NR

/-- The map `x ↦ (∑_j x_j^k g_k(|x_j|^2))_{1 ≤ k ≤ n-1}` from `ℂ^n` to `ℂ^{n-1}`. -/
noncomputable def sysMap {n : ℕ} (g : ℕ → ℝ → ℝ) (x : Fin n → ℂ) : Fin (n - 1) → ℂ :=
  fun i => sys g (i + 1) x

/-! ### The linear algebra at a regular polygon -/

/-- The real linear map `v ↦ (∑_j (a_i x_j^i v_j + b_i x_j^(i+2) conj v_j))_i`.  The differential of a system
at a regular `n`-gon with `|x_j|^2 = R` has this form, with `k = i + 1`, `a_i = k g_k(R) + R g_k'(R)` and
`b_i = g_k'(R)`; it is complex linear if `b = 0`. -/
noncomputable def nondeg_map {n m : ℕ} (x : Fin n → ℂ) (a b : Fin m → ℝ) : (Fin n → ℂ) →ₗ[ℝ] (Fin m → ℂ) where
  toFun v i := ∑ j, ((a i : ℂ) * x j ^ (i : ℕ) * v j + (b i : ℂ) * x j ^ ((i : ℕ) + 2) * conj (v j))
  map_add' v w := by
    ext i
    simp only [Pi.add_apply, map_add, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun j _ => by ring
  map_smul' c v := by
    ext i
    simp only [Pi.smul_apply, Complex.real_smul, map_mul, Complex.conj_ofReal, RingHom.id_apply, Finset.mul_sum]
    exact Finset.sum_congr rfl fun j _ => by ring

theorem nondeg_map_apply {n m : ℕ} (x : Fin n → ℂ) (a b : Fin m → ℝ) (v : Fin n → ℂ) (i : Fin m) :
    nondeg_map x a b v i =
      ∑ j, ((a i : ℂ) * x j ^ (i : ℕ) * v j + (b i : ℂ) * x j ^ ((i : ℕ) + 2) * conj (v j)) := rfl

/-- The vertices of a regular `n`-gon have a common squared modulus `R > 0`, and `|a|^2 = R^n`. -/
theorem nondeg_radius {n : ℕ} (hn : 2 ≤ n) {x : Fin n → ℂ} {α : ℂ} (hα : α ≠ 0) (hxα : ∀ j, x j ^ n = α) :
    ∃ R : ℝ, 0 < R ∧ (∀ j, Complex.normSq (x j) = R) ∧ Complex.normSq α = R ^ n := by
  let i0 : Fin n := ⟨0, by omega⟩
  have hR : ∀ j, Complex.normSq (x j) = Complex.normSq (x i0) := fun j => by
    have h1 : Complex.normSq (x j) ^ n = Complex.normSq (x i0) ^ n := by
      rw [← map_pow, ← map_pow, hxα, hxα]
    exact (pow_left_inj₀ (Complex.normSq_nonneg _) (Complex.normSq_nonneg _) (by omega)).1 h1
  refine ⟨Complex.normSq (x i0), Complex.normSq_pos.2 ?_, hR, ?_⟩
  · intro h
    exact hα (by rw [← hxα i0, h, zero_pow (by omega)])
  · rw [← map_pow, hxα]

/-- The two equations with indices `k` and `n - k` (here `i = k - 1`, `i' = n - k - 1`) force
`S_k = S_{n-k} = 0`, because `a_k a_{n-k} > b_k b_{n-k} R^2`. -/
theorem nondeg_pair {R s s' a a' b b' : ℝ} {i i' n : ℕ} (hn : i + i' + 2 = n) (hR : 0 < R)
    (hb : 0 ≤ b) (hb' : 0 ≤ b') (hab : R * b < a) (hab' : R * b' < a')
    (h : a ^ 2 * R ^ (2 * i') * s = b ^ 2 * R ^ n * s') (h' : a' ^ 2 * R ^ (2 * i) * s' = b' ^ 2 * R ^ n * s) :
    s = 0 := by
  have ha : 0 < a := lt_of_le_of_lt (by positivity) hab
  have ha' : 0 < a' := lt_of_le_of_lt (by positivity) hab'
  -- multiply the two equations
  have h1 : (a ^ 2 * a' ^ 2 - (R * b) ^ 2 * (R * b') ^ 2) * R ^ (2 * i + 2 * i') * (s * s') = 0 := by
    have e : R ^ n * R ^ n = R ^ 4 * R ^ (2 * i + 2 * i') := by rw [← hn]; ring
    have h2 : (a ^ 2 * R ^ (2 * i') * s) * (a' ^ 2 * R ^ (2 * i) * s') =
        (b ^ 2 * R ^ n * s') * (b' ^ 2 * R ^ n * s) := by rw [h, h']
    have h3 : (b ^ 2 * R ^ n * s') * (b' ^ 2 * R ^ n * s) = b ^ 2 * b' ^ 2 * (R ^ n * R ^ n) * (s * s') := by ring
    rw [h3, e] at h2
    rw [pow_add]
    rw [pow_add] at h2
    linear_combination h2
  have h2 : 0 < a ^ 2 * a' ^ 2 - (R * b) ^ 2 * (R * b') ^ 2 := by
    have h3 : (R * b) ^ 2 < a ^ 2 := pow_lt_pow_left₀ hab (by positivity) two_ne_zero
    have h4 : (R * b') ^ 2 < a' ^ 2 := pow_lt_pow_left₀ hab' (by positivity) two_ne_zero
    exact sub_pos.2 (mul_lt_mul'' h3 h4 (by positivity) (by positivity))
  have h3 : s * s' = 0 := (mul_eq_zero.1 h1).resolve_left (by positivity)
  rcases mul_eq_zero.1 h3 with h4 | h4
  · exact h4
  · rw [h4, mul_zero] at h
    exact (mul_eq_zero.1 h).resolve_left (by positivity)

/-- If `∑_j x_j^i v_j = 0` for `0 ≤ i ≤ n - 2`, then `v` is a multiple of `x` (`x` a regular `n`-gon). -/
theorem nondeg_vandermonde {n : ℕ} (hn : 2 ≤ n) {x : Fin n → ℂ} (hx : IsRegularPolygon x) {v : Fin n → ℂ}
    (h : ∀ i, i < n - 1 → ∑ j, x j ^ i * v j = 0) : ∃ c : ℂ, v = fun j => c * x j := by
  obtain ⟨hinj, α, hα, hxα⟩ := id hx
  have hnC : (n : ℂ) ≠ 0 := Nat.cast_ne_zero.2 (by omega)
  refine ⟨(∑ j, x j ^ (n - 1) * v j) / (n * α), ?_⟩
  set c : ℂ := (∑ j, x j ^ (n - 1) * v j) / (n * α) with hc
  have h0 : (fun j => v j - c * x j) = 0 := by
    apply Matrix.eq_zero_of_forall_pow_sum_mul_pow_eq_zero hinj
    intro i
    have e : ∑ j, (v j - c * x j) * x j ^ (i : ℕ) = ∑ j, x j ^ (i : ℕ) * v j - c * ∑ j, x j ^ ((i : ℕ) + 1) := by
      rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun j _ => by ring
    rw [e]
    rcases lt_or_ge (i : ℕ) (n - 1) with hi | hi
    · rw [h _ hi, hx.psum_eq_zero (by omega) (by omega)]; simp
    · have hi' : (i : ℕ) = n - 1 := by have := i.2; omega
      have e1 : n - 1 + 1 = n := by omega
      rw [hi', e1]
      simp only [hxα, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      rw [hc]; field_simp; ring
  ext j
  exact sub_eq_zero.1 (congrFun h0 j)

/-- **The kernel.**  If `0 ≤ R b_i < a_i` for all `i`, then the kernel of `nondeg_map x a b` is the complex line through
the regular `n`-gon `x` (`R` is the common squared modulus of the vertices). -/
theorem nondeg_ker {n : ℕ} (hn : 2 ≤ n) {x : Fin n → ℂ} (hx : IsRegularPolygon x) {R : ℝ}
    (hR : ∀ j, Complex.normSq (x j) = R) {a b : Fin (n - 1) → ℝ} (hb : ∀ i, 0 ≤ b i) (hab : ∀ i, R * b i < a i)
    (v : Fin n → ℂ) : nondeg_map x a b v = 0 ↔ ∃ c : ℂ, v = fun j => c * x j := by
  obtain ⟨hinj, α, hα, hxα⟩ := id hx
  obtain ⟨R', hR0, hR', hαR⟩ := nondeg_radius hn hα hxα
  obtain rfl : R' = R := by rw [← hR' ⟨0, by omega⟩, hR]
  have hmc : ∀ j, x j * conj (x j) = (R' : ℂ) := fun j => by rw [Complex.mul_conj, hR]
  constructor
  · intro hv
    apply nondeg_vandermonde hn hx
    -- the squared moduli of the sums `S_i = ∑_j x_j^i v_j`
    have key : ∀ i i' : ℕ, i + i' + 2 = n → ∀ hi : i < n - 1,
        a ⟨i, hi⟩ ^ 2 * R' ^ (2 * i') * Complex.normSq (∑ j, x j ^ i * v j) =
          b ⟨i, hi⟩ ^ 2 * R' ^ n * Complex.normSq (∑ j, x j ^ i' * v j) := by
      intro i i' hii hi
      have h1 := congrFun hv ⟨i, hi⟩
      rw [nondeg_map_apply] at h1
      have h2 : (a ⟨i, hi⟩ : ℂ) * (R' : ℂ) ^ i' * ∑ j, x j ^ i * v j =
          -((b ⟨i, hi⟩ : ℂ) * (α * conj (∑ j, x j ^ i' * v j))) := by
        have h3 : α * conj (∑ j, x j ^ i' * v j) = (R' : ℂ) ^ i' * ∑ j, x j ^ (i + 2) * conj (v j) := by
          rw [map_sum, Finset.mul_sum, Finset.mul_sum]
          refine Finset.sum_congr rfl fun j _ => ?_
          rw [← hmc j, ← hxα j, map_mul, map_pow, mul_pow, ← hii]
          ring
        rw [h3]
        simp only [Pi.zero_apply, Finset.sum_add_distrib, mul_assoc, ← Finset.mul_sum] at h1
        linear_combination (R' : ℂ) ^ i' * h1
      have h3 := congrArg Complex.normSq h2
      simp only [map_mul, map_pow, Complex.normSq_neg, Complex.normSq_ofReal, Complex.normSq_conj, hαR] at h3
      rw [pow_mul]
      linear_combination h3
    intro i hi
    have hi' : n - 2 - i < n - 1 := by omega
    have h1 := key i (n - 2 - i) (by omega) hi
    have h2 := key (n - 2 - i) i (by omega) hi'
    exact Complex.normSq_eq_zero.1 (nondeg_pair (by omega) hR0 (hb _) (hb _) (hab _) (hab _) h1 h2)
  · rintro ⟨c, rfl⟩
    ext i
    rw [nondeg_map_apply]
    have e : ∀ j, (a i : ℂ) * x j ^ (i : ℕ) * (c * x j) + (b i : ℂ) * x j ^ ((i : ℕ) + 2) * conj (c * x j) =
        ((a i : ℂ) * c + R' * b i * conj c) * x j ^ ((i : ℕ) + 1) := fun j => by
      rw [← hmc j, map_mul]; ring
    rw [Finset.sum_congr rfl fun j _ => e j, ← Finset.mul_sum,
      hx.psum_eq_zero (by omega) (by have := i.2; omega)]
    simp

/-! ### Determinants -/

/-- The norm of the field extension `ℂ/ℝ` is `|z|^2`. -/
theorem nondeg_norm_complex (z : ℂ) : Algebra.norm ℝ z = Complex.normSq z := by
  have h : Algebra.leftMulMatrix Complex.basisOneI z = !![z.re, -z.im; z.im, z.re] := by
    ext i j
    rw [Algebra.leftMulMatrix_eq_repr_mul]
    fin_cases i <;> fin_cases j <;> simp [Complex.coe_basisOneI_repr, Complex.coe_basisOneI]
  rw [Algebra.norm_eq_matrix_det Complex.basisOneI, h, Matrix.det_fin_two, Complex.normSq_apply]
  simp

/-- The real determinant of a complex linear endomorphism `f` is `|det f|^2`. -/
theorem nondeg_det_restrictScalars {m : ℕ} (f : (Fin m → ℂ) →ₗ[ℂ] (Fin m → ℂ)) :
    LinearMap.det (f.restrictScalars ℝ) = Complex.normSq (LinearMap.det f) := by
  rw [LinearMap.det_restrictScalars, nondeg_norm_complex]

/-- If `det A > 0` and `det (A + t B) ≠ 0` for `0 ≤ t ≤ 1`, then `det (A + B) > 0` (intermediate value theorem). -/
theorem nondeg_det_path {E : Type*} [AddCommGroup E] [Module ℝ E] [FiniteDimensional ℝ E] (A B : E →ₗ[ℝ] E)
    (h : ∀ t ∈ Set.Icc (0 : ℝ) 1, LinearMap.det (A + t • B) ≠ 0) (h0 : 0 < LinearMap.det A) :
    0 < LinearMap.det (A + B) := by
  classical
  have hcont : Continuous fun t : ℝ => LinearMap.det (A + t • B) := by
    have e : ∀ t : ℝ, LinearMap.det (A + t • B) =
        (LinearMap.toMatrix (Module.finBasis ℝ E) (Module.finBasis ℝ E) A +
          t • LinearMap.toMatrix (Module.finBasis ℝ E) (Module.finBasis ℝ E) B).det := fun t => by
      rw [← LinearMap.det_toMatrix (Module.finBasis ℝ E), map_add, map_smul]
    simp_rw [e]
    exact Continuous.matrix_det (by fun_prop)
  by_contra hcon
  push Not at hcon
  have h1 : (0 : ℝ) ∈ Set.Icc (LinearMap.det (A + (1 : ℝ) • B)) (LinearMap.det (A + (0 : ℝ) • B)) :=
    ⟨by rwa [one_smul], by rw [zero_smul, add_zero]; exact h0.le⟩
  obtain ⟨t, ht, ht0⟩ := intermediate_value_Icc' zero_le_one hcont.continuousOn h1
  exact h t ht ht0

/-- `nondeg_map x a 0` is complex linear: it is the multiplication with the matrix `(a_i x_j^i)`. -/
theorem nondeg_map_zero {n m : ℕ} (x : Fin n → ℂ) (a : Fin m → ℝ) :
    nondeg_map x a 0 = (Matrix.mulVecLin (Matrix.of fun i j => (a i : ℂ) * x j ^ (i : ℕ))).restrictScalars ℝ := by
  ext v i
  simp [nondeg_map_apply, Matrix.mulVec, dotProduct]

/-- `nondeg_map x a b` depends linearly on `b`. -/
theorem nondeg_map_smul {n m : ℕ} (x : Fin n → ℂ) (a b : Fin m → ℝ) (t : ℝ) :
    nondeg_map x a (t • b) = nondeg_map x a 0 + t • nondeg_map x 0 b := by
  refine LinearMap.ext fun v => funext fun i => ?_
  simp only [LinearMap.add_apply, LinearMap.smul_apply, Pi.add_apply, Pi.smul_apply, nondeg_map_apply, Pi.zero_apply,
    Complex.ofReal_zero, zero_mul, add_zero, zero_add, Complex.real_smul, smul_eq_mul, Finset.mul_sum,
    ← Finset.sum_add_distrib, Complex.ofReal_mul]
  exact Finset.sum_congr rfl fun j _ => by ring

/-- **The orientation.**  If `0 ≤ R b_i < a_i` for all `i`, then `nondeg_map x a b` has a positive determinant on every
complex complement `ψ(ℂ^(n-1))` of the line through the regular `n`-gon `x`. -/
theorem nondeg_det_pos {n : ℕ} (hn : 2 ≤ n) {x : Fin n → ℂ} (hx : IsRegularPolygon x) {R : ℝ}
    (hR : ∀ j, Complex.normSq (x j) = R) {a b : Fin (n - 1) → ℝ} (hb : ∀ i, 0 ≤ b i) (hab : ∀ i, R * b i < a i)
    (ψ : (Fin (n - 1) → ℂ) →ₗ[ℂ] (Fin n → ℂ)) (hψ : Function.Injective ψ) (hxψ : x ∉ LinearMap.range ψ) :
    0 < LinearMap.det (nondeg_map x a b ∘ₗ ψ.restrictScalars ℝ) := by
  have hR0 : 0 ≤ R := by rw [← hR ⟨0, by omega⟩]; exact Complex.normSq_nonneg _
  -- for `0 ≤ t ≤ 1` the map with `t b` instead of `b` is injective on the complement
  have hdet : ∀ t ∈ Set.Icc (0 : ℝ) 1, LinearMap.det (nondeg_map x a (t • b) ∘ₗ ψ.restrictScalars ℝ) ≠ 0 := by
    intro t ht h0
    apply LinearMap.det_eq_zero_iff_ker_ne_bot.1 h0
    rw [LinearMap.ker_eq_bot']
    intro u hu
    have hab' : ∀ i, R * (t • b) i < a i := fun i =>
      lt_of_le_of_lt (mul_le_mul_of_nonneg_left (mul_le_of_le_one_left (hb i) ht.2) hR0) (hab i)
    obtain ⟨c, hc⟩ := (nondeg_ker hn hx hR (fun i => mul_nonneg ht.1 (hb i)) hab' (ψ u)).1 hu
    have hc0 : c = 0 := by
      by_contra hc0
      refine hxψ ⟨c⁻¹ • u, ?_⟩
      rw [map_smul, hc]
      ext j
      simp [hc0]
    refine hψ ?_
    rw [hc, map_zero, hc0]
    ext j
    simp
  have e : ∀ t : ℝ, nondeg_map x a (t • b) ∘ₗ ψ.restrictScalars ℝ =
      nondeg_map x a 0 ∘ₗ ψ.restrictScalars ℝ + t • (nondeg_map x 0 b ∘ₗ ψ.restrictScalars ℝ) := fun t => by
    rw [nondeg_map_smul, LinearMap.add_comp, LinearMap.smul_comp]
  -- for `t = 0` it is complex linear
  have h0 : 0 < LinearMap.det (nondeg_map x a 0 ∘ₗ ψ.restrictScalars ℝ) := by
    have h1 := hdet 0 ⟨le_rfl, zero_le_one⟩
    rw [zero_smul] at h1
    refine lt_of_le_of_ne ?_ (Ne.symm h1)
    rw [nondeg_map_zero, ← LinearMap.restrictScalars_comp, nondeg_det_restrictScalars]
    exact Complex.normSq_nonneg _
  have h1 := nondeg_det_path _ (nondeg_map x 0 b ∘ₗ ψ.restrictScalars ℝ) (fun t ht => by rw [← e]; exact hdet t ht) h0
  have h2 := e 1
  rw [one_smul, one_smul] at h2
  rwa [h2]

/-! ### The differential of the system -/

/-- The differential of `w ↦ w^(i+1) g(|w|^2)`. -/
theorem nondeg_hasFDerivAt_term {g : ℝ → ℝ} {g' : ℝ} {z : ℂ} (hg : HasDerivAt g g' (Complex.normSq z)) (i : ℕ) :
    HasFDerivAt (fun w : ℂ => w ^ (i + 1) * ((g (Complex.normSq w) : ℝ) : ℂ))
      ((((((i : ℝ) + 1) * g (Complex.normSq z) + Complex.normSq z * g' : ℝ) : ℂ) * z ^ i) • ContinuousLinearMap.id ℝ ℂ +
        ((g' : ℂ) * z ^ (i + 2)) • (Complex.conjCLE : ℂ →L[ℝ] ℂ)) z := by
  have h1 : HasFDerivAt (fun w : ℂ => Complex.normSq w)
      ((2 * z.re) • Complex.reCLM + (2 * z.im) • Complex.imCLM) z := by
    have h2 := ((Complex.reCLM.hasFDerivAt (x := z)).mul (Complex.reCLM.hasFDerivAt (x := z))).add
      ((Complex.imCLM.hasFDerivAt (x := z)).mul (Complex.imCLM.hasFDerivAt (x := z)))
    refine (h2.congr_fderiv ?_).congr_of_eventuallyEq (Filter.Eventually.of_forall fun w => ?_)
    · refine ContinuousLinearMap.ext fun w => ?_
      simp; ring
    · simp [Complex.normSq_apply]
  have h3 := Complex.ofRealCLM.hasFDerivAt.comp z (hg.comp_hasFDerivAt z h1)
  have h4 := ((hasDerivAt_pow (i + 1) z).hasFDerivAt.restrictScalars ℝ).mul h3
  refine h4.congr_fderiv (ContinuousLinearMap.ext fun w => ?_)
  have hR : (Complex.normSq z : ℂ) = z * conj z := (Complex.mul_conj z).symm
  have hw : ((2 * z.re * w.re + 2 * z.im * w.im : ℝ) : ℂ) = conj z * w + z * conj w := by
    apply Complex.ext <;> simp <;> ring
  push_cast at hw
  simp
  linear_combination (z ^ (i + 1) * g') * hw - g' * z ^ i * w * hR

/-- The differential of the map `sysMap g` at a point whose coordinates have the common squared modulus `R`. -/
theorem nondeg_hasFDerivAt {n : ℕ} {g g' : ℕ → ℝ → ℝ} {x : Fin n → ℂ} {R : ℝ} (hR : ∀ j, Complex.normSq (x j) = R)
    (hg : ∀ k, 1 ≤ k → k ≤ n - 1 → HasDerivAt (g k) (g' k R) R) :
    HasFDerivAt (sysMap g) (LinearMap.toContinuousLinearMap (nondeg_map x
      (fun i : Fin (n - 1) => ((i : ℝ) + 1) * g (i + 1) R + R * g' (i + 1) R) (fun i => g' (i + 1) R))) x := by
  refine hasFDerivAt_pi'.2 fun i => ?_
  have hi : HasDerivAt (g (i + 1)) (g' (i + 1) R) R := hg _ (by omega) (by have := i.2; omega)
  have h1 := fun j : Fin n => (nondeg_hasFDerivAt_term (z := x j) (by rw [hR]; exact hi) i).comp x
    (hasFDerivAt_apply (𝕜 := ℝ) (F' := fun _ : Fin n => ℂ) j x)
  refine (HasFDerivAt.fun_sum fun j (_ : j ∈ univ) => h1 j).congr_fderiv (ContinuousLinearMap.ext fun v => ?_)
  simp [hR, nondeg_map_apply]

/-! ### The theorems -/

/-- **Lemma 8.1 and the index.**  Let `g_1, …, g_{n-1}` be positive and differentiable on `(0, ∞)` with `g_k' ≥ 0`.  Every
regular `n`-gon `x` is a zero of the system; the kernel of the real differential `L` at `x` is the complex line through `x`;
and `L` preserves the orientation on every complex complement `ψ(ℂ^{n-1})` of this line, which is the tangent space of the
complex projective space at the class of `x`.  So the zero is nondegenerate and has index `+1`. -/
theorem nondegenerate {n : ℕ} (hn : 2 ≤ n) {g g' : ℕ → ℝ → ℝ}
    (hg : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ y, 0 < y → HasDerivAt (g k) (g' k y) y)
    (hpos : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ y, 0 < y → 0 < g k y)
    (hmono : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ y, 0 < y → 0 ≤ g' k y)
    {x : Fin n → ℂ} (hx : IsRegularPolygon x) :
    sysMap g x = 0 ∧ ∃ L : (Fin n → ℂ) →L[ℝ] (Fin (n - 1) → ℂ), HasFDerivAt (sysMap g) L x ∧
      (∀ v, L v = 0 ↔ ∃ c : ℂ, v = fun j => c * x j) ∧
      ∀ ψ : (Fin (n - 1) → ℂ) →ₗ[ℂ] (Fin n → ℂ), Function.Injective ψ → x ∉ LinearMap.range ψ →
        0 < LinearMap.det ((L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)) ∘ₗ ψ.restrictScalars ℝ) := by
  obtain ⟨-, α, hα, hxα⟩ := id hx
  obtain ⟨R, hR0, hR, -⟩ := nondeg_radius hn hα hxα
  have hk : ∀ i : Fin (n - 1), 1 ≤ (i : ℕ) + 1 ∧ (i : ℕ) + 1 ≤ n - 1 := fun i => ⟨by omega, by have := i.2; omega⟩
  have hb : ∀ i : Fin (n - 1), 0 ≤ g' (i + 1) R := fun i => hmono _ (hk i).1 (hk i).2 R hR0
  have hab : ∀ i : Fin (n - 1), R * g' (i + 1) R < ((i : ℝ) + 1) * g (i + 1) R + R * g' (i + 1) R := fun i =>
    lt_add_of_pos_left _ (mul_pos (by positivity) (hpos _ (hk i).1 (hk i).2 R hR0))
  refine ⟨?_, _, nondeg_hasFDerivAt hR fun k h1 h2 => hg k h1 h2 R hR0, fun v => ?_, fun ψ hψ hxψ => ?_⟩
  · ext i
    show ∑ j, x j ^ ((i : ℕ) + 1) * ((g (i + 1) (Complex.normSq (x j)) : ℝ) : ℂ) = 0
    simp_rw [hR]
    rw [← Finset.sum_mul, hx.psum_eq_zero (by omega) (by have := i.2; omega), zero_mul]
  · rw [LinearMap.coe_toContinuousLinearMap']
    exact nondeg_ker hn hx hR hb hab v
  · rw [LinearMap.coe_toContinuousLinearMap]
    exact nondeg_det_pos hn hx hR hb hab ψ hψ hxψ

/-- The same for the system `E(·; H)`, `H ≥ -1`. -/
theorem nondegenerate_E {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : -1 ≤ H) {x : Fin n → ℂ} (hx : IsRegularPolygon x) :
    sysMap (Gk n H) x = 0 ∧ ∃ L : (Fin n → ℂ) →L[ℝ] (Fin (n - 1) → ℂ), HasFDerivAt (sysMap (Gk n H)) L x ∧
      (∀ v, L v = 0 ↔ ∃ c : ℂ, v = fun j => c * x j) ∧
      ∀ ψ : (Fin (n - 1) → ℂ) →ₗ[ℂ] (Fin n → ℂ), Function.Injective ψ → x ∉ LinearMap.range ψ →
        0 < LinearMap.det ((L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)) ∘ₗ ψ.restrictScalars ℝ) := by
  -- the functions `G_k` are polynomials with nonnegative coefficients
  have h : ∀ k, k ≤ n - 1 → ∀ y : ℝ, 0 < y → HasDerivAt (Gk n H k) (deriv (Gk n H k) y) y ∧ 0 ≤ deriv (Gk n H k) y := by
    intro k hk y hy
    obtain ⟨P, hP, -, -, hPe⟩ := exists_polynomial_Gk hH hk
    have e : Gk n H k = fun y => P.eval y := funext fun y => (hPe y).symm
    rw [e, Polynomial.deriv]
    refine ⟨P.hasDerivAt y, ?_⟩
    rw [Polynomial.eval_eq_sum_range]
    refine Finset.sum_nonneg fun i _ => mul_nonneg ?_ (pow_nonneg hy.le i)
    rw [Polynomial.coeff_derivative]
    exact mul_nonneg (hP _) (by positivity)
  exact nondegenerate hn (g' := fun k => deriv (Gk n H k)) (fun k _ hk y hy => (h k hk y hy).1)
    (fun k _ hk y hy => Gk_pos hH hk hy) (fun k _ hk y hy => (h k hk y hy).2) hx

/-- The orthogonal complement of the line through `x ≠ 0` has a complex linear parametrisation `ψ` as in `nondegenerate`:
the last statement of `nondegenerate` applies to the restriction of the differential to `(ℂ x)^⊥`, as in the paper. -/
theorem nondeg_exists_orthogonal {n : ℕ} {x : Fin n → ℂ} (hx : x ≠ 0) :
    ∃ ψ : (Fin (n - 1) → ℂ) →ₗ[ℂ] (Fin n → ℂ), Function.Injective ψ ∧ x ∉ LinearMap.range ψ ∧
      ∀ v, v ∈ LinearMap.range ψ ↔ ∑ j, conj (x j) * v j = 0 := by
  classical
  let f : Module.Dual ℂ (Fin n → ℂ) := ∑ j, conj (x j) • LinearMap.proj j
  have hf : ∀ v, f v = ∑ j, conj (x j) * v j := fun v => by simp [f]
  -- `f x = ∑ |x_j|^2` is not zero
  have hfx : f x ≠ 0 := by
    have e : f x = ((∑ j, Complex.normSq (x j) : ℝ) : ℂ) := by
      rw [hf, Complex.ofReal_sum]
      exact Finset.sum_congr rfl fun j _ => Complex.normSq_eq_conj_mul_self.symm
    rw [e, Complex.ofReal_ne_zero]
    obtain ⟨j, hj⟩ := Function.ne_iff.1 hx
    exact (Finset.sum_pos' (fun i _ => Complex.normSq_nonneg _) ⟨j, Finset.mem_univ j, Complex.normSq_pos.2 hj⟩).ne'
  have hf0 : f ≠ 0 := fun h => hfx (by rw [h, LinearMap.zero_apply])
  have hdim : Module.finrank ℂ (Fin (n - 1) → ℂ) = Module.finrank ℂ (LinearMap.ker f) := by
    have h1 := Module.Dual.finrank_ker_add_one_of_ne_zero hf0
    rw [Module.finrank_fin_fun] at h1 ⊢
    omega
  let φ := LinearEquiv.ofFinrankEq _ _ hdim
  have hr : ∀ v, v ∈ LinearMap.range ((LinearMap.ker f).subtype ∘ₗ φ.toLinearMap) ↔ f v = 0 := fun v => by
    rw [LinearMap.range_comp, LinearEquiv.range, Submodule.map_top, Submodule.range_subtype, LinearMap.mem_ker]
  refine ⟨(LinearMap.ker f).subtype ∘ₗ φ.toLinearMap, ?_, ?_, fun v => ?_⟩
  · exact Subtype.val_injective.comp φ.injective
  · rw [hr]; exact hfx
  · rw [hr, hf]

end NR
