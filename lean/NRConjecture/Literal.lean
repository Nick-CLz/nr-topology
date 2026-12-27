module

public import NRConjecture.ShiftAll
public import NRConjecture.AsStated
public import NRConjecture.SmallN
public import NRConjecture.Limits
public import NRConjecture.Degree
public import NRConjecture.Examples
public import Mathlib.LinearAlgebra.Determinant
public import Mathlib.Analysis.InnerProductSpace.PiL2

@[expose] public section

/-!
# The theorems of the introduction and some other results, stated with the notions of Mathlib only

The statements of the theorems in the following table use no definition of this project.  To compare them with the paper one needs to
read only the statements themselves.  The other theorems of this file are auxiliary: they translate between these formulas and the
definitions of the other files.  Three formulas occur several times:

* `∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c`: the sum of Theorem 1.1 is constant on the unit circle;
* `∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j, x j = r * exp ((t + 2 π σ(j) / n) i)`: the points `x_j` are the vertices of a
  regular `n`-gon with centre `0`, in some order;
* `F x i = (-1) ^ (i + 1) * (1 / (2 π) * ∫ t in 0..2π, (∑ j, (H + ‖e^{it} - x j‖ ^ 2) ^ (n - 1)) * e^{i(i+1)t})`: up to the sign
  `(-1)^k`, the number `F(x)_k` with `k = i + 1` is the coefficient of `e^{-ikt}` in `∑_j (H + |e^{it} - x_j|²)^(n-1)`.  This is the
  function `E_k(x; H)` of the paper.

| Paper | Theorem |
|---|---|
| Theorem 1.1 | `theorem_1_1`, `theorem_1_1_real_exponent` |
| Theorem 1.2 | `theorem_1_2`, `theorem_1_2_strict` |
| Theorem 1.3(i), for every real `H`: `F` is a section, its zeros are the solutions | `theorem_1_3_i_section`, `theorem_1_3_i_zeros` |
| Theorem 1.3(i), and Theorem 1.5(i) for `H ≥ -1` | `theorem_1_5_i_number`, `theorem_1_5_i_nondegenerate`, `theorem_1_5_i_index` |
| Theorem 1.3(ii), and Theorem 1.5(i) for `H ≥ -1` | `theorem_1_5_i_stability` |
| Theorem 1.3(iii) | `theorem_1_3_iii` |
| Theorem 1.4 | `theorem_1_4` |
| Theorem 1.5(ii) and the last sentence of Theorem 1.5 | `theorem_1_5_ii`, `theorem_1_5_last` |
| Theorem 1.6 | `theorem_1_6_i`, `theorem_1_6_ii` |
| Proposition 4.1 | `proposition_4_1` |
| Proposition 8.5 | `proposition_8_5_i`, `proposition_8_5_ii` |
| Lemma 2.1 (last sentence), Lemma 2.3, Theorem 7.4 | `lemma_2_1_positive`, `lemma_2_3`, `theorem_7_4` |

`EuclideanSpace ℂ (Fin n)` is `ℂⁿ` with the Euclidean norm; `Fin n → ℂ` is `ℂⁿ` where the norm does not matter.

The vector bundle and its Euler number are not formalized.  Of Theorem 1.3(i) the file contains the following: `F(u x)_k = u^k F(x)_k`
for `|u| = 1`, which makes `F` a section of `O(1) ⊕ … ⊕ O(n-1)` over the projective space; the zeros of `F` are the solutions; they are
the regular `n`-gons, and modulo rotation there are exactly `(n-1)!` of them on every sphere; each of them is nondegenerate of index
`+1`, which is expressed by determinants.
-/

open Finset ComplexConjugate

namespace NR.Literal

/-! ### Translation -/

theorem norm_eq_one_iff (z : ℂ) : ‖z‖ = 1 ↔ Complex.normSq z = 1 := by
  rw [Complex.normSq_eq_norm_sq]
  exact ⟨fun h => by rw [h, one_pow], fun h => by nlinarith [norm_nonneg z]⟩

theorem const_iff {n : ℕ} {H : ℝ} {x : Fin n → ℂ} :
    (∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c) ↔ ConstOnCircle n H x := by
  have e := norm_eq_one_iff
  simp only [ConstOnCircle, potential, Complex.normSq_eq_norm_sq] at e ⊢
  simp only [e]

theorem enorm2_eq {n : ℕ} (x : Fin n → ℂ) : enorm2 x = ‖(WithLp.toLp 2 x : EuclideanSpace ℂ (Fin n))‖ := by
  rw [EuclideanSpace.norm_eq, enorm2]
  simp [Complex.normSq_eq_norm_sq]

theorem sum_normSq_iff {n : ℕ} (x : EuclideanSpace ℂ (Fin n)) {ρ : ℝ} (hρ : 0 < ρ) :
    ∑ j, Complex.normSq (x.ofLp j) = ρ ^ 2 ↔ ‖x‖ = ρ := by
  have h : ‖x‖ ^ 2 = ∑ j, Complex.normSq (x.ofLp j) := by
    rw [EuclideanSpace.norm_sq_eq]; simp only [Complex.normSq_eq_norm_sq]
  rw [← h]
  exact ⟨fun h' => (pow_left_inj₀ (norm_nonneg x) hρ.le two_ne_zero).1 h', fun h' => by rw [h']⟩

theorem mk_eq_iff {n : ℕ} {H ρ : ℝ} (s t : Sol n H ρ) :
    Quotient.mk (rotSetoid n H ρ) s = Quotient.mk (rotSetoid n H ρ) t ↔
      ∃ u : ℂ, ‖u‖ = 1 ∧ (WithLp.toLp 2 t.1 : EuclideanSpace ℂ (Fin n)) = u • WithLp.toLp 2 s.1 := by
  rw [Quotient.eq]
  constructor
  · rintro ⟨u, hu, h⟩
    exact ⟨u, (norm_eq_one_iff u).2 hu, by ext j; simpa using h j⟩
  · rintro ⟨u, hu, h⟩
    refine ⟨u, (norm_eq_one_iff u).1 hu, fun j => ?_⟩
    have := congrArg (fun w : EuclideanSpace ℂ (Fin n) => w j) h
    simpa using this

/-- The number of classes of solutions modulo rotation is `N ≠ 0` if and only if there is a set of `N` solutions which contains exactly
one element of every class. -/
theorem card_iff {n : ℕ} (H : ℝ) {ρ : ℝ} (hρ : 0 < ρ) {N : ℕ} (hN : N ≠ 0) :
    Nat.card (Quotient (rotSetoid n H ρ)) = N ↔ ∃ S : Finset (EuclideanSpace ℂ (Fin n)), S.card = N ∧
      (∀ x ∈ S, ‖x‖ = ρ ∧ ∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c) ∧
      ∀ y : EuclideanSpace ℂ (Fin n), ‖y‖ = ρ → (∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - y j‖ ^ 2) ^ (n - 1) = c) →
        ∃! x, x ∈ S ∧ ∃ u : ℂ, ‖u‖ = 1 ∧ y = u • x := by
  classical
  constructor
  · intro h
    have hfin : Finite (Quotient (rotSetoid n H ρ)) := Nat.finite_of_card_ne_zero (by rw [h]; exact hN)
    have := Fintype.ofFinite (Quotient (rotSetoid n H ρ))
    let f : Quotient (rotSetoid n H ρ) → EuclideanSpace ℂ (Fin n) := fun q => WithLp.toLp 2 q.out.1
    have hf : Function.Injective f := by
      intro q q' hqq
      have h1 : q.out = q'.out := Subtype.ext (congrArg WithLp.ofLp hqq)
      rw [← q.out_eq, ← q'.out_eq, h1]
    refine ⟨Finset.univ.image f, ?_, ?_, ?_⟩
    · rw [Finset.card_image_of_injective _ hf, Finset.card_univ, ← Nat.card_eq_fintype_card, h]
    · intro x hx
      obtain ⟨q, -, rfl⟩ := Finset.mem_image.1 hx
      exact ⟨(sum_normSq_iff _ hρ).1 q.out.2.1, const_iff.2 q.out.2.2⟩
    · intro y hy1 hy2
      let s : Sol n H ρ := ⟨y.ofLp, (sum_normSq_iff y hρ).2 hy1, const_iff.1 hy2⟩
      refine ⟨f (Quotient.mk _ s), ⟨Finset.mem_image_of_mem f (Finset.mem_univ _), ?_⟩, ?_⟩
      · exact (mk_eq_iff _ s).1 (Quotient.out_eq _)
      · rintro x ⟨hx, u, hu, hxu⟩
        obtain ⟨q, -, rfl⟩ := Finset.mem_image.1 hx
        have h1 : q = Quotient.mk _ s := by rw [← q.out_eq]; exact (mk_eq_iff _ s).2 ⟨u, hu, hxu⟩
        rw [h1]
  · rintro ⟨S, hS, h1, h2⟩
    let f : S → Quotient (rotSetoid n H ρ) := fun x =>
      Quotient.mk _ ⟨x.1.ofLp, (sum_normSq_iff x.1 hρ).2 (h1 x.1 x.2).1, const_iff.1 (h1 x.1 x.2).2⟩
    have hf : Function.Bijective f := by
      constructor
      · intro x y hxy
        obtain ⟨u, hu, hy⟩ := (mk_eq_iff _ _).1 hxy
        obtain ⟨w, -, hw⟩ := h2 y.1 (h1 y.1 y.2).1 (h1 y.1 y.2).2
        have e1 := hw x.1 ⟨x.2, u, hu, hy⟩
        have e2 := hw y.1 ⟨y.2, 1, norm_one, (one_smul ℂ y.1).symm⟩
        exact Subtype.ext (e1.trans e2.symm)
      · intro q
        obtain ⟨s, rfl⟩ := Quotient.exists_rep q
        obtain ⟨x, ⟨hx, hu⟩, -⟩ := h2 (WithLp.toLp 2 s.1) ((sum_normSq_iff _ hρ).1 s.2.1) (const_iff.2 s.2.2)
        exact ⟨⟨x, hx⟩, (mk_eq_iff _ s).2 hu⟩
    rw [← Nat.card_eq_of_bijective f hf, Nat.card_eq_fintype_card, Fintype.card_coe, hS]

theorem integral_exp (q : ℤ) :
    ∫ t in (0 : ℝ)..(2 * Real.pi), Complex.exp (((q : ℂ) * Complex.I) * t) = if q = 0 then (2 * Real.pi : ℂ) else 0 := by
  split_ifs with h
  · subst h; simp
  · have h0 : (q : ℂ) * Complex.I ≠ 0 := mul_ne_zero (by exact_mod_cast h) Complex.I_ne_zero
    have hd : ∀ t : ℝ, HasDerivAt (fun t : ℝ => Complex.exp (((q : ℂ) * Complex.I) * t) / ((q : ℂ) * Complex.I))
        (Complex.exp (((q : ℂ) * Complex.I) * t)) t := by
      intro t
      have h1 : HasDerivAt (fun t : ℝ => ((q : ℂ) * Complex.I) * (t : ℂ)) ((q : ℂ) * Complex.I) t := by
        simpa using (Complex.ofRealCLM.hasDerivAt (x := t)).const_mul ((q : ℂ) * Complex.I)
      have h2 := h1.cexp.div_const ((q : ℂ) * Complex.I)
      rwa [mul_div_cancel_right₀ _ h0] at h2
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => hd t)
      ((by fun_prop : Continuous fun t : ℝ => Complex.exp (((q : ℂ) * Complex.I) * t)).intervalIntegrable _ _)]
    have h1 : Complex.exp ((q : ℂ) * Complex.I * ((2 * Real.pi : ℝ) : ℂ)) = 1 := by
      rw [Complex.exp_eq_one_iff]
      exact ⟨q, by push_cast; ring⟩
    rw [h1]; simp

theorem integral_coeff (m : ℕ) (e0 : ℂ) (e e' : ℕ → ℂ) {k : ℕ} (hk : 1 ≤ k) (hk' : k ≤ m) :
    ∫ t in (0 : ℝ)..(2 * Real.pi), (e0 * Complex.exp (((k : ℤ) : ℂ) * Complex.I * t) + ∑ l ∈ Icc 1 m,
        (e l * Complex.exp ((((k : ℤ) - l : ℤ) : ℂ) * Complex.I * t) +
          e' l * Complex.exp ((((k : ℤ) + l : ℤ) : ℂ) * Complex.I * t))) = 2 * Real.pi * e k := by
  have hc : ∀ (c : ℂ) (q : ℤ), Continuous fun t : ℝ => c * Complex.exp (((q : ℂ) * Complex.I) * t) := fun c q => by fun_prop
  have hc2 : ∀ l : ℕ, Continuous fun t : ℝ => e l * Complex.exp ((((k : ℤ) - l : ℤ) : ℂ) * Complex.I * t) +
      e' l * Complex.exp ((((k : ℤ) + l : ℤ) : ℂ) * Complex.I * t) := fun l => (hc _ _).add (hc _ _)
  rw [intervalIntegral.integral_add ((hc _ _).intervalIntegrable _ _)
    ((continuous_finsetSum _ fun l _ => hc2 l).intervalIntegrable _ _),
    intervalIntegral.integral_const_mul, integral_exp, ite_eq_right (by omega), mul_zero, zero_add,
    intervalIntegral.integral_finsetSum fun l _ => (hc2 l).intervalIntegrable _ _]
  have h3 : ∀ l : ℕ, ∫ t in (0 : ℝ)..(2 * Real.pi), (e l * Complex.exp ((((k : ℤ) - l : ℤ) : ℂ) * Complex.I * t) +
      e' l * Complex.exp ((((k : ℤ) + l : ℤ) : ℂ) * Complex.I * t)) =
      e l * (if ((k : ℤ) - l) = 0 then (2 * Real.pi : ℂ) else 0) + e' l * (if ((k : ℤ) + l) = 0 then (2 * Real.pi : ℂ) else 0) := by
    intro l
    rw [intervalIntegral.integral_add ((hc _ _).intervalIntegrable _ _) ((hc _ _).intervalIntegrable _ _),
      intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, integral_exp, integral_exp]
  rw [Finset.sum_congr rfl fun l _ => h3 l, Finset.sum_eq_single k]
  · rw [ite_eq_left (by omega), ite_eq_right (by omega)]; ring
  · intro l hl hlk
    rw [ite_eq_right (by omega), ite_eq_right (by have := (Finset.mem_Icc.1 hl).1; omega)]; ring
  · intro h; exact absurd (Finset.mem_Icc.2 ⟨hk, hk'⟩) h

/-- `(-1)^k E_k(x; H)` is the coefficient of `e^{-ikt}` in `∑_j (H + |e^{it} - x_j|²)^(n-1)`. -/
theorem E_eq_integral {n : ℕ} (H : ℝ) (x : Fin n → ℂ) {k : ℕ} (hk : 1 ≤ k) (hk' : k ≤ n - 1) :
    E n H k x = (-1) ^ k * ((1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi),
      ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ (n - 1) : ℝ) : ℂ) * Complex.exp (k * t * Complex.I)) := by
  have h1 := integral_coeff (n - 1) (E n H 0 x) (fun l => (-1) ^ l * E n H l x) (fun l => (-1) ^ l * conj (E n H l x)) hk hk'
  have h2 : ∀ t : ℝ, ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ (n - 1) : ℝ) : ℂ) * Complex.exp (k * t * Complex.I) =
      E n H 0 x * Complex.exp (((k : ℤ) : ℂ) * Complex.I * t) + ∑ l ∈ Icc 1 (n - 1),
        ((-1) ^ l * E n H l x * Complex.exp ((((k : ℤ) - l : ℤ) : ℂ) * Complex.I * t) +
          (-1) ^ l * conj (E n H l x) * Complex.exp ((((k : ℤ) + l : ℤ) : ℂ) * Complex.I * t)) := by
    intro t
    have hz : Complex.normSq (Complex.exp (t * Complex.I)) = 1 := by
      rw [Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow]
    have h3 := potential_expansion n H x hz
    simp only [potential, Complex.normSq_eq_norm_sq] at h3
    have hcz : conj (Complex.exp (t * Complex.I)) = Complex.exp (-(t * Complex.I)) := by
      rw [← Complex.exp_conj]; congr 1; simp
    have h4 : ∀ l : ℕ, Complex.exp ((((k : ℤ) - l : ℤ) : ℂ) * Complex.I * t) =
        Complex.exp (-(t * Complex.I)) ^ l * Complex.exp (k * t * Complex.I) := by
      intro l
      rw [← Complex.exp_natCast_mul, ← Complex.exp_add]; congr 1; push_cast; ring
    have h5 : ∀ l : ℕ, Complex.exp ((((k : ℤ) + l : ℤ) : ℂ) * Complex.I * t) =
        Complex.exp (t * Complex.I) ^ l * Complex.exp (k * t * Complex.I) := by
      intro l
      rw [← Complex.exp_natCast_mul, ← Complex.exp_add]; congr 1; push_cast; ring
    have h6 : Complex.exp (((k : ℤ) : ℂ) * Complex.I * t) = Complex.exp (k * t * Complex.I) := by
      congr 1; push_cast; ring
    rw [h3, add_mul, Finset.sum_mul, h6]
    refine congrArg _ (Finset.sum_congr rfl fun l _ => ?_)
    rw [h4, h5, hcz]
    ring
  rw [intervalIntegral.integral_congr fun t _ => h2 t, h1]
  have hpi : (Real.pi : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 Real.pi_ne_zero
  have hs : ((-1 : ℂ) ^ k) * (-1) ^ k = 1 := by rw [← mul_pow]; simp
  field_simp
  linear_combination (-(E n H k x)) * hs

/-! ### Theorem 1.1 -/

/-- **Theorem 1.1**, first statement (the conjecture of Nikolov and Rafailov for `H = 0`; the points may coincide). -/
theorem theorem_1_1 {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : 0 ≤ H) {x : Fin n → ℂ} (hx : x ≠ 0) :
    (∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c) ↔
      ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
        x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I) := by
  rw [← isRegularPolygon_iff_exists (by omega) x, const_iff]
  exact constOnCircle_iff hn hH hx

/-- **Theorem 1.1**, second statement: for a real exponent `p > n - 1` the sum is never constant. -/
theorem theorem_1_1_real_exponent {n : ℕ} (hn : 2 ≤ n) {p : ℝ} (hp : (n : ℝ) - 1 < p) {H : ℝ} (hH : 0 ≤ H) {x : Fin n → ℂ}
    (hx : x ≠ 0) : ¬ ∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ p = c := by
  have h := not_const_of_real_exponent hn hp hH hx
  have e := norm_eq_one_iff
  simp only [potentialR, Complex.normSq_eq_norm_sq] at e h
  simpa only [e] using h

/-! ### Theorem 1.2 -/

theorem sum_Icc_eq {n m : ℕ} (hn : 2 ≤ n) (hm : m = n - 1) (φ : ℝ → ℝ) (θ : ℝ) :
    ∑ k ∈ Icc (-(m : ℤ)) m, (((1 - |(k : ℝ)| / n) * φ ((k : ℝ) ^ 2) : ℝ) : ℂ) * Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I) =
      ((φ 0 + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * φ ((k : ℝ) ^ 2) * Real.cos (k * θ) : ℝ) : ℂ) := by
  obtain ⟨l, rfl⟩ : ∃ l, n = l + 1 := ⟨n - 1, by omega⟩
  obtain rfl : m = l := by omega
  have e : Icc (-(m : ℤ)) (m : ℤ) = Ioo (-((m : ℤ) + 1)) ((m : ℤ) + 1) := by
    ext k; simp only [mem_Icc, mem_Ioo]; omega
  rw [e, ← cosine_sum_eq_exp]
  refine Finset.sum_congr rfl fun k _ => ?_
  push_cast
  rfl

/-- **Theorem 1.2**: `φ` is continuous on `[0, m²]` and `m` times differentiable on `(0, m²)` with `(-1)^j φ^(j) ≥ 0` for `j ≤ m`. -/
theorem theorem_1_2 {n m : ℕ} (hn : 2 ≤ n) (hm : m = n - 1) {φ : ℝ → ℝ} (hc : ContinuousOn φ (Set.Icc 0 ((m : ℝ) ^ 2)))
    (hd : ∀ j < m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), DifferentiableAt ℝ (iteratedDeriv j φ) y)
    (hs : ∀ j ≤ m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), 0 ≤ (-1) ^ j * iteratedDeriv j φ y) (θ : ℝ) :
    ∃ s : ℝ, 0 ≤ s ∧ ∑ k ∈ Icc (-(m : ℤ)) m, (((1 - |(k : ℝ)| / n) * φ ((k : ℝ) ^ 2) : ℝ) : ℂ) *
      Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I) = (s : ℂ) :=
  ⟨_, cosine_sum_nonneg (by omega) hc hd hs θ, sum_Icc_eq hn hm φ θ⟩

/-- **Theorem 1.2**, the strict inequality if `(-1)^m φ^(m) > 0` on `(0, m²)`. -/
theorem theorem_1_2_strict {n m : ℕ} (hn : 2 ≤ n) (hm : m = n - 1) {φ : ℝ → ℝ} (hc : ContinuousOn φ (Set.Icc 0 ((m : ℝ) ^ 2)))
    (hd : ∀ j < m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), DifferentiableAt ℝ (iteratedDeriv j φ) y)
    (hs : ∀ j ≤ m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), 0 ≤ (-1) ^ j * iteratedDeriv j φ y)
    (hpos : ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), 0 < (-1) ^ m * iteratedDeriv m φ y) (θ : ℝ) :
    ∃ s : ℝ, 0 < s ∧ ∑ k ∈ Icc (-(m : ℤ)) m, (((1 - |(k : ℝ)| / n) * φ ((k : ℝ) ^ 2) : ℝ) : ℂ) *
      Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I) = (s : ℂ) :=
  ⟨_, cosine_sum_pos (by omega) hc hd hs hpos θ, sum_Icc_eq hn hm φ θ⟩

/-! ### Theorems 1.3 and 1.5(i) -/

theorem F_eq_sysMap {n : ℕ} {H : ℝ} {F : (Fin n → ℂ) → Fin (n - 1) → ℂ}
    (hF : ∀ x i, F x i = (-1) ^ ((i : ℕ) + 1) * ((1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi),
      ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ (n - 1) : ℝ) : ℂ) *
        Complex.exp ((((i : ℕ) + 1 : ℕ) : ℂ) * t * Complex.I))) : F = sysMap (Gk n H) := by
  funext x i
  rw [hF, ← E_eq_integral H x (by omega) (by omega)]
  rfl

/-- **Theorem 1.3(i)**, the section, for every real `H`: `F(u x)_k = u^k F(x)_k` for `|u| = 1`.  So `F` defines, on every sphere
`‖x‖ = ρ`, a section of the bundle `O(1) ⊕ … ⊕ O(n-1)` over the projective space.  (The bundle itself is not formalized.) -/
theorem theorem_1_3_i_section {n : ℕ} {H : ℝ} {F : (Fin n → ℂ) → Fin (n - 1) → ℂ}
    (hF : ∀ x i, F x i = (-1) ^ ((i : ℕ) + 1) * ((1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi),
      ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ (n - 1) : ℝ) : ℂ) *
        Complex.exp ((((i : ℕ) + 1 : ℕ) : ℂ) * t * Complex.I)))
    (x : Fin n → ℂ) {u : ℂ} (hu : ‖u‖ = 1) (i : Fin (n - 1)) : F (u • x) i = u ^ ((i : ℕ) + 1) * F x i := by
  rw [F_eq_sysMap hF]
  exact sys_rotate _ _ x ((norm_eq_one_iff u).1 hu)

/-- **Theorem 1.3(i)**, the zeros: for every real `H` the zeros of `F` are the solutions, that is, the points for which the sum is
constant.  (For `H < -1` this is needed to compare `theorem_1_5_ii` and `theorem_1_5_last` with the paper, which speaks of zeros of the
section.) -/
theorem theorem_1_3_i_zeros {n : ℕ} {H : ℝ} {F : (Fin n → ℂ) → Fin (n - 1) → ℂ}
    (hF : ∀ x i, F x i = (-1) ^ ((i : ℕ) + 1) * ((1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi),
      ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ (n - 1) : ℝ) : ℂ) *
        Complex.exp ((((i : ℕ) + 1 : ℕ) : ℂ) * t * Complex.I)))
    (x : Fin n → ℂ) : F x = 0 ↔ ∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c := by
  rw [const_iff, constOnCircle_iff_E, F_eq_sysMap hF]
  constructor
  · intro h k hk hk'
    have := congrFun h ⟨k - 1, by omega⟩
    simp only [sysMap, Pi.zero_apply] at this
    rwa [Nat.sub_add_cancel hk] at this
  · intro h
    funext i
    exact h (i + 1) (by omega) (by omega)

/-- **Theorem 1.3(i)** (and Theorem 1.5(i), where `H ≥ -1` is allowed), the number of solutions: there is a set `S` of exactly `(n-1)!`
solutions of norm `ρ` such that every solution of norm `ρ` arises by a rotation from exactly one element of `S`. -/
theorem theorem_1_5_i_number {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : -1 ≤ H) {ρ : ℝ} (hρ : 0 < ρ) :
    ∃ S : Finset (EuclideanSpace ℂ (Fin n)), S.card = (n - 1).factorial ∧
      (∀ x ∈ S, ‖x‖ = ρ ∧ ∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c) ∧
      ∀ y : EuclideanSpace ℂ (Fin n), ‖y‖ = ρ → (∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - y j‖ ^ 2) ^ (n - 1) = c) →
        ∃! x, x ∈ S ∧ ∃ u : ℂ, ‖u‖ = 1 ∧ y = u • x :=
  (card_iff H hρ (Nat.factorial_ne_zero _)).1
    (shift_card_of_forall hn (fun _ hx => constOnCircle_iff_of_ge_neg_one hn hH hx) hρ)

/-- **Theorem 1.3(i)** (and Theorem 1.5(i), where `H ≥ -1` is allowed), the zeros.  Let `F(x)_k` be, up to the sign `(-1)^k`, the
coefficient of `e^{-ikt}` in `∑_j (H + |e^{it} - x_j|²)^(n-1)`, for `k = 1, …, n-1` (the index `i : Fin (n - 1)` stands for
`k = i + 1`).  The zeros `x ≠ 0` of `F` are the solutions, and they are the regular `n`-gons.  Every zero is nondegenerate of index `+1`:
the kernel of the real derivative `L` of `F` at `x` is the complex line through `x`, and `L` has a positive determinant on every complex
complement of this line (the image of a complex linear map `ψ : ℂ^(n-1) → ℂ^n`). -/
theorem theorem_1_5_i_nondegenerate {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : -1 ≤ H) {F : (Fin n → ℂ) → Fin (n - 1) → ℂ}
    (hF : ∀ x i, F x i = (-1) ^ ((i : ℕ) + 1) * ((1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi),
      ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ (n - 1) : ℝ) : ℂ) *
        Complex.exp ((((i : ℕ) + 1 : ℕ) : ℂ) * t * Complex.I)))
    {x : Fin n → ℂ} (hx : x ≠ 0) :
    (F x = 0 ↔ ∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c) ∧
    (F x = 0 ↔ ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
        x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)) ∧
    (F x = 0 → ∃ L : (Fin n → ℂ) →L[ℝ] (Fin (n - 1) → ℂ), HasFDerivAt F L x ∧ (∀ v, L v = 0 ↔ ∃ c : ℂ, v = c • x) ∧
      ∀ ψ : (Fin (n - 1) → ℂ) →ₗ[ℂ] (Fin n → ℂ), Function.Injective ψ → x ∉ LinearMap.range ψ →
        0 < LinearMap.det ((L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)) ∘ₗ ψ.restrictScalars ℝ)) := by
  have e := F_eq_sysMap hF
  have h0 : F x = 0 ↔ ConstOnCircle n H x := (theorem_1_3_i_zeros hF x).trans const_iff
  have h1 := constOnCircle_iff_of_ge_neg_one hn hH hx
  refine ⟨h0.trans const_iff.symm, (h0.trans h1).trans (isRegularPolygon_iff_exists (by omega) x), fun h => ?_⟩
  obtain ⟨-, L, hL, hker, hdet⟩ := nondegenerate_E hn hH (h1.1 (h0.1 h))
  exact ⟨L, by rw [e]; exact hL, hker, hdet⟩

/-- **Theorem 1.3(i)** (and Theorem 1.5(i), where `H ≥ -1` is allowed), the index, in the words of the paper: at a zero `x ≠ 0` the real
derivative `L` of `F` has the kernel `ℂ x`, and its restriction to the orthogonal complement of `ℂ x` has a positive determinant with
respect to the real bases `e_1, i e_1, e_2, i e_2, …` which belong to any complex basis `b` of the complement and to the standard basis of
`ℂ^(n-1)`.  (`b.equivFun.symm` is the isomorphism from `ℂ^(n-1)` to the complement given by the basis `b`.) -/
theorem theorem_1_5_i_index {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : -1 ≤ H) {F : EuclideanSpace ℂ (Fin n) → Fin (n - 1) → ℂ}
    (hF : ∀ x i, F x i = (-1) ^ ((i : ℕ) + 1) * ((1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi),
      ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ (n - 1) : ℝ) : ℂ) *
        Complex.exp ((((i : ℕ) + 1 : ℕ) : ℂ) * t * Complex.I)))
    {x : EuclideanSpace ℂ (Fin n)} (hx : x ≠ 0) (h0 : F x = 0) :
    ∃ L : EuclideanSpace ℂ (Fin n) →L[ℝ] (Fin (n - 1) → ℂ), HasFDerivAt F L x ∧ (∀ v, L v = 0 ↔ v ∈ Submodule.span ℂ {x}) ∧
      ∀ b : Module.Basis (Fin (n - 1)) ℂ (Submodule.span ℂ {x})ᗮ,
        0 < LinearMap.det ((L : EuclideanSpace ℂ (Fin n) →ₗ[ℝ] (Fin (n - 1) → ℂ)) ∘ₗ ((Submodule.span ℂ {x})ᗮ.subtype ∘ₗ
          (b.equivFun.symm : (Fin (n - 1) → ℂ) →ₗ[ℂ] (Submodule.span ℂ {x})ᗮ)).restrictScalars ℝ) := by
  have hx' : x.ofLp ≠ 0 := fun h => hx (by ext j; simpa using congrFun h j)
  obtain ⟨-, -, h⟩ := theorem_1_5_i_nondegenerate hn hH (F := fun v => F (WithLp.toLp 2 v)) (fun v i => hF (WithLp.toLp 2 v) i) hx'
  obtain ⟨L, hL, hker, hdet⟩ := h h0
  let ι : EuclideanSpace ℂ (Fin n) →L[ℝ] (Fin n → ℂ) := (PiLp.continuousLinearEquiv 2 ℝ (fun _ : Fin n => ℂ) : _ →L[ℝ] _)
  refine ⟨L.comp ι, HasFDerivAt.comp x (show HasFDerivAt (fun v => F (WithLp.toLp 2 v)) L (ι x) from hL) ι.hasFDerivAt,
    fun v => ?_, fun b => ?_⟩
  · rw [ContinuousLinearMap.comp_apply, hker, Submodule.mem_span_singleton]
    constructor
    · rintro ⟨c, hc⟩; exact ⟨c, by ext j; exact (congrFun hc j).symm⟩
    · rintro ⟨c, rfl⟩; exact ⟨c, rfl⟩
  · let e : EuclideanSpace ℂ (Fin n) →ₗ[ℂ] (Fin n → ℂ) := (WithLp.linearEquiv 2 ℂ (Fin n → ℂ) : _ →ₗ[ℂ] _)
    have he : Function.Injective e := (WithLp.linearEquiv 2 ℂ (Fin n → ℂ)).injective
    refine hdet (e ∘ₗ ((Submodule.span ℂ {x})ᗮ.subtype ∘ₗ (b.equivFun.symm : (Fin (n - 1) → ℂ) →ₗ[ℂ] (Submodule.span ℂ {x})ᗮ)))
      (he.comp ((Submodule.injective_subtype _).comp b.equivFun.symm.injective)) ?_
    rintro ⟨y, hy⟩
    have h1 : ((b.equivFun.symm y : (Submodule.span ℂ {x})ᗮ) : EuclideanSpace ℂ (Fin n)) = x := he hy
    have h2 : x ∈ (Submodule.span ℂ {x})ᗮ := by
      have h3 := (b.equivFun.symm y).2
      rwa [h1] at h3
    exact hx (inner_self_eq_zero.1 (Submodule.mem_orthogonal_singleton_iff_inner_right.1 h2))

/-- **Theorem 1.3(ii)** (and Theorem 1.5(i), where `H ≥ -1` is allowed), stability: the distance of `x` from the set of regular
`n`-gons is bounded by the coefficients of `e^{-ikt}` in `∑_j (H + |e^{it} - x_j|²)^(n-1)`, `1 ≤ k ≤ n - 1`. -/
theorem theorem_1_5_i_stability {n : ℕ} (hn : 2 ≤ n) : ∃ C : ℝ, ∀ H : ℝ, -1 ≤ H → ∀ x : EuclideanSpace ℂ (Fin n), x ≠ 0 →
    Metric.infDist x {y : EuclideanSpace ℂ (Fin n) | ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
        y j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)} ≤
      C * ‖x‖ * √(∑ k ∈ Icc 1 (n - 1), ‖(1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi),
          ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ (n - 1) : ℝ) : ℂ) * Complex.exp (k * t * Complex.I)‖ ^ 2 /
        (‖x‖ ^ (2 * k) * (1 + H + ‖x‖ ^ 2) ^ (2 * (n - 1 - k)))) := by
  obtain ⟨C, -, h⟩ := stability_of_ge_neg_one hn
  refine ⟨C, fun H hH x hx => ?_⟩
  have hx' : x.ofLp ≠ 0 := fun h0 => hx (by ext j; simpa using congrFun h0 j)
  obtain ⟨y, hy, hle⟩ := h H hH x.ofLp hx'
  have e1 : enorm2 x.ofLp = ‖x‖ := enorm2_eq _
  have e2 : (enorm2 fun j => x.ofLp j - y j) = dist x (WithLp.toLp 2 y : EuclideanSpace ℂ (Fin n)) := by
    rw [enorm2_eq, dist_eq_norm]; rfl
  have e3 : ∀ k ∈ Icc 1 (n - 1), Complex.normSq (E n H k x.ofLp) = ‖(1 / (2 * Real.pi) : ℂ) * ∫ t in (0 : ℝ)..(2 * Real.pi),
      ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ (n - 1) : ℝ) : ℂ) * Complex.exp (k * t * Complex.I)‖ ^ 2 := by
    intro k hk
    rw [E_eq_integral H x.ofLp (mem_Icc.1 hk).1 (mem_Icc.1 hk).2, Complex.normSq_eq_norm_sq, norm_mul, norm_pow, norm_neg,
      norm_one, one_pow, one_mul]
  rw [e1, e2, Finset.sum_congr rfl fun k hk => by rw [e3 k hk]] at hle
  exact (Metric.infDist_le_dist_of_mem ((isRegularPolygon_iff_exists (by omega) y).1 hy)).trans hle

/-- **Theorem 1.3(iii)**. -/
theorem theorem_1_3_iii {n : ℕ} (hn : 2 ≤ n) : ∃ η : ℝ, 0 < η ∧ ∀ H : ℝ, -η < H → ∀ x : Fin n → ℂ, x ≠ 0 →
    ((∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c) ↔
      ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
        x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)) := by
  obtain ⟨η, h1, h2⟩ := exists_negative_shift hn
  refine ⟨η, h1, fun H hH x hx => ?_⟩
  rw [← isRegularPolygon_iff_exists (by omega) x, const_iff]
  exact h2 H hH x hx

/-! ### Theorem 1.4 -/

/-- **Theorem 1.4**: the exact range of the shift `H`. -/
theorem theorem_1_4 {n : ℕ} (hn : 3 ≤ n) (H : ℝ) :
    (∀ x : Fin n → ℂ, x ≠ 0 → ((∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c) ↔
      ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
        x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I))) ↔ -1 ≤ H := by
  rw [← shift_range hn]
  refine forall_congr' fun x => imp_congr_right fun _ => ?_
  rw [← isRegularPolygon_iff_exists (by omega) x, const_iff]

/-! ### Theorem 1.5(ii) -/

/-- **Theorem 1.5(ii)**: for `H < -1` and `ρ² = n (-1 - H)` there is a solution of norm `ρ` that is not a regular `n`-gon, and for even
`n` there are infinitely many solutions of norm `ρ` modulo rotation (no finite set contains one of every class).  By
`theorem_1_3_i_zeros` the solutions are the zeros of the section `F`. -/
theorem theorem_1_5_ii {n : ℕ} (hn : 3 ≤ n) {H ρ : ℝ} (hH : H < -1) (hρ : 0 < ρ) (hρH : ρ ^ 2 = n * (-1 - H)) :
    (∃ x : EuclideanSpace ℂ (Fin n), ‖x‖ = ρ ∧ (∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c) ∧
      ¬ ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
        x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)) ∧
    (Even n → ∀ S : Finset (EuclideanSpace ℂ (Fin n)), ∃ y : EuclideanSpace ℂ (Fin n), ‖y‖ = ρ ∧
      (∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - y j‖ ^ 2) ^ (n - 1) = c) ∧ ¬ ∃ x ∈ S, ∃ u : ℂ, ‖u‖ = 1 ∧ y = u • x) := by
  constructor
  · obtain ⟨x, hx⟩ := shift_exists_irregular hn hH hρH
    refine ⟨WithLp.toLp 2 x.1, (sum_normSq_iff _ hρ).1 x.2.1, const_iff.2 x.2.2, ?_⟩
    rw [isRegularPolygon_iff_exists (by omega) x.1] at hx
    exact hx
  · intro he S
    by_contra! h
    have hinf := shift_infinite_of_even hn he hH hρH
    have h1 : ∀ q : Quotient (rotSetoid n H ρ), ∃ x : S, ∃ u : ℂ, ‖u‖ = 1 ∧
        (WithLp.toLp 2 q.out.1 : EuclideanSpace ℂ (Fin n)) = u • x.1 := by
      intro q
      obtain ⟨x, hx, hu⟩ := h (WithLp.toLp 2 q.out.1) ((sum_normSq_iff _ hρ).1 q.out.2.1) (const_iff.2 q.out.2.2)
      exact ⟨⟨x, hx⟩, hu⟩
    choose f u hu hf using h1
    refine hinf.not_finite (Finite.of_injective f fun q q' hqq => ?_)
    rw [← q.out_eq, ← q'.out_eq, mk_eq_iff]
    have hu0 : u q ≠ 0 := norm_ne_zero_iff.1 (by rw [hu]; exact one_ne_zero)
    refine ⟨u q' * (u q)⁻¹, by rw [norm_mul, norm_inv, hu, hu, inv_one, one_mul], ?_⟩
    rw [hf q', hf q, hqq, smul_smul, inv_mul_cancel_right₀ hu0]

/-- **Theorem 1.5**, last sentence: for every norm `ρ > 0` there are exactly `(n-1)!` solutions modulo rotation if and only if
`H ≥ -1`.  By `theorem_1_3_i_zeros` the solutions are the zeros of the section `F`. -/
theorem theorem_1_5_last {n : ℕ} (hn : 3 ≤ n) (H : ℝ) :
    (∀ ρ : ℝ, 0 < ρ → ∃ S : Finset (EuclideanSpace ℂ (Fin n)), S.card = (n - 1).factorial ∧
      (∀ x ∈ S, ‖x‖ = ρ ∧ ∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c) ∧
      ∀ y : EuclideanSpace ℂ (Fin n), ‖y‖ = ρ → (∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - y j‖ ^ 2) ^ (n - 1) = c) →
        ∃! x, x ∈ S ∧ ∃ u : ℂ, ‖u‖ = 1 ∧ y = u • x) ↔ -1 ≤ H := by
  rw [← shift_card_iff hn H]
  exact forall_congr' fun ρ => forall_congr' fun hρ => (card_iff H hρ (Nat.factorial_ne_zero _)).symm

/-! ### Theorem 1.6 -/

/-- **Theorem 1.6(i)**: for `n ≤ 4` and nondecreasing functions `g_k` on `[0, ∞)` that are positive on `(0, ∞)`, the zeros `x ≠ 0` of
the system are the regular `n`-gons.  (That the `g_k` are continuously differentiable is not needed.) -/
theorem theorem_1_6_i {n : ℕ} (hn : 2 ≤ n) (hn4 : n ≤ 4) {g : ℕ → ℝ → ℝ}
    (hpos : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ y, 0 < y → 0 < g k y)
    (hmono : ∀ k, 1 ≤ k → k ≤ n - 1 → MonotoneOn (g k) (Set.Ici 0)) {x : Fin n → ℂ} (hx : x ≠ 0) :
    (∀ k, 1 ≤ k → k ≤ n - 1 → ∑ j, x j ^ k * ((g k (‖x j‖ ^ 2) : ℝ) : ℂ) = 0) ↔
      ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
        x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I) := by
  rw [← isRegularPolygon_iff_exists (by omega) x,
    ← regular_of_monotone hn hn4 hpos (fun k h1 h2 => (hmono k h1 h2).mono Set.Ioi_subset_Ici_self) hx]
  simp only [sys, Complex.normSq_eq_norm_sq]

/-- **Theorem 1.6(ii)**: for every `n ≥ 5` there are polynomials `g_k` with nonnegative coefficients and `g_k(0) > 0` for which the
system has a zero with pairwise different coordinates that is not a regular `n`-gon. -/
theorem theorem_1_6_ii {n : ℕ} (hn : 5 ≤ n) : ∃ (g : ℕ → Polynomial ℝ) (x : Fin n → ℂ),
    (∀ k, 1 ≤ k → k ≤ n - 1 → (∀ i, 0 ≤ (g k).coeff i) ∧ 0 < (g k).eval 0) ∧ (∀ i j, i ≠ j → x i ≠ x j) ∧
    (∀ k, 1 ≤ k → k ≤ n - 1 → ∑ j, x j ^ k * (((g k).eval (‖x j‖ ^ 2) : ℝ) : ℂ) = 0) ∧
    ¬ ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
        x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I) := by
  obtain ⟨g, x, h1, h2, h3, h4⟩ := exists_irregular_zero hn
  refine ⟨g, x, fun k hk hk' => ⟨(h1 k hk hk').1, ?_⟩, fun i j hij h => hij (h2 h), fun k hk hk' => ?_, ?_⟩
  · rw [← Polynomial.coeff_zero_eq_eval_zero]; exact (h1 k hk hk').2
  · have h := h4 k hk hk'
    simpa only [sys, Complex.normSq_eq_norm_sq] using h
  · rwa [isRegularPolygon_iff_exists (by omega) x] at h3

/-! ### Proposition 4.1 -/

/-- `∏_{i<j} ((m-i)² - k²) = j!² C(m-k, j) C(m+k, j)` for `k ≤ m`. -/
theorem nodeProd_eq_choose (m k j : ℕ) (hk : k ≤ m) :
    nodeProd m j k = (j.factorial : ℝ) ^ 2 * ((m - k).choose j : ℝ) * ((m + k).choose j : ℝ) := by
  have h : ∀ j : ℕ, nodeProd m j k = ((m - k).descFactorial j : ℝ) * ((m + k).descFactorial j : ℝ) := by
    intro j
    induction j with
    | zero => simp [nodeProd_zero]
    | succ j ih =>
      rw [nodeProd_succ, ih, Nat.descFactorial_succ, Nat.descFactorial_succ]
      push_cast
      rcases Nat.lt_or_ge (m - k) j with h | h
      · rw [Nat.descFactorial_eq_zero_iff_lt.2 h]; simp
      · have h1 : ((m - k - j : ℕ) : ℝ) = (m : ℝ) - k - j := by rw [Nat.cast_sub h, Nat.cast_sub hk]
        have h2 : ((m + k - j : ℕ) : ℝ) = (m : ℝ) + k - j := by rw [Nat.cast_sub (by omega)]; push_cast; ring
        rw [h1, h2]; ring
  rw [h j, Nat.descFactorial_eq_factorial_mul_choose, Nat.descFactorial_eq_factorial_mul_choose]
  push_cast; ring

/-- **Proposition 4.1**: `Q_j(θ) = ∑_{|k| ≤ m-j} (n - |k|) C(m-|k|, j) C(m+|k|, j) e^{ikθ} ≥ 0`. -/
theorem proposition_4_1 {n m j : ℕ} (hn : 2 ≤ n) (hm : m = n - 1) (hj : j ≤ m) (θ : ℝ) : ∃ q : ℝ, 0 ≤ q ∧
    ∑ k ∈ Icc (-((m - j : ℕ) : ℤ)) ((m - j : ℕ) : ℤ),
      ((((n : ℝ) - |(k : ℝ)|) * ((m - k.natAbs).choose j : ℝ) * ((m + k.natAbs).choose j : ℝ) : ℝ) : ℂ) *
        Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I) = (q : ℂ) := by
  obtain ⟨l, rfl⟩ : ∃ l, n = l + 1 := ⟨n - 1, by omega⟩
  obtain rfl : m = l := by omega
  refine ⟨cosPoly (kerCoeff m j) m θ / (j.factorial : ℝ) ^ 2,
    div_nonneg (cosPoly_kerCoeff_nonneg m j hj θ) (by positivity), ?_⟩
  set φ : ℝ → ℝ := fun x => ∏ i ∈ range j, (((m : ℝ) - i) ^ 2 - x) with hφ
  have e1 := cosine_sum_eq_exp m φ θ
  have e2 : cosPoly (kerCoeff m j) m θ = _ := cosine_sum_eq m φ θ
  have hm1 : ((m : ℝ) + 1) ≠ 0 := by positivity
  rw [e2, div_eq_mul_inv, mul_comm, ← mul_assoc, Complex.ofReal_mul, ← e1, Finset.mul_sum]
  have hsq : ∀ k : ℤ, (k : ℝ) ^ 2 = ((k.natAbs : ℕ) : ℝ) ^ 2 := fun k => by rw [Nat.cast_natAbs, Int.cast_abs, sq_abs]
  refine Finset.sum_subset_zero_on_sdiff ?_ ?_ ?_
  · intro k hk
    rw [Finset.mem_Icc] at hk; rw [Finset.mem_Ioo]
    push_cast at hk ⊢
    omega
  · intro k hk
    rw [Finset.mem_sdiff, Finset.mem_Ioo, Finset.mem_Icc] at hk
    have hk1 : k.natAbs ≤ m := by push_cast at hk; omega
    have hk2 : m - k.natAbs < j := by push_cast at hk; omega
    have h0 : φ ((k : ℝ) ^ 2) = 0 := by
      have h := nodeProd_eq_choose m k.natAbs j hk1
      rw [Nat.choose_eq_zero_of_lt hk2] at h
      rw [hsq]; simpa [nodeProd, hφ] using h
    rw [h0]; simp
  · intro k hk
    rw [Finset.mem_Icc] at hk
    have hk1 : k.natAbs ≤ m := by omega
    have h0 : φ ((k : ℝ) ^ 2) = (j.factorial : ℝ) ^ 2 * ((m - k.natAbs).choose j : ℝ) * ((m + k.natAbs).choose j : ℝ) := by
      rw [hsq, ← nodeProd_eq_choose m k.natAbs j hk1]; rfl
    rw [h0, ← mul_assoc, ← Complex.ofReal_mul]
    congr 2
    push_cast
    field_simp

/-! ### Section 2 and Theorem 7.4 -/

/-- **Lemma 2.1**, last sentence: the functions `h_k` with `0 ≤ k ≤ p` are continuous and positive (here even for all real `y`; the
formula is symmetric in `y`).  For `p < 1` only `k = 0` occurs. -/
theorem lemma_2_1_positive {p : ℝ} (hp : 0 < p) {k : ℕ} (hk : (k : ℝ) ≤ p) {h : ℝ → ℝ}
    (hh : ∀ y, h y = (-1) ^ k / (2 * Real.pi) *
      ∫ ψ in (0 : ℝ)..(2 * Real.pi), (2 * Real.cosh y - 2 * Real.cos ψ) ^ p * Real.cos (k * ψ)) :
    Continuous h ∧ ∀ y, 0 < h y := by
  rcases le_or_gt 1 p with h1 | h1
  · have e : h = fun y => rexpG p k (2 * Real.cosh y) / (2 * Real.pi) :=
      funext fun y => (hh y).trans (AsStated.h_eq (by linarith) k y)
    rw [e]
    exact ⟨((rexp_continuous_C (by linarith) k).comp (continuous_const.mul Real.continuous_cosh)).div_const _,
      fun y => div_pos (rexp_pos h1 (by linarith) (AsStated.two_le_two_cosh y)) (by positivity)⟩
  · obtain rfl : k = 0 := Nat.lt_one_iff.1 (by exact_mod_cast hk.trans_lt h1)
    have hc : Continuous fun q : ℝ × ℝ => (2 * Real.cosh q.1 - 2 * Real.cos q.2) ^ p * Real.cos ((0 : ℕ) * q.2) :=
      Continuous.mul (Continuous.rpow_const (by fun_prop) fun _ => Or.inr hp.le) (by fun_prop)
    refine ⟨?_, fun y => ?_⟩
    · rw [show h = _ from funext hh]
      exact continuous_const.mul (intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' hc _ _)
    · rw [hh]
      refine mul_pos (by simp; positivity) (intervalIntegral.intervalIntegral_pos_of_pos_on
        ((hc.comp (by fun_prop : Continuous fun ψ : ℝ => (y, ψ))).intervalIntegrable _ _) (fun ψ hψ => ?_) (by positivity))
      simp only [Nat.cast_zero, zero_mul, Real.cos_zero, mul_one]
      have h2 : Real.cos ψ ≠ 1 := fun h2 => hψ.1.ne' ((Real.cos_eq_one_iff_of_lt_of_lt (by linarith [hψ.1, Real.pi_pos]) hψ.2).1 h2)
      exact Real.rpow_pos_of_pos (by linarith [AsStated.two_le_two_cosh y, lt_of_le_of_ne (Real.cos_le_one ψ) h2]) p

theorem integral_sub_cos {p : ℝ} (hp : 0 ≤ p) (C : ℝ) :
    ∫ ψ in (0 : ℝ)..(2 * Real.pi), (C - 2 * Real.cos ψ) ^ p = rexpG p (0 : ℕ) C := by
  have hc : Continuous fun t : ℝ => (((C + 2 * Real.cos t) ^ p : ℝ) : ℂ) :=
    Complex.continuous_ofReal.comp (rexp_continuous_base (Or.inr hp))
  have h := rexp_shift hc (fun t => by simp only [Real.cos_add_two_pi]) Real.pi
  have e : ∀ t : ℝ, (C + 2 * Real.cos (t - Real.pi)) ^ p = (C - 2 * Real.cos t) ^ p := by
    intro t; rw [Real.cos_sub_pi]; ring_nf
  simp only [e] at h
  rw [intervalIntegral.integral_ofReal, intervalIntegral.integral_ofReal] at h
  rw [Complex.ofReal_injective h]
  unfold rexpG
  refine intervalIntegral.integral_congr fun t _ => ?_
  simp

theorem two_le_cc {H r : ℝ} (hr : 0 < r) (hA : 0 ≤ H + (1 - r) ^ 2) : 2 ≤ cc H r := by
  unfold cc; rw [le_div_iff₀ hr]; nlinarith

theorem f0_eq {p H r : ℝ} (hp : 0 ≤ p) (hr : 0 < r) (hA : 0 ≤ H + (1 - r) ^ 2) :
    1 / (2 * Real.pi) * ∫ ψ in (0 : ℝ)..(2 * Real.pi), (H + 1 + r ^ 2 - 2 * r * Real.cos ψ) ^ p =
      r ^ p * rexpG p (0 : ℕ) (cc H r) / (2 * Real.pi) := by
  have hC := two_le_cc hr hA
  have e : ∀ ψ : ℝ, (H + 1 + r ^ 2 - 2 * r * Real.cos ψ) ^ p = r ^ p * (cc H r - 2 * Real.cos ψ) ^ p := by
    intro ψ
    rw [← Real.mul_rpow hr.le (by linarith [Real.cos_le_one ψ])]
    congr 1
    unfold cc; field_simp
  simp only [e]
  rw [intervalIntegral.integral_const_mul, integral_sub_cos hp]
  ring

/-- **Lemma 2.3**: `p ≥ 1`, `H > -1`, and `r > s > 0` are admissible, that is, `H + (1 - r)² ≥ 0` and `H + (1 - s)² ≥ 0`.  Then
`f_0(r) > f_0(s)` and `r^(-2p) f_0(r) < s^(-2p) f_0(s)`. -/
theorem lemma_2_3 {p H : ℝ} (hp : 1 ≤ p) (hH : -1 < H) {f₀ : ℝ → ℝ}
    (hf : ∀ r, f₀ r = 1 / (2 * Real.pi) * ∫ ψ in (0 : ℝ)..(2 * Real.pi), (H + 1 + r ^ 2 - 2 * r * Real.cos ψ) ^ p)
    {r s : ℝ} (hs : 0 < s) (hsr : s < r) (hAr : 0 ≤ H + (1 - r) ^ 2) (hAs : 0 ≤ H + (1 - s) ^ 2) :
    f₀ s < f₀ r ∧ r ^ (-2 * p) * f₀ r < s ^ (-2 * p) * f₀ s := by
  have hr : 0 < r := hs.trans hsr
  have hCr := two_le_cc hr hAr
  have hCs := two_le_cc hs hAs
  have h0 : ((0 : ℕ) : ℝ) - 1 < p := by push_cast; linarith
  have hgr := rexp_pos hp h0 hCr
  have hgs := rexp_pos hp h0 hCs
  have hl : 0 < Real.log r - Real.log s := sub_pos.2 (Real.log_lt_log hs hsr)
  have hcc := rexp_log_cc hH hr hs hsr.ne'
  rw [abs_of_pos hl] at hcc
  have hL : |Real.log (rexpG p (0 : ℕ) (cc H r)) - Real.log (rexpG p (0 : ℕ) (cc H s))| ≤
      p * |Real.log (cc H r) - Real.log (cc H s)| := by
    have hr0 : 0 < cc H r := by linarith
    have hs0 : 0 < cc H s := by linarith
    rcases le_total (cc H s) (cc H r) with h | h
    · rw [abs_of_nonneg (sub_nonneg.2 (Real.log_le_log hs0 h))]; exact rexp_log_zero hp hCs h
    · rw [abs_sub_comm, abs_sub_comm (Real.log (cc H r)), abs_of_nonneg (sub_nonneg.2 (Real.log_le_log hr0 h))]
      exact rexp_log_zero hp hCr h
  obtain ⟨h1, h2⟩ := abs_lt.1 (hL.trans_lt (mul_lt_mul_of_pos_left hcc (by linarith)))
  have h2pi : 0 < 2 * Real.pi := by positivity
  rw [hf, hf, f0_eq (by linarith) hr hAr, f0_eq (by linarith) hs hAs]
  have er : rexpG p (0 : ℕ) (cc H r) = Real.exp (Real.log (rexpG p (0 : ℕ) (cc H r))) := (Real.exp_log hgr).symm
  have es : rexpG p (0 : ℕ) (cc H s) = Real.exp (Real.log (rexpG p (0 : ℕ) (cc H s))) := (Real.exp_log hgs).symm
  constructor
  · refine div_lt_div_of_pos_right ?_ h2pi
    rw [er, es, Real.rpow_def_of_pos hr, Real.rpow_def_of_pos hs, ← Real.exp_add, ← Real.exp_add, Real.exp_lt_exp]
    linarith
  · rw [← mul_div_assoc, ← mul_div_assoc]
    refine div_lt_div_of_pos_right ?_ h2pi
    rw [er, es, ← mul_assoc, ← mul_assoc, ← Real.rpow_add hr, ← Real.rpow_add hs, Real.rpow_def_of_pos hr,
      Real.rpow_def_of_pos hs, ← Real.exp_add, ← Real.exp_add, Real.exp_lt_exp]
    linarith

/-- **Theorem 7.4**: a real exponent `p ≥ n - 1`, a shift `H > -1`, a point `x ≠ 0`, and nonnegative summands on the unit circle.  If
the Fourier coefficients of the orders `1, …, n - 1` vanish, then the points `x_j` form a regular `n`-gon, and conversely. -/
theorem theorem_7_4 {n : ℕ} (hn : 2 ≤ n) {p : ℝ} (hp : (n : ℝ) - 1 ≤ p) {H : ℝ} (hH : -1 < H) {x : Fin n → ℂ} (hx : x ≠ 0)
    (hadm : ∀ j, ∀ z : ℂ, ‖z‖ = 1 → 0 ≤ H + ‖z - x j‖ ^ 2) :
    (∀ k : ℕ, 1 ≤ k → k ≤ n - 1 → ∫ t in (0 : ℝ)..(2 * Real.pi),
      ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ p : ℝ) : ℂ) * Complex.exp (-(k * t) * Complex.I) = 0) ↔
      ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
        x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I) := by
  rw [← isRegularPolygon_iff_exists (by omega) x, ← realExponent_iff hn hp hH hx fun j z hz => ?_]
  · simp only [fourierR, potentialR, Complex.normSq_eq_norm_sq]
  · rw [Complex.normSq_eq_norm_sq]; exact hadm j z ((norm_eq_one_iff z).2 hz)

/-! ### Proposition 8.5 -/

/-- **Proposition 8.5(i)**: if `g_1, …, g_(n-1)` are nonzero polynomials with nonnegative coefficients whose degrees are bounded as in
the conjecture, `deg g_k ≤ n - 1 - k`, and `n ≤ 10`, then the zeros `x ≠ 0` of the system are the regular `n`-gons. -/
theorem proposition_8_5_i {n : ℕ} (hn : 2 ≤ n) (hn' : n ≤ 10) (g : ℕ → Polynomial ℝ) (h0 : ∀ k, 1 ≤ k → k ≤ n - 1 → g k ≠ 0)
    (hc : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ i, 0 ≤ (g k).coeff i) (hdeg : ∀ k, 1 ≤ k → k ≤ n - 1 → (g k).natDegree ≤ n - 1 - k)
    {x : Fin n → ℂ} (hx : x ≠ 0) :
    (∀ k, 1 ≤ k → k ≤ n - 1 → ∑ j, x j ^ k * (((g k).eval (‖x j‖ ^ 2) : ℝ) : ℂ) = 0) ↔
      ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
        x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I) := by
  rw [← isRegularPolygon_iff_exists (by omega) x, ← regular_of_bounded_degree hn hn' g h0 hc hdeg hx]
  simp only [sys, Complex.normSq_eq_norm_sq]

/-- **Proposition 8.5(ii)**: for every `n ≥ 45` there are polynomials `g_k` with nonnegative coefficients, `g_k(0) > 0` and
`deg g_k ≤ n - 1 - k` for which the system has a zero `x ≠ 0` that is not a regular `n`-gon. -/
theorem proposition_8_5_ii {n : ℕ} (hn : 45 ≤ n) : ∃ (g : ℕ → Polynomial ℝ) (x : Fin n → ℂ),
    (∀ k, 1 ≤ k → k ≤ n - 1 → (∀ i, 0 ≤ (g k).coeff i) ∧ 0 < (g k).eval 0 ∧ (g k).natDegree ≤ n - 1 - k) ∧ x ≠ 0 ∧
    (∀ k, 1 ≤ k → k ≤ n - 1 → ∑ j, x j ^ k * (((g k).eval (‖x j‖ ^ 2) : ℝ) : ℂ) = 0) ∧
    ¬ ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
        x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I) := by
  obtain ⟨g, x, h1, h2, h3, h4⟩ := exists_irregular_zero_of_bounded_degree hn
  refine ⟨g, x, fun k hk hk' => ⟨(h1 k hk hk').1, ?_, (h1 k hk hk').2.2⟩, h2, fun k hk hk' => ?_, ?_⟩
  · rw [← Polynomial.coeff_zero_eq_eval_zero]; exact (h1 k hk hk').2.1
  · have h := h4 k hk hk'
    simpa only [sys, Complex.normSq_eq_norm_sq] using h
  · rwa [isRegularPolygon_iff_exists (by omega) x] at h3

end NR.Literal
