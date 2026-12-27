module

public import NRConjecture.Defs

@[expose] public section

/-!
# Power sums: roots of unity, regular polygons, and Lemma L1 (algebraic core)
-/

open Finset

namespace NR

/-- Root-of-unity power-sum lemma: `∑_{j<n} ζ^(jk) = 0` when `n ∤ k`. -/
theorem primitiveRoot_pow_sum {R : Type*} [CommRing R] [IsDomain R] {ζ : R} {n k : ℕ}
    (hζ : IsPrimitiveRoot ζ n) (hk : ¬ n ∣ k) : ∑ j ∈ range n, ζ ^ (j * k) = 0 := by
  have h1 : ζ ^ k ≠ 1 := fun h => hk ((hζ.pow_eq_one_iff_dvd k).1 h)
  have h2 : (ζ ^ k) ^ n = 1 := by rw [← pow_mul, mul_comm, pow_mul, hζ.pow_eq_one, one_pow]
  have h3 : (∑ j ∈ range n, (ζ ^ k) ^ j) * (ζ ^ k - 1) = 0 := by rw [geom_sum_mul, h2, sub_self]
  have h4 : ∑ j ∈ range n, (ζ ^ k) ^ j = 0 :=
    (mul_eq_zero.1 h3).resolve_right (sub_ne_zero.2 h1)
  rw [← h4]
  refine sum_congr rfl fun j _ => ?_
  rw [← pow_mul, mul_comm]

/-- The power sums `p_1, …, p_{n-1}` of the vertices of a regular `n`-gon centred at 0 vanish. -/
theorem IsRegularPolygon.psum_eq_zero {n : ℕ} {x : Fin n → ℂ} (hx : IsRegularPolygon x)
    {k : ℕ} (hk0 : 0 < k) (hkn : k < n) : ∑ j, x j ^ k = 0 := by
  classical
  obtain ⟨hinj, a, ha, hxa⟩ := hx
  have hn : 0 < n := by omega
  have hex : ∃ i j, x i ^ k ≠ x j ^ k := by
    by_contra hcon
    push Not at hcon
    let i0 : Fin n := ⟨0, hn⟩
    have hsub : (univ.image x) ⊆ (Polynomial.nthRoots k (x i0 ^ k)).toFinset := by
      intro y hy
      obtain ⟨j, -, rfl⟩ := Finset.mem_image.1 hy
      rw [Multiset.mem_toFinset, Polynomial.mem_nthRoots hk0]
      exact hcon j i0
    have h1 : (univ.image x).card = n := by
      rw [Finset.card_image_of_injective _ hinj, Finset.card_univ, Fintype.card_fin]
    have h2 := Finset.card_le_card hsub
    have h3 := Multiset.toFinset_card_le (Polynomial.nthRoots k (x i0 ^ k))
    have h4 := Polynomial.card_nthRoots k (x i0 ^ k)
    omega
  obtain ⟨i, j, hij⟩ := hex
  have hxj : x j ≠ 0 := by
    intro h; apply ha; rw [← hxa j, h, zero_pow hn.ne']
  obtain ⟨ω, hω⟩ : ∃ ω : ℂ, ω = x i / x j := ⟨_, rfl⟩
  have hωn : ω ^ n = 1 := by rw [hω, div_pow, hxa, hxa, div_self ha]
  have hωk : ω ^ k ≠ 1 := by
    intro h; apply hij
    rw [hω, div_pow, div_eq_one_iff_eq (pow_ne_zero _ hxj)] at h; exact h
  have hω0 : ω ≠ 0 := by
    intro h; rw [h, zero_pow hn.ne'] at hωn; exact zero_ne_one hωn
  obtain ⟨S, hS⟩ : ∃ S : Finset ℂ, S = univ.image x := ⟨_, rfl⟩
  have hScard : S.card = n := by
    rw [hS, Finset.card_image_of_injective _ hinj, Finset.card_univ, Fintype.card_fin]
  have hSmem : ∀ y, y ∈ S ↔ y ^ n = a := by
    have hsub : S ⊆ (Polynomial.nthRoots n a).toFinset := by
      intro y hy
      rw [hS] at hy
      obtain ⟨j, -, rfl⟩ := Finset.mem_image.1 hy
      rw [Multiset.mem_toFinset, Polynomial.mem_nthRoots hn]; exact hxa j
    have hle : (Polynomial.nthRoots n a).toFinset.card ≤ S.card := by
      rw [hScard]; exact (Multiset.toFinset_card_le _).trans (Polynomial.card_nthRoots n a)
    have heq := Finset.eq_of_subset_of_card_le hsub hle
    intro y; rw [heq, Multiset.mem_toFinset, Polynomial.mem_nthRoots hn]
  have hinjω : Function.Injective (fun y : ℂ => ω * y) := mul_right_injective₀ hω0
  have himg : S.image (fun y => ω * y) = S := by
    apply Finset.eq_of_subset_of_card_le
    · intro y hy
      obtain ⟨y', hy', rfl⟩ := Finset.mem_image.1 hy
      rw [hSmem] at hy' ⊢
      rw [mul_pow, hωn, one_mul, hy']
    · rw [Finset.card_image_of_injective _ hinjω]
  have hsum : ∑ j, x j ^ k = ∑ y ∈ S, y ^ k := by
    rw [hS, Finset.sum_image (fun a _ b _ h => hinj h)]
  have hP : ∑ y ∈ S, y ^ k = ω ^ k * ∑ y ∈ S, y ^ k := by
    conv_lhs => rw [← himg]
    rw [Finset.sum_image (fun a _ b _ h => hinjω h), Finset.mul_sum]
    exact Finset.sum_congr rfl fun y _ => mul_pow _ _ _
  rw [hsum]
  have hfin : (ω ^ k - 1) * ∑ y ∈ S, y ^ k = 0 := by rw [sub_mul, one_mul, ← hP, sub_self]
  exact (mul_eq_zero.1 hfin).resolve_left (sub_ne_zero.2 hωk)

open Polynomial in
/-- **Lemma L1, algebraic core.** If the power sums `p_1, …, p_{n-1}` of `n ≥ 1` complex numbers
vanish, then `∏ (X - x_j) = X^n - a` (Newton identities + Vieta). -/
theorem prod_X_sub_C_of_psum_eq_zero {n : ℕ} (hn : 0 < n) (x : Fin n → ℂ)
    (h : ∀ k, 0 < k → k < n → ∑ j, x j ^ k = 0) :
    ∃ a : ℂ, ∏ j, (X - C (x j)) = X ^ n - C a := by
  classical
  obtain ⟨s, hs⟩ : ∃ s : Multiset ℂ, s = (univ : Finset (Fin n)).val.map x := ⟨_, rfl⟩
  have hcard : Multiset.card s = n := by simp [hs]
  have hes : ∀ k, 0 < k → k < n → s.esymm k = 0 := by
    intro k hk0 hkn
    have hR : MvPolynomial.aeval x ((-1) ^ (k + 1) *
        ∑ a ∈ antidiagonal k with a.1 < k,
          (-1) ^ a.1 * MvPolynomial.esymm (Fin n) ℂ a.1 * MvPolynomial.psum (Fin n) ℂ a.2) = 0 := by
      rw [map_mul, map_sum, Finset.sum_eq_zero, mul_zero]
      intro a ha
      rw [Finset.mem_filter, Finset.mem_antidiagonal] at ha
      have hp : MvPolynomial.aeval x (MvPolynomial.psum (Fin n) ℂ a.2) = 0 := by
        simp only [MvPolynomial.psum, map_sum, map_pow, MvPolynomial.aeval_X]
        exact h a.2 (by omega) (by omega)
      rw [map_mul, hp, mul_zero]
    have hL : MvPolynomial.aeval x
        ((k : MvPolynomial (Fin n) ℂ) * MvPolynomial.esymm (Fin n) ℂ k) = 0 := by
      rw [MvPolynomial.mul_esymm_eq_sum]; exact hR
    rw [map_mul, map_natCast, MvPolynomial.aeval_esymm_eq_multiset_esymm, ← hs] at hL
    exact (mul_eq_zero.1 hL).resolve_left (Nat.cast_ne_zero.2 hk0.ne')
  refine ⟨-((-1) ^ n * s.esymm n), ?_⟩
  have hV := Multiset.prod_X_sub_X_eq_sum_esymm s
  rw [hcard] at hV
  have hprod : ∏ j, (X - C (x j)) = (s.map fun t => X - C t).prod := by
    rw [hs, Multiset.map_map, Finset.prod_eq_multiset_prod]; rfl
  rw [hprod, hV, Finset.sum_eq_add 0 n hn.ne]
  · simp [Multiset.esymm]
  · intro c hc hcn
    have hc' := Finset.mem_range.1 hc
    rw [hes c (by omega) (by omega)]; simp
  · intro h0; exact absurd (Finset.mem_range.2 (by omega)) h0
  · intro h0; exact absurd (Finset.mem_range.2 (by omega)) h0

/-- **Lemma L1.** `n ≥ 2` distinct complex numbers whose power sums `p_1, …, p_{n-1}` vanish
are the vertices of a regular `n`-gon centred at 0. -/
theorem isRegularPolygon_of_psum_eq_zero {n : ℕ} (hn : 2 ≤ n) (x : Fin n → ℂ)
    (hinj : Function.Injective x) (h : ∀ k, 0 < k → k < n → ∑ j, x j ^ k = 0) :
    IsRegularPolygon x := by
  obtain ⟨a, ha⟩ := prod_X_sub_C_of_psum_eq_zero (by omega) x h
  have hroot : ∀ j, x j ^ n = a := by
    intro j
    have h1 := congrArg (Polynomial.eval (x j)) ha
    rw [Polynomial.eval_prod, Finset.prod_eq_zero (Finset.mem_univ j) (by simp)] at h1
    simp only [Polynomial.eval_sub, Polynomial.eval_pow, Polynomial.eval_X,
      Polynomial.eval_C] at h1
    exact sub_eq_zero.1 h1.symm
  refine ⟨hinj, a, ?_, hroot⟩
  rintro rfl
  have h0 : ∀ j, x j = 0 := fun j => (pow_eq_zero_iff (by omega)).1 (hroot j)
  have h01 : (⟨0, by omega⟩ : Fin n) = ⟨1, by omega⟩ := hinj (by rw [h0, h0])
  exact absurd (Fin.mk.inj h01) (by decide)

/-- For `n ≥ 2`: regular `n`-gon centred at 0 ⇔ distinct points with `p_1 = … = p_{n-1} = 0`. -/
theorem isRegularPolygon_iff_psum {n : ℕ} (hn : 2 ≤ n) (x : Fin n → ℂ) :
    IsRegularPolygon x ↔
      Function.Injective x ∧ ∀ k, 0 < k → k < n → ∑ j, x j ^ k = 0 :=
  ⟨fun hx => ⟨hx.1, fun _ hk0 hkn => hx.psum_eq_zero hk0 hkn⟩,
   fun h => isRegularPolygon_of_psum_eq_zero hn x h.1 h.2⟩

end NR
