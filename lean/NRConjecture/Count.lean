module

public import NRConjecture.Main

@[expose] public section

/-!
# There are exactly `(n-1)!` solutions of given norm up to rotation (part of Theorem 1.3(i))

With `ζ_n = e^{2πi/n}` a regular `n`-gon is `x_j = x_0 ζ_n^{σ(j)}`, where `x_0 ≠ 0` and `σ` is a
permutation of `0, …, n-1` which fixes `0` (`count_exists_perm`). A rotation changes `x_0`, but not
`σ`. So the classes of the regular `n`-gons of a given norm correspond to these permutations, and
their number is `(n-1)!`.
-/

open Finset ComplexConjugate

namespace NR

/-! ### Roots of unity -/

/-- The root of unity `ζ_n = e^{2πi/n}`. -/
noncomputable def countRoot (n : ℕ) : ℂ := Complex.exp (2 * Real.pi * Complex.I / n)

/-- `ζ_n` is a primitive `n`-th root of unity. -/
theorem count_root_primitive {n : ℕ} (hn : 0 < n) : IsPrimitiveRoot (countRoot n) n :=
  Complex.isPrimitiveRoot_exp n hn.ne'

/-- Different elements of `Fin n` give different powers of `ζ_n`. -/
theorem count_root_pow_inj {n : ℕ} (hn : 0 < n) {i j : Fin n}
    (h : countRoot n ^ (i : ℕ) = countRoot n ^ (j : ℕ)) : i = j :=
  Fin.ext ((count_root_primitive hn).pow_inj i.2 j.2 h)

/-- The powers of `ζ_n` lie on the unit circle. -/
theorem count_normSq_root_pow {n : ℕ} (hn : 0 < n) (k : ℕ) :
    Complex.normSq (countRoot n ^ k) = 1 := by
  rw [map_pow, Complex.normSq_eq_norm_sq, (count_root_primitive hn).norm'_eq_one hn.ne', one_pow,
    one_pow]

/-- Polar form: `r e^{i(t + 2πk/n)} = r e^{it} ζ_n^k`. -/
theorem count_polar (n : ℕ) (r t : ℝ) (k : ℕ) :
    (r : ℂ) * Complex.exp (((t + 2 * Real.pi * (k : ℝ) / n : ℝ) : ℂ) * Complex.I) =
      (r : ℂ) * Complex.exp (t * Complex.I) * countRoot n ^ k := by
  rw [countRoot, ← Complex.exp_natCast_mul, mul_assoc (r : ℂ), ← Complex.exp_add]
  congr 2
  push_cast
  ring

/-! ### Regular polygons and permutations -/

/-- Normal form of a regular `n`-gon: `x_j = x_0 ζ_n^{σ(j)}` with `x_0 ≠ 0` and a permutation `σ` of
`0, …, n-1` which fixes `0`. -/
theorem count_exists_perm {n : ℕ} (hn : 0 < n) {x : Fin n → ℂ} (hx : IsRegularPolygon x) :
    x ⟨0, hn⟩ ≠ 0 ∧ ∃ σ : Equiv.Perm (Fin n), σ ⟨0, hn⟩ = ⟨0, hn⟩ ∧
      ∀ j, x j = x ⟨0, hn⟩ * countRoot n ^ (σ j : ℕ) := by
  obtain ⟨hinj, a, ha, hxa⟩ := hx
  have : NeZero n := ⟨hn.ne'⟩
  have hw : x ⟨0, hn⟩ ≠ 0 := by
    intro h
    apply ha
    rw [← hxa ⟨0, hn⟩, h, zero_pow hn.ne']
  -- the quotients `x_j / x_0` are `n`-th roots of unity
  have h1 : ∀ j, ∃ i : Fin n, countRoot n ^ (i : ℕ) = x j / x ⟨0, hn⟩ := by
    intro j
    obtain ⟨i, hi, h⟩ := (count_root_primitive hn).eq_pow_of_pow_eq_one (ξ := x j / x ⟨0, hn⟩)
      (by rw [div_pow, hxa, hxa, div_self ha])
    exact ⟨⟨i, hi⟩, h⟩
  choose s hs using h1
  have hxs : ∀ j, x j = x ⟨0, hn⟩ * countRoot n ^ (s j : ℕ) := fun j => by
    rw [hs j, mul_div_cancel₀ _ hw]
  have hsinj : Function.Injective s := fun i j hij => hinj (by rw [hxs i, hxs j, hij])
  refine ⟨hw, Equiv.ofBijective s (Finite.injective_iff_bijective.1 hsinj), ?_, hxs⟩
  exact count_root_pow_inj hn (by rw [Equiv.ofBijective_apply, hs, div_self hw, pow_zero])

/-- The points `w ζ_n^{σ(j)}` with `w ≠ 0` and a permutation `σ` are the vertices of a regular
`n`-gon. -/
theorem count_isRegularPolygon {n : ℕ} (hn : 0 < n) {x : Fin n → ℂ} {w : ℂ} (hw : w ≠ 0)
    (σ : Equiv.Perm (Fin n)) (hx : ∀ j, x j = w * countRoot n ^ (σ j : ℕ)) :
    IsRegularPolygon x := by
  refine ⟨fun i j hij => ?_, w ^ n, pow_ne_zero n hw, fun j => ?_⟩
  · rw [hx i, hx j] at hij
    exact σ.injective (count_root_pow_inj hn (mul_left_cancel₀ hw hij))
  · rw [hx j, mul_pow, ← pow_mul, mul_comm (σ j : ℕ) n, pow_mul,
      (count_root_primitive hn).pow_eq_one, one_pow, mul_one]

/-- The geometric meaning of `IsRegularPolygon`: the `x_j` are, in some order `σ`, the vertices
`r e^{i(t + 2πj/n)}`, `0 ≤ j < n`, of a regular `n`-gon of radius `r > 0` with centre `0`. -/
theorem isRegularPolygon_iff_exists {n : ℕ} (hn : 0 < n) (x : Fin n → ℂ) :
    IsRegularPolygon x ↔ ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
      x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I) := by
  constructor
  · intro h
    obtain ⟨hw, σ, -, hx⟩ := count_exists_perm hn h
    refine ⟨‖x ⟨0, hn⟩‖, (x ⟨0, hn⟩).arg, σ, norm_pos_iff.2 hw, fun j => ?_⟩
    rw [count_polar, Complex.norm_mul_exp_arg_mul_I, ← hx j]
  · rintro ⟨r, t, σ, hr, hx⟩
    exact count_isRegularPolygon hn
      (mul_ne_zero (Complex.ofReal_ne_zero.2 hr.ne') (Complex.exp_ne_zero (t * Complex.I))) σ
      fun j => by rw [hx j, count_polar]

/-- **Theorem 1.1, first statement, in geometric form.** Let `n ≥ 2`, `H ≥ 0` and `x ≠ 0`. The
potential is constant on the unit circle if and only if the `x_j` are, in some order `σ`, the vertices
`r e^{i(t + 2πj/n)}`, `0 ≤ j < n`, of a regular `n`-gon of radius `r > 0` with centre `0`. -/
theorem constOnCircle_iff_exists {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : 0 ≤ H) {x : Fin n → ℂ}
    (hx : x ≠ 0) :
    ConstOnCircle n H x ↔ ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
      x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I) :=
  (constOnCircle_iff hn hH hx).trans (isRegularPolygon_iff_exists (by omega) x)

/-! ### Solutions modulo rotation -/

/-- The solutions of norm `ρ`. -/
def Sol (n : ℕ) (H ρ : ℝ) : Type :=
  {x : Fin n → ℂ // ∑ j, Complex.normSq (x j) = ρ ^ 2 ∧ ConstOnCircle n H x}

/-- Two solutions are equivalent if they differ by a rotation of the plane about `0`. -/
def rotSetoid (n : ℕ) (H ρ : ℝ) : Setoid (Sol n H ρ) where
  r x y := ∃ u : ℂ, Complex.normSq u = 1 ∧ ∀ j, y.1 j = u * x.1 j
  iseqv := by
    refine ⟨fun x => ⟨1, by simp⟩, ?_, ?_⟩
    · rintro x y ⟨u, hu, h⟩
      refine ⟨conj u, by rw [Complex.normSq_conj]; exact hu, fun j => ?_⟩
      have h1 : conj u * u = 1 := by
        rw [mul_comm, Complex.mul_conj, hu, Complex.ofReal_one]
      rw [h j, ← mul_assoc, h1, one_mul]
    · rintro x y z ⟨u, hu, h⟩ ⟨v, hv, h'⟩
      refine ⟨v * u, by rw [Complex.normSq_mul, hu, hv, mul_one], fun j => ?_⟩
      rw [h' j, h j, mul_assoc]

/-- The squared norm of the regular `n`-gon with the vertices `w ζ_n^{σ(j)}` is `n |w|²`. -/
theorem count_sum_normSq {n : ℕ} (hn : 0 < n) (w : ℂ) (σ : Equiv.Perm (Fin n)) :
    ∑ j, Complex.normSq (w * countRoot n ^ (σ j : ℕ)) = n * Complex.normSq w := by
  simp_rw [Complex.normSq_mul, count_normSq_root_pow hn, mul_one]
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]

/-- A regular `n`-gon of norm `ρ` has the radius `ρ/√n`. -/
theorem count_radius {n : ℕ} (hn : 0 < n) (ρ : ℝ) :
    n * Complex.normSq ((ρ / √n : ℝ) : ℂ) = ρ ^ 2 := by
  have h : (√n : ℝ) * √n = n := Real.mul_self_sqrt (Nat.cast_nonneg n)
  rw [Complex.normSq_ofReal, div_mul_div_comm, h, mul_div_cancel₀ _ (Nat.cast_ne_zero.2 hn.ne'), sq]

/-- The radius `ρ/√n` is not `0`. -/
theorem count_radius_ne_zero {n : ℕ} (hn : 0 < n) {ρ : ℝ} (hρ : 0 < ρ) :
    ((ρ / √n : ℝ) : ℂ) ≠ 0 :=
  Complex.ofReal_ne_zero.2 (div_pos hρ (Real.sqrt_pos.2 (Nat.cast_pos.2 hn))).ne'

/-- The regular `n`-gon with the vertices `(ρ/√n) ζ_n^{σ(j)}`, as a solution of norm `ρ`. -/
noncomputable def countSol {n : ℕ} (hn : 0 < n) (H : ℝ) {ρ : ℝ} (hρ : 0 < ρ)
    (σ : Equiv.Perm (Fin n)) : Sol n H ρ :=
  ⟨fun j => ((ρ / √n : ℝ) : ℂ) * countRoot n ^ (σ j : ℕ),
    (count_sum_normSq hn _ σ).trans (count_radius hn ρ),
    (count_isRegularPolygon hn (count_radius_ne_zero hn hρ) σ fun _ => rfl).constOnCircle H⟩

/-- Different permutations `σ` which fix `0` give regular `n`-gons `(ρ/√n) ζ_n^{σ(j)}` which are not
equivalent (for every real `H`). -/
theorem count_injective {n : ℕ} (hn : 0 < n) (H : ℝ) {ρ : ℝ} (hρ : 0 < ρ) :
    Function.Injective fun σ : {σ : Equiv.Perm (Fin n) // σ ⟨0, hn⟩ = ⟨0, hn⟩} =>
      Quotient.mk (rotSetoid n H ρ) (countSol hn H hρ σ.1) := by
  rintro ⟨σ, hσ⟩ ⟨τ, hτ⟩ h
  have hr := count_radius_ne_zero hn hρ
  obtain ⟨u, -, hu⟩ := Quotient.exact h
  -- the points with the index `0` agree, so the rotation is trivial
  have hu1 : u = 1 := by
    have h0 := hu ⟨0, hn⟩
    simp only [countSol, hσ, hτ, pow_zero, mul_one] at h0
    exact (mul_eq_right₀ hr).1 h0.symm
  refine Subtype.ext (Equiv.ext fun j => (count_root_pow_inj hn ?_).symm)
  have hj := hu j
  rw [hu1, one_mul] at hj
  exact mul_left_cancel₀ hr hj

/-- Every regular `n`-gon of norm `ρ` is equivalent to one of the `n`-gons `(ρ/√n) ζ_n^{σ(j)}`, where
`σ` is a permutation which fixes `0`. -/
theorem count_exists_rep {n : ℕ} (hn : 0 < n) {H ρ : ℝ} (hρ : 0 < ρ) (x : Sol n H ρ)
    (hx : IsRegularPolygon x.1) :
    ∃ σ : {σ : Equiv.Perm (Fin n) // σ ⟨0, hn⟩ = ⟨0, hn⟩},
      Quotient.mk (rotSetoid n H ρ) (countSol hn H hρ σ.1) = Quotient.mk (rotSetoid n H ρ) x := by
  obtain ⟨x, hxρ, hxc⟩ := x
  have hr := count_radius_ne_zero hn hρ
  obtain ⟨-, σ, hσ, hxσ : ∀ j, x j = x ⟨0, hn⟩ * countRoot n ^ (σ j : ℕ)⟩ := count_exists_perm hn hx
  -- the rotation by `x_0 / (ρ/√n)` moves the standard polygon to `x`
  refine ⟨⟨σ, hσ⟩, Quotient.sound ⟨x ⟨0, hn⟩ / ((ρ / √n : ℝ) : ℂ), ?_, fun j => ?_⟩⟩
  · -- `n |x_0|² = ρ²`, so `|x_0| = ρ/√n`
    rw [Finset.sum_congr rfl fun j _ => congrArg Complex.normSq (hxσ j), count_sum_normSq hn,
      ← count_radius hn ρ] at hxρ
    rw [Complex.normSq_div, mul_left_cancel₀ (Nat.cast_ne_zero.2 hn.ne') hxρ,
      div_self (Complex.normSq_eq_zero.not.2 hr)]
  · change x j = _ * (_ * _)
    rw [← mul_assoc, div_mul_cancel₀ _ hr, hxσ j]

/-- There are `(n-1)!` permutations of `0, …, n-1` which fix `0`. -/
theorem count_card_perm {n : ℕ} (hn : 0 < n) :
    Nat.card {σ : Equiv.Perm (Fin n) // σ ⟨0, hn⟩ = ⟨0, hn⟩} = (n - 1).factorial := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have h : Nat.card (Equiv.Perm (Fin m)) = m.factorial := by rw [Nat.card_perm, Nat.card_fin]
  rw [Nat.add_sub_cancel, ← h]
  refine (Nat.card_eq_of_bijective
    (fun τ => ⟨Equiv.Perm.decomposeFin.symm (0, τ), Equiv.Perm.decomposeFin_symm_apply_zero 0 τ⟩)
    ⟨fun τ τ' h => ?_, fun σ => ?_⟩).symm
  · exact (Prod.mk.inj (Equiv.Perm.decomposeFin.symm.injective (Subtype.mk.inj h))).2
  · obtain ⟨σ, hσ⟩ := σ
    obtain ⟨⟨p, τ⟩, rfl⟩ := Equiv.Perm.decomposeFin.symm.surjective σ
    have hp : p = 0 := (Equiv.Perm.decomposeFin_symm_apply_zero p τ).symm.trans hσ
    subst hp
    exact ⟨τ, rfl⟩

/-- The count, for every real `H` and every `ρ > 0`: there are exactly `(n-1)!` solutions of norm `ρ`
modulo rotation if and only if every solution of norm `ρ` is a regular `n`-gon. -/
theorem count_card_solutions_iff {n : ℕ} (hn : 0 < n) (H : ℝ) {ρ : ℝ} (hρ : 0 < ρ) :
    Nat.card (Quotient (rotSetoid n H ρ)) = (n - 1).factorial ↔
      ∀ x : Sol n H ρ, IsRegularPolygon x.1 := by
  have hinj := count_injective hn H hρ
  constructor
  · intro h x
    -- an injective map between finite sets with equally many elements is surjective
    have : Finite (Quotient (rotSetoid n H ρ)) :=
      Nat.finite_of_card_ne_zero (h ▸ (n - 1).factorial_ne_zero)
    obtain ⟨σ, hσ⟩ := ((Nat.bijective_iff_injective_and_card _).2
      ⟨hinj, (count_card_perm hn).trans h.symm⟩).2 (Quotient.mk (rotSetoid n H ρ) x)
    obtain ⟨u, hu, hxu⟩ := Quotient.exact hσ
    have hu0 : u ≠ 0 := by
      rintro rfl
      simp at hu
    exact count_isRegularPolygon hn (mul_ne_zero hu0 (count_radius_ne_zero hn hρ)) σ.1
      fun j => (hxu j).trans (mul_assoc _ _ _).symm
  · intro h
    rw [← count_card_perm hn]
    refine (Nat.card_eq_of_bijective _ ⟨hinj, fun q => ?_⟩).symm
    obtain ⟨x, rfl⟩ := Quotient.exists_rep q
    exact count_exists_rep hn hρ x (h x)

/-- **Part of Theorem 1.3(i).**  For `H ≥ 0` and `ρ > 0` there are exactly `(n-1)!` solutions of norm `ρ` modulo rotation. -/
theorem card_solutions {n : ℕ} (hn : 2 ≤ n) {H ρ : ℝ} (hH : 0 ≤ H) (hρ : 0 < ρ) :
    Nat.card (Quotient (rotSetoid n H ρ)) = (n - 1).factorial := by
  refine (count_card_solutions_iff (by omega) H hρ).2 fun ⟨x, hxρ, hxc⟩ => ?_
  refine (constOnCircle_iff hn hH ?_).1 hxc
  rintro rfl
  simp only [Pi.zero_apply, map_zero, Finset.sum_const_zero] at hxρ
  exact (pow_pos hρ 2).ne hxρ

end NR
