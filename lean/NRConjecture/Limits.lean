module

public import NRConjecture.System

@[expose] public section

/-!
# What monotonicity alone can and cannot prove (Theorem 1.6 of the paper)

Theorem 1.6(ii): `exists_irregular_zero`.  The proof uses the criterion of the paper, but simpler sets, so that no small
perturbation is needed.

* The coordinates of `x` are `r_q e^{±iθ_q}` for `q < L` and `-r_{L+i}` for `i < m`, with `n = 2L + m` and pairwise different
  radii (`limits_point`).  So the sets of the criterion are `L` pairs `{e^{iθ_q}, e^{-iθ_q}}`, followed by `m` times `{-1}`,
  and `limits_block L θ i k` is the sum of the `k`-th powers over the `i`-th set.
* `limits_exists_radii`, `limits_criterion`: it is enough that for every `1 ≤ k ≤ n - 1` two of the partial sums
  `∑_{i<v} limits_block L θ i k` have opposite signs.  Then `g_k = 1 + α_k τ^{p_k}` with `α_k ≥ 0`.
* `limits_large`, `n ≥ 14`: let `N` be the odd one of the numbers `n`, `n + 1`, `θ_q = (2q+1)π/N` and `L = ⌊N/4⌋ + 1`.
  The partial sums over the pairs are `sin(2lκ)/sin κ` with `κ = kπ/N`.  They change sign for `2 ≤ k ≤ N - 2`, and the
  `m = n - 2L` copies of `-1` produce the change of sign for `k = 1` and `k = N - 1`, because `m sin(π/N) > 1`.
* `limits_small`, `5 ≤ n ≤ 13`: two or three pairs with rational cosines, checked by exact arithmetic.
-/

open Finset ComplexConjugate Filter Topology

namespace NR

/-! ### The criterion -/

/-- The radii of the criterion: `r_i = exp(-1/a^(2(R-i)))` for `i < R`, where `a` is a large integer. -/
noncomputable def limits_radius (R a i : ℕ) : ℝ := Real.exp (-((a : ℝ) ^ (2 * (R - i)))⁻¹)

/-- With `p_v = a^(2(R-v)+1)` the powers `r_i^(k+2p_v)` tend to `1` for `i < v` and to `0` for `v ≤ i`,
as `a → ∞`. -/
theorem limits_radius_tendsto {R i v : ℕ} (k : ℕ) (hi : i < R) (hv : v ≤ R) :
    Tendsto (fun a : ℕ => limits_radius R a i ^ (k + 2 * a ^ (2 * (R - v) + 1))) atTop
      (𝓝 (if i < v then 1 else 0)) := by
  obtain ⟨u, hu⟩ : ∃ u, R - i = u := ⟨_, rfl⟩
  obtain ⟨w, hw⟩ : ∃ w, R - v = w := ⟨_, rfl⟩
  have hcast : Tendsto (fun a : ℕ => (a : ℝ)) atTop atTop := tendsto_natCast_atTop_atTop
  have hexp : ∀ a : ℕ, limits_radius R a i ^ (k + 2 * a ^ (2 * (R - v) + 1)) =
      Real.exp (-(((k : ℝ) + 2 * (a : ℝ) ^ (2 * w + 1)) * ((a : ℝ) ^ (2 * u))⁻¹)) := by
    intro a
    rw [limits_radius, ← Real.exp_natCast_mul, hu, hw]
    congr 1
    push_cast
    ring
  simp only [hexp]
  split_ifs with h
  · -- the exponent is at most `(k+2)/a`
    have h0 : Tendsto (fun a : ℕ => ((k : ℝ) + 2 * (a : ℝ) ^ (2 * w + 1)) * ((a : ℝ) ^ (2 * u))⁻¹) atTop (𝓝 0) := by
      refine squeeze_zero' (Eventually.of_forall fun a => by positivity) ?_
        (hcast.const_div_atTop ((k : ℝ) + 2))
      filter_upwards [eventually_ge_atTop 1] with a ha
      have ha1 : (1 : ℝ) ≤ a := by exact_mod_cast ha
      have ha0 : (0 : ℝ) < a := by linarith
      obtain ⟨t, rfl⟩ : ∃ t, u = w + 1 + t := ⟨u - (w + 1), by omega⟩
      have h1 : (a : ℝ) ^ (2 * w + 1) ≤ (a : ℝ) ^ (2 * (w + t) + 1) := pow_le_pow_right₀ ha1 (by omega)
      have h2 : (1 : ℝ) ≤ (a : ℝ) ^ (2 * (w + t) + 1) := one_le_pow₀ ha1
      rw [← div_eq_mul_inv, div_le_div_iff₀ (by positivity) ha0,
        show 2 * (w + 1 + t) = 2 * (w + t) + 1 + 1 by ring, pow_succ _ (2 * (w + t) + 1), ← mul_assoc]
      refine mul_le_mul_of_nonneg_right ?_ ha0.le
      nlinarith [Nat.cast_nonneg (α := ℝ) k]
    have h3 := (Real.continuous_exp.tendsto _).comp h0.neg
    rwa [neg_zero, Real.exp_zero] at h3
  · -- the exponent is at least `a`
    refine Real.tendsto_exp_neg_atTop_nhds_zero.comp ?_
    refine tendsto_atTop_mono' _ ?_ hcast
    filter_upwards [eventually_ge_atTop 1] with a ha
    have ha1 : (1 : ℝ) ≤ a := by exact_mod_cast ha
    have ha0 : (0 : ℝ) < a := by linarith
    obtain ⟨t, rfl⟩ : ∃ t, w = u + t := ⟨w - u, by omega⟩
    have h1 : (a : ℝ) ^ (2 * u + 1) ≤ (a : ℝ) ^ (2 * (u + t) + 1) := pow_le_pow_right₀ ha1 (by omega)
    have h2 : (0 : ℝ) < (a : ℝ) ^ (2 * u) := by positivity
    rw [← div_eq_mul_inv, le_div_iff₀ h2]
    rw [pow_succ] at h1
    nlinarith [Nat.cast_nonneg (α := ℝ) k]

/-- **The criterion, analytic part.**  Let `B i k` be the contribution of the `i`-th set to the `k`-th power sum.  If for every
`k ≤ K` two partial sums have opposite signs, then there are pairwise different radii `r_0, …, r_{R-1}`
and exponents such that the corresponding weighted full sums have opposite signs. -/
theorem limits_exists_radii (R K : ℕ) (B : ℕ → ℕ → ℝ)
    (h : ∀ k, 1 ≤ k → k ≤ K → ∃ v ≤ R, ∃ w ≤ R, (∑ i ∈ range v, B i k) * (∑ i ∈ range w, B i k) < 0) :
    ∃ r : ℕ → ℝ, (∀ i, 0 < r i) ∧ (∀ i < R, ∀ j < R, r i = r j → i = j) ∧
      ∀ k, 1 ≤ k → k ≤ K → ∃ p q : ℕ, (∑ i ∈ range R, r i ^ (k + 2 * p) * B i k) *
        (∑ i ∈ range R, r i ^ (k + 2 * q) * B i k) < 0 := by
  -- the weighted sums tend to the partial sums
  have hlim : ∀ k v, v ≤ R → Tendsto (fun a : ℕ => ∑ i ∈ range R,
      limits_radius R a i ^ (k + 2 * a ^ (2 * (R - v) + 1)) * B i k) atTop (𝓝 (∑ i ∈ range v, B i k)) := by
    intro k v hv
    have h1 : ∑ i ∈ range v, B i k = ∑ i ∈ range R, (if i < v then 1 else 0) * B i k := by
      simp only [ite_mul, one_mul, zero_mul]
      rw [← Finset.sum_filter]
      refine Finset.sum_congr ?_ fun _ _ => rfl
      ext i
      simp only [Finset.mem_filter, Finset.mem_range]
      omega
    rw [h1]
    exact tendsto_finsetSum _ fun i hi =>
      (limits_radius_tendsto k (Finset.mem_range.1 hi) hv).mul_const _
  have hev : ∀ᶠ a : ℕ in atTop, ∀ k ∈ Icc 1 K, ∃ p q : ℕ,
      (∑ i ∈ range R, limits_radius R a i ^ (k + 2 * p) * B i k) *
        (∑ i ∈ range R, limits_radius R a i ^ (k + 2 * q) * B i k) < 0 := by
    rw [Filter.eventually_all_finset]
    intro k hk
    obtain ⟨hk1, hk2⟩ := Finset.mem_Icc.1 hk
    obtain ⟨v, hv, w, hw, hvw⟩ := h k hk1 hk2
    filter_upwards [((hlim k v hv).mul (hlim k w hw)).eventually_lt_const hvw] with a ha
    exact ⟨_, _, ha⟩
  obtain ⟨a, ha, ha2⟩ := (hev.and (eventually_ge_atTop 2)).exists
  refine ⟨limits_radius R a, fun i => Real.exp_pos _, ?_, fun k hk1 hk2 => ha k (Finset.mem_Icc.2 ⟨hk1, hk2⟩)⟩
  intro i hi j hj hij
  have ha1 : (1 : ℝ) < a := by exact_mod_cast ha2
  have h1 := pow_right_injective₀ (by linarith) ha1.ne' (inv_injective (neg_injective (Real.exp_injective hij)))
  omega

/-- The contribution of the `i`-th set to the `k`-th power sum: the first `L` sets are the pairs
`{e^{iθ_i}, e^{-iθ_i}}`, all further sets are `{-1}`. -/
noncomputable def limits_block (L : ℕ) (θ : ℕ → ℝ) (i k : ℕ) : ℝ :=
  if i < L then 2 * Real.cos (k * θ i) else (-1) ^ k

/-- The point with the coordinates `r_q e^{±iθ_q}` (`q < L`) and `-r_{L+i}` (`i < m`). -/
noncomputable def limits_point (L m : ℕ) (θ r : ℕ → ℝ) : (Fin L × Bool) ⊕ Fin m → ℂ
  | Sum.inl (q, true) => (r q : ℂ) * Complex.exp ((θ q : ℂ) * Complex.I)
  | Sum.inl (q, false) => (r q : ℂ) * Complex.exp (((-θ q : ℝ) : ℂ) * Complex.I)
  | Sum.inr i => ((-r (L + i) : ℝ) : ℂ)

theorem limits_normSq_exp (r t : ℝ) :
    Complex.normSq ((r : ℂ) * Complex.exp ((t : ℂ) * Complex.I)) = r ^ 2 := by
  rw [Complex.normSq_eq_norm_sq, norm_mul, Complex.norm_exp_ofReal_mul_I, Complex.norm_real, mul_one,
    Real.norm_eq_abs, sq_abs]

/-- The sums `∑_j x_j^k |x_j|^(2p)` of this point are real and are the weighted sums of the blocks. -/
theorem limits_point_sum (L m : ℕ) (θ r : ℕ → ℝ) (k p : ℕ) :
    ∑ s, limits_point L m θ r s ^ k * ((Complex.normSq (limits_point L m θ r s) ^ p : ℝ) : ℂ) =
      ((∑ i ∈ range (L + m), r i ^ (k + 2 * p) * limits_block L θ i k : ℝ) : ℂ) := by
  have hpair : ∀ q : Fin L, limits_point L m θ r (Sum.inl (q, true)) ^ k *
        ((Complex.normSq (limits_point L m θ r (Sum.inl (q, true))) ^ p : ℝ) : ℂ) +
      limits_point L m θ r (Sum.inl (q, false)) ^ k *
        ((Complex.normSq (limits_point L m θ r (Sum.inl (q, false))) ^ p : ℝ) : ℂ) =
      ((r q ^ (k + 2 * p) * limits_block L θ q k : ℝ) : ℂ) := by
    intro q
    have hc : (2 * Complex.cos ((k : ℂ) * (θ q : ℂ))) =
        Complex.exp ((θ q : ℂ) * Complex.I) ^ k + Complex.exp (((-θ q : ℝ) : ℂ) * Complex.I) ^ k := by
      rw [Complex.two_cos, ← Complex.exp_natCast_mul, ← Complex.exp_natCast_mul]
      push_cast
      congr 2 <;> ring
    simp only [limits_point, limits_block, limits_normSq_exp, ite_eq_left q.2]
    push_cast
    rw [hc]
    push_cast
    ring
  have hsing : ∀ i : Fin m, limits_point L m θ r (Sum.inr i) ^ k *
        ((Complex.normSq (limits_point L m θ r (Sum.inr i)) ^ p : ℝ) : ℂ) =
      ((r (L + i) ^ (k + 2 * p) * limits_block L θ (L + i) k : ℝ) : ℂ) := by
    intro i
    simp only [limits_point, limits_block, Complex.normSq_ofReal, ite_eq_right (by omega : ¬ L + (i : ℕ) < L)]
    rw [← Complex.ofReal_pow, ← Complex.ofReal_mul, neg_mul_neg, neg_pow]
    congr 1
    ring
  rw [Fintype.sum_sum_type, Fintype.sum_prod_type]
  simp only [Fintype.sum_bool, hpair, hsing]
  rw [Finset.sum_range_add, Finset.sum_range, Finset.sum_range]
  push_cast
  rfl

/-- The number of the set to which a coordinate of `limits_point` belongs. -/
def limits_index (L m : ℕ) : (Fin L × Bool) ⊕ Fin m → ℕ
  | Sum.inl (q, _) => q
  | Sum.inr i => L + i

theorem limits_index_lt (L m : ℕ) (s : (Fin L × Bool) ⊕ Fin m) : limits_index L m s < L + m := by
  rcases s with ⟨q, b⟩ | i
  · exact Nat.lt_add_right m q.2
  · exact Nat.add_lt_add_left i.2 L

theorem limits_normSq_point (L m : ℕ) (θ r : ℕ → ℝ) (s : (Fin L × Bool) ⊕ Fin m) :
    Complex.normSq (limits_point L m θ r s) = r (limits_index L m s) ^ 2 := by
  rcases s with ⟨q, _ | _⟩ | i
  · exact limits_normSq_exp _ _
  · exact limits_normSq_exp _ _
  · simp only [limits_point, limits_index, Complex.normSq_ofReal]
    ring

/-- The coordinates are pairwise different: the radii separate the sets, and `e^{iθ} ≠ e^{-iθ}`. -/
theorem limits_point_injective {L m : ℕ} {θ r : ℕ → ℝ} (hr0 : ∀ i, 0 < r i)
    (hr : ∀ i < L + m, ∀ j < L + m, r i = r j → i = j) (hθ : ∀ q < L, Real.sin (θ q) ≠ 0) :
    Function.Injective (limits_point L m θ r) := by
  have hne : ∀ q : Fin L, limits_point L m θ r (Sum.inl (q, true)) ≠ limits_point L m θ r (Sum.inl (q, false)) := by
    intro q h
    have h1 := mul_left_cancel₀ (Complex.ofReal_ne_zero.2 (hr0 q).ne') h
    have h2 := congrArg Complex.im h1
    rw [Complex.exp_ofReal_mul_I_im, Complex.exp_ofReal_mul_I_im, Real.sin_neg] at h2
    exact hθ q q.2 (by linarith)
  intro s t hst
  have h1 : limits_index L m s = limits_index L m t := by
    refine hr _ (limits_index_lt L m s) _ (limits_index_lt L m t) ?_
    have h2 := congrArg Complex.normSq hst
    rw [limits_normSq_point, limits_normSq_point] at h2
    exact (pow_left_inj₀ (hr0 _).le (hr0 _).le two_ne_zero).1 h2
  rcases s with ⟨q, b⟩ | i <;> rcases t with ⟨q', b'⟩ | i'
  · obtain rfl : q = q' := Fin.ext h1
    cases b <;> cases b'
    · rfl
    · exact absurd hst.symm (hne q)
    · exact absurd hst (hne q)
    · rfl
  · have := q.2
    simp only [limits_index] at h1
    omega
  · have := q'.2
    simp only [limits_index] at h1
    omega
  · have h2 : (i : ℕ) = i' := Nat.add_left_cancel h1
    rw [Fin.ext h2]

/-- If `B` and `C` have opposite signs, then `A + αB = 0` or `A + αC = 0` for some `α ≥ 0`. -/
theorem limits_exists_weight (A : ℝ) {B C : ℝ} (h : B * C < 0) :
    (∃ α : ℝ, 0 ≤ α ∧ A + α * B = 0) ∨ ∃ α : ℝ, 0 ≤ α ∧ A + α * C = 0 := by
  have key : ∀ D : ℝ, D ≠ 0 → A * D ≤ 0 → ∃ α : ℝ, 0 ≤ α ∧ A + α * D = 0 := by
    intro D hD hAD
    refine ⟨-(A * D) / D ^ 2, div_nonneg (by linarith) (sq_nonneg D), ?_⟩
    field_simp
    ring
  rcases mul_neg_iff.1 h with ⟨hB, hC⟩ | ⟨hB, hC⟩ <;> rcases le_total 0 A with hA | hA
  · exact Or.inr (key C hC.ne (mul_nonpos_of_nonneg_of_nonpos hA hC.le))
  · exact Or.inl (key B hB.ne' (mul_nonpos_of_nonpos_of_nonneg hA hB.le))
  · exact Or.inl (key B hB.ne (mul_nonpos_of_nonneg_of_nonpos hA hB.le))
  · exact Or.inr (key C hC.ne' (mul_nonpos_of_nonpos_of_nonneg hA hC.le))

/-- **The criterion.**  Let `n = 2L + m`, and consider the sets `{e^{iθ_q}, e^{-iθ_q}}` for `q < L`, followed by `m` sets `{-1}`.
If for every `1 ≤ k ≤ n - 1` two of the partial sums of the `k`-th powers have opposite signs, then the conclusion of
Theorem 1.6(ii) holds for `n`. -/
theorem limits_criterion {n : ℕ} (L m : ℕ) (hn : 2 * L + m = n) (hn2 : 2 ≤ n) (θ : ℕ → ℝ)
    (hθ : ∀ q < L, Real.sin (θ q) ≠ 0)
    (h : ∀ k, 1 ≤ k → k ≤ n - 1 → ∃ v ≤ L + m, ∃ w ≤ L + m,
      (∑ i ∈ range v, limits_block L θ i k) * (∑ i ∈ range w, limits_block L θ i k) < 0) :
    ∃ (g : ℕ → Polynomial ℝ) (x : Fin n → ℂ),
      (∀ k, 1 ≤ k → k ≤ n - 1 → (∀ i, 0 ≤ (g k).coeff i) ∧ 0 < (g k).coeff 0) ∧
      Function.Injective x ∧ ¬ IsRegularPolygon x ∧
      ∀ k, 1 ≤ k → k ≤ n - 1 → sys (fun k y => (g k).eval y) k x = 0 := by
  obtain ⟨r, hr0, hrinj, hr⟩ := limits_exists_radii (L + m) (n - 1) (limits_block L θ) h
  -- the point `x` and its weighted power sums `W k p`
  obtain ⟨e⟩ : Nonempty ((Fin L × Bool) ⊕ Fin m ≃ Fin n) :=
    ⟨Fintype.equivFinOfCardEq (by simp; omega)⟩
  obtain ⟨x, hx⟩ : ∃ x : Fin n → ℂ, x = limits_point L m θ r ∘ e.symm := ⟨_, rfl⟩
  obtain ⟨W, hW⟩ : ∃ W : ℕ → ℕ → ℝ, ∀ k p,
      W k p = ∑ i ∈ range (L + m), r i ^ (k + 2 * p) * limits_block L θ i k := ⟨_, fun _ _ => rfl⟩
  have hsum : ∀ k p, ∑ j, x j ^ k * ((Complex.normSq (x j) ^ p : ℝ) : ℂ) = (W k p : ℂ) := by
    intro k p
    rw [hW, ← limits_point_sum, hx]
    exact Equiv.sum_comp e.symm fun s =>
      limits_point L m θ r s ^ k * ((Complex.normSq (limits_point L m θ r s) ^ p : ℝ) : ℂ)
  have hsign : ∀ k, 1 ≤ k → k ≤ n - 1 → ∃ p q, W k p * W k q < 0 := by
    intro k hk1 hk2
    obtain ⟨p, q, hpq⟩ := hr k hk1 hk2
    exact ⟨p, q, by rw [hW, hW]; exact hpq⟩
  -- the polynomials `g_k = 1 + α τ^p`
  have hg : ∀ k, ∃ g : Polynomial ℝ, 1 ≤ k → k ≤ n - 1 →
      ((∀ i, 0 ≤ g.coeff i) ∧ 0 < g.coeff 0) ∧
        ∑ j, x j ^ k * ((g.eval (Complex.normSq (x j)) : ℝ) : ℂ) = 0 := by
    intro k
    by_cases hk : 1 ≤ k ∧ k ≤ n - 1
    swap
    · exact ⟨0, fun h1 h2 => absurd ⟨h1, h2⟩ hk⟩
    obtain ⟨p, q, hpq⟩ := hsign k hk.1 hk.2
    obtain ⟨p, α, hα, h0⟩ : ∃ p, ∃ α : ℝ, 0 ≤ α ∧ W k 0 + α * W k p = 0 := by
      rcases limits_exists_weight (W k 0) hpq with ⟨α, hα, h0⟩ | ⟨α, hα, h0⟩
      · exact ⟨p, α, hα, h0⟩
      · exact ⟨q, α, hα, h0⟩
    refine ⟨1 + Polynomial.C α * Polynomial.X ^ p, fun _ _ => ⟨⟨fun i => ?_, ?_⟩, ?_⟩⟩
    · rw [Polynomial.coeff_add, Polynomial.coeff_one, Polynomial.coeff_C_mul_X_pow]
      split_ifs <;> positivity
    · rw [Polynomial.coeff_add, Polynomial.coeff_one, Polynomial.coeff_C_mul_X_pow]
      split_ifs <;> first | positivity | omega
    · have h1 := hsum k 0
      have h2 := hsum k p
      have h3 : ∀ j, x j ^ k *
          (((1 + Polynomial.C α * Polynomial.X ^ p : Polynomial ℝ).eval (Complex.normSq (x j)) : ℝ) : ℂ) =
          x j ^ k * ((Complex.normSq (x j) ^ 0 : ℝ) : ℂ) +
            (α : ℂ) * (x j ^ k * ((Complex.normSq (x j) ^ p : ℝ) : ℂ)) := by
        intro j
        simp only [Polynomial.eval_add, Polynomial.eval_one, Polynomial.eval_mul, Polynomial.eval_C,
          Polynomial.eval_pow, Polynomial.eval_X]
        push_cast
        ring
      rw [Finset.sum_congr rfl fun j _ => h3 j, Finset.sum_add_distrib, ← Finset.mul_sum, h1, h2]
      exact_mod_cast h0
  choose g hg using hg
  refine ⟨g, x, fun k h1 h2 => (hg k h1 h2).1, ?_, ?_, fun k h1 h2 => (hg k h1 h2).2⟩
  · rw [hx]
    exact (limits_point_injective hr0 hrinj hθ).comp e.symm.injective
  · -- on a regular polygon all moduli are equal, so all `W 1 p` vanish
    intro hreg
    obtain ⟨p, q, hpq⟩ := hsign 1 le_rfl (by omega)
    obtain ⟨-, a, -, ha⟩ := id hreg
    have hmod : ∀ j, Complex.normSq (x j) = Complex.normSq (x ⟨0, by omega⟩) := by
      intro j
      refine (pow_left_inj₀ (Complex.normSq_nonneg _) (Complex.normSq_nonneg _) (by omega : n ≠ 0)).1 ?_
      rw [← map_pow, ← map_pow, ha, ha]
    have h0 := hsum 1 p
    have h1 := hreg.psum_eq_zero one_pos (by omega)
    rw [Finset.sum_congr rfl fun j _ => by rw [hmod j], ← Finset.sum_mul, h1, zero_mul] at h0
    have h2 : W 1 p = 0 := by exact_mod_cast h0.symm
    rw [h2, zero_mul] at hpq
    exact lt_irrefl _ hpq

/-! ### Small `n`: explicit rational cosines -/

/-- `limits_cheb c k = cos (k t)` for `c = cos t` (Chebyshev polynomials), for rational `c`. -/
def limits_cheb (c : ℚ) : ℕ → ℚ
  | 0 => 1
  | 1 => c
  | k + 2 => 2 * c * limits_cheb c (k + 1) - limits_cheb c k

theorem limits_cos_eq_cheb {c : ℚ} {t : ℝ} (hc : Real.cos t = c) :
    ∀ k : ℕ, Real.cos (k * t) = (limits_cheb c k : ℝ)
  | 0 => by simp [limits_cheb]
  | 1 => by simp [limits_cheb, hc]
  | k + 2 => by
    have h1 := limits_cos_eq_cheb hc (k + 1)
    have h0 := limits_cos_eq_cheb hc k
    have h2 : Real.cos ((k + 2 : ℕ) * t) = 2 * Real.cos t * Real.cos ((k + 1 : ℕ) * t) - Real.cos (k * t) := by
      rw [show ((k + 2 : ℕ) : ℝ) * t = ((k + 1 : ℕ) : ℝ) * t + t by push_cast; ring,
        show (k : ℝ) * t = ((k + 1 : ℕ) : ℝ) * t - t by push_cast; ring, Real.cos_add, Real.cos_sub]
      ring
    rw [h2, h1, h0, hc, limits_cheb]
    push_cast
    ring

/-- The rational version of `limits_block`; `l` is the list of the cosines `cos θ_i`. -/
def limits_qblock (l : List ℚ) (i k : ℕ) : ℚ :=
  if i < l.length then 2 * limits_cheb (l.getD i 0) k else (-1) ^ k

/-- The criterion for given rational cosines; the hypothesis `h` can be decided. -/
theorem limits_explicit {n : ℕ} (l : List ℚ) (m : ℕ) (hn : 2 * l.length + m = n) (hn2 : 2 ≤ n)
    (hl : ∀ i ∈ range l.length, -1 < l.getD i 0 ∧ l.getD i 0 < 1)
    (h : ∀ k ∈ Icc 1 (n - 1), ∃ v ∈ range (l.length + m + 1), ∃ w ∈ range (l.length + m + 1),
      (∑ i ∈ range v, limits_qblock l i k) * (∑ i ∈ range w, limits_qblock l i k) < 0) :
    ∃ (g : ℕ → Polynomial ℝ) (x : Fin n → ℂ),
      (∀ k, 1 ≤ k → k ≤ n - 1 → (∀ i, 0 ≤ (g k).coeff i) ∧ 0 < (g k).coeff 0) ∧
      Function.Injective x ∧ ¬ IsRegularPolygon x ∧
      ∀ k, 1 ≤ k → k ≤ n - 1 → sys (fun k y => (g k).eval y) k x = 0 := by
  obtain ⟨θ, hθ⟩ : ∃ θ : ℕ → ℝ, ∀ i, θ i = Real.arccos ((l.getD i 0 : ℚ) : ℝ) := ⟨_, fun _ => rfl⟩
  have hbd : ∀ i < l.length, -1 < ((l.getD i 0 : ℚ) : ℝ) ∧ ((l.getD i 0 : ℚ) : ℝ) < 1 := by
    intro i hi
    obtain ⟨h1, h2⟩ := hl i (Finset.mem_range.2 hi)
    exact ⟨by exact_mod_cast h1, by exact_mod_cast h2⟩
  have hcos : ∀ i < l.length, Real.cos (θ i) = ((l.getD i 0 : ℚ) : ℝ) := fun i hi => by
    rw [hθ, Real.cos_arccos (hbd i hi).1.le (hbd i hi).2.le]
  have hblock : ∀ i k, limits_block l.length θ i k = ((limits_qblock l i k : ℚ) : ℝ) := by
    intro i k
    rw [limits_block, limits_qblock]
    split_ifs with hi
    · rw [limits_cos_eq_cheb (hcos i hi)]
      push_cast
      ring
    · push_cast
      ring
  refine limits_criterion l.length m hn hn2 θ (fun q hq => ?_) fun k hk1 hk2 => ?_
  · rw [hθ, Real.sin_arccos]
    refine (Real.sqrt_pos.2 ?_).ne'
    nlinarith [(hbd q hq).1, (hbd q hq).2]
  · obtain ⟨v, hv, w, hw, hvw⟩ := h k (Finset.mem_Icc.2 ⟨hk1, hk2⟩)
    refine ⟨v, by have := Finset.mem_range.1 hv; omega, w, by have := Finset.mem_range.1 hw; omega, ?_⟩
    simp only [hblock]
    exact_mod_cast hvw

/-- Theorem 1.6(ii) for `5 ≤ n ≤ 13`. -/
theorem limits_small {n : ℕ} (hn : 5 ≤ n) (hn' : n ≤ 13) : ∃ (g : ℕ → Polynomial ℝ) (x : Fin n → ℂ),
    (∀ k, 1 ≤ k → k ≤ n - 1 → (∀ i, 0 ≤ (g k).coeff i) ∧ 0 < (g k).coeff 0) ∧
    Function.Injective x ∧ ¬ IsRegularPolygon x ∧
    ∀ k, 1 ≤ k → k ≤ n - 1 → sys (fun k y => (g k).eval y) k x = 0 := by
  interval_cases n
  · exact limits_explicit [5 / 7, -1 / 4] 1 rfl (by norm_num) (by decide +kernel) (by decide +kernel)
  · exact limits_explicit [1 / 17, -12 / 17] 2 rfl (by norm_num) (by decide +kernel) (by decide +kernel)
  · exact limits_explicit [1 / 17, -12 / 17] 3 rfl (by norm_num) (by decide +kernel) (by decide +kernel)
  · exact limits_explicit [1 / 8, -7 / 8, -1 / 2] 2 rfl (by norm_num) (by decide +kernel) (by decide +kernel)
  · exact limits_explicit [1 / 8, -7 / 8, -1 / 2] 3 rfl (by norm_num) (by decide +kernel) (by decide +kernel)
  · exact limits_explicit [2 / 11, -10 / 11, -7 / 11] 4 rfl (by norm_num) (by decide +kernel) (by decide +kernel)
  · exact limits_explicit [2 / 11, -10 / 11, -7 / 11] 5 rfl (by norm_num) (by decide +kernel) (by decide +kernel)
  · exact limits_explicit [2 / 11, -10 / 11, -7 / 11] 6 rfl (by norm_num) (by decide +kernel) (by decide +kernel)
  · exact limits_explicit [2 / 11, -10 / 11, -7 / 11] 7 rfl (by norm_num) (by decide +kernel) (by decide +kernel)

/-! ### Large `n`: consecutive vertices of a regular `N`-gon with `N` odd -/

/-- `sin κ ∑_{q<l} 2 cos((2q+1)κ) = sin(2lκ)`. -/
theorem limits_sin_mul_sum (κ : ℝ) (l : ℕ) :
    Real.sin κ * ∑ q ∈ range l, 2 * Real.cos ((2 * q + 1) * κ) = Real.sin (2 * l * κ) := by
  induction l with
  | zero => simp
  | succ l ih =>
    rw [Finset.sum_range_succ, mul_add, ih, show 2 * (l : ℝ) * κ = (2 * l + 1) * κ - κ by ring,
      show 2 * ((l + 1 : ℕ) : ℝ) * κ = (2 * l + 1) * κ + κ by push_cast; ring, Real.sin_sub, Real.sin_add]
    ring

/-- `x - x³/4 < sin x ≤ x` for `0 < x ≤ 1`. -/
theorem limits_sin_bounds {x : ℝ} (h0 : 0 < x) (h1 : x ≤ 1) : x - x ^ 3 / 4 < Real.sin x ∧ Real.sin x ≤ x := by
  have h := abs_le.1 (Real.sin_bound (x := x) (by rwa [abs_of_pos h0]))
  rw [abs_of_pos h0] at h
  have h2 : x ^ 5 ≤ x ^ 3 := pow_le_pow_of_le_one h0.le h1 (by norm_num)
  have h3 : 0 < x ^ 3 := by positivity
  constructor <;> linarith [h.1, h.2]

/-- `π > 3.06`, from `sin (π/8) ≤ π/8`. -/
theorem limits_pi_gt : 3.06 < Real.pi := by
  have h1 := (limits_sin_bounds (x := Real.pi / 8) (by positivity) (by linarith [Real.pi_le_four])).2
  rw [Real.sin_pi_div_eight] at h1
  have h2 : √2 < 1.4143 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
  have h3 : 0.7653 < √(2 - √2) := Real.lt_sqrt_of_sq_lt (by linarith)
  linarith

/-- The estimate for `k = 1`: if `N ≥ 15` and `m ≥ N/3`, then `m sin(π/N) > 1`. -/
theorem limits_one_lt_mul_sin {N m : ℕ} (hN : 15 ≤ N) (hm : N ≤ 3 * m) : 1 < m * Real.sin (Real.pi / N) := by
  have hN' : (15 : ℝ) ≤ N := by exact_mod_cast hN
  have hm' : (N : ℝ) ≤ 3 * m := by exact_mod_cast hm
  have hN0 : (0 : ℝ) < N := by linarith
  obtain ⟨x, hx⟩ : ∃ x, x = Real.pi / N := ⟨_, rfl⟩
  have hxN : x * N = Real.pi := by rw [hx]; field_simp
  have hx0 : 0 < x := by rw [hx]; positivity
  have h1 := limits_pi_gt
  have hx1 : x ≤ 4 / 15 := by
    rw [hx]
    exact div_le_div₀ (by norm_num) Real.pi_le_four (by norm_num) hN'
  have hs := (limits_sin_bounds hx0 (by linarith)).1
  rw [← hx]
  have h2 : 0.982 * x < Real.sin x := by nlinarith [mul_nonneg hx0.le (sub_nonneg.2 hx1), mul_pos hx0 hx0]
  have h3 : 1.02 < m * x := by nlinarith
  have hm0 : (0 : ℝ) < m := by linarith
  nlinarith

/-- The angles `θ_q = (2q+1)π/N`. -/
noncomputable def limits_angle (N q : ℕ) : ℝ := (2 * q + 1) * (Real.pi / N)

/-- For odd `N` the contributions for `k` and `N - k` are opposite. -/
theorem limits_block_reflect {N : ℕ} (hN : Odd N) (L i : ℕ) {k : ℕ} (hk : k ≤ N) :
    limits_block L (limits_angle N) i (N - k) = -limits_block L (limits_angle N) i k := by
  have hN0 : (N : ℝ) ≠ 0 := by
    have := hN.pos
    positivity
  rw [limits_block, limits_block]
  split_ifs with hi
  · have h1 : ((N - k : ℕ) : ℝ) * limits_angle N i = Real.pi - k * limits_angle N i + (i : ℕ) * (2 * Real.pi) := by
      rw [limits_angle, Nat.cast_sub hk]
      field_simp
      ring
    rw [h1, Real.cos_add_nat_mul_two_pi, Real.cos_pi_sub]
    ring
  · obtain ⟨j, rfl⟩ := Nat.exists_eq_add_of_le hk
    rw [Nat.add_sub_cancel_left]
    have h1 : (-1 : ℝ) ^ k * (-1) ^ j = -1 := by rw [← pow_add]; exact hN.neg_one_pow
    have h2 : (-1 : ℝ) ^ k * (-1) ^ k = 1 := by rw [← mul_pow]; norm_num
    linear_combination (-1 : ℝ) ^ k * h1 - (-1 : ℝ) ^ j * h2

/-- The partial sums for the angles `(2q+1)π/N`, `N ≥ 15` odd, with `L = ⌊N/4⌋ + 1` pairs and `m ≥ N/3` copies of
`-1`: for `1 ≤ k < N/2` two of them have opposite signs. -/
theorem limits_sign_change {N L m k : ℕ} (hN : 15 ≤ N) (hL : L = N / 4 + 1) (hm : N ≤ 3 * m) (hk1 : 1 ≤ k)
    (hk2 : 2 * k < N) : ∃ v ≤ L + m, ∃ w ≤ L + m, (∑ i ∈ range v, limits_block L (limits_angle N) i k) *
      (∑ i ∈ range w, limits_block L (limits_angle N) i k) < 0 := by
  have hN0 : (0 : ℝ) < N := by exact_mod_cast (by omega : 0 < N)
  have hk0 : (0 : ℝ) < k := by exact_mod_cast hk1
  have hk2' : 2 * (k : ℝ) < N := by exact_mod_cast hk2
  have hπ := Real.pi_pos
  obtain ⟨κ, hκ⟩ : ∃ κ, κ = k * (Real.pi / N) := ⟨_, rfl⟩
  have hκN : κ * N = k * Real.pi := by rw [hκ]; field_simp
  have hκ0 : 0 < κ := by rw [hκ]; positivity
  have hκ1 : κ < Real.pi / 2 := by
    rw [lt_div_iff₀ two_pos]
    nlinarith
  have hsin : 0 < Real.sin κ := Real.sin_pos_of_pos_of_lt_pi hκ0 (by linarith)
  -- the partial sums over the pairs
  have hsum : ∀ l ≤ L, Real.sin κ * ∑ i ∈ range l, limits_block L (limits_angle N) i k = Real.sin (2 * l * κ) := by
    intro l hl
    rw [← limits_sin_mul_sum]
    congr 1
    refine Finset.sum_congr rfl fun i hi => ?_
    have := Finset.mem_range.1 hi
    rw [limits_block, ite_eq_left (by omega), limits_angle, hκ]
    congr 2
    ring
  -- the first one is positive
  have h1 : 0 < ∑ i ∈ range 1, limits_block L (limits_angle N) i k := by
    refine pos_of_mul_pos_right (a := Real.sin κ) ?_ hsin.le
    rw [hsum 1 (by omega)]
    exact Real.sin_pos_of_pos_of_lt_pi (by push_cast; linarith) (by push_cast; linarith)
  rcases Nat.lt_or_ge 1 k with hk | hk
  · -- `k ≥ 2`: the first multiple of `2κ` which is larger than `π`
    obtain ⟨l, hl⟩ : ∃ l, l = N / (2 * k) + 1 := ⟨_, rfl⟩
    have hlL : l ≤ L := by
      rw [hl, hL]
      exact Nat.succ_le_succ (Nat.div_le_div_left (by omega) (by norm_num))
    have hl1 : N < 2 * k * l := by rw [hl]; exact Nat.lt_mul_div_succ N (by omega)
    have hl2 : 2 * k * l ≤ N + 2 * k := by
      rw [hl, mul_add, mul_one]
      exact Nat.add_le_add_right (Nat.mul_div_le N (2 * k)) _
    have hl1' : (N : ℝ) < 2 * k * l := by exact_mod_cast hl1
    have hl2' : 2 * (k : ℝ) * l ≤ N + 2 * k := by exact_mod_cast hl2
    have hlκ : 2 * l * κ * N = 2 * k * l * Real.pi := by linear_combination 2 * l * hκN
    have h2 : Real.sin (2 * l * κ) < 0 := by
      rw [← Real.sin_sub_two_pi]
      refine Real.sin_neg_of_neg_of_neg_pi_lt ?_ ?_
      · nlinarith
      · nlinarith
    have h3 : ∑ i ∈ range l, limits_block L (limits_angle N) i k < 0 := by
      rw [← hsum l hlL] at h2
      by_contra h4
      push Not at h4
      exact absurd h2 (not_lt.2 (mul_nonneg hsin.le h4))
    exact ⟨1, by omega, l, by omega, mul_neg_of_pos_of_neg h1 h3⟩
  · -- `k = 1`: the full sum is negative
    obtain rfl : k = 1 := by omega
    have hx : κ = Real.pi / N := by rw [hκ, Nat.cast_one, one_mul]
    have h2 : ∑ i ∈ range (L + m), limits_block L (limits_angle N) i 1 =
        ∑ i ∈ range L, limits_block L (limits_angle N) i 1 - m := by
      rw [Finset.sum_range_add]
      have h3 : ∀ i ∈ range m, limits_block L (limits_angle N) (L + i) 1 = -1 := fun i _ => by
        rw [limits_block, ite_eq_right (by omega), pow_one]
      rw [Finset.sum_congr rfl h3]
      simp
      ring
    have h4 := limits_one_lt_mul_sin hN hm
    rw [← hx] at h4
    have h5 := hsum L le_rfl
    have h6 := Real.sin_le_one (2 * L * κ)
    refine ⟨1, by omega, L + m, le_rfl, mul_neg_of_pos_of_neg h1 ?_⟩
    rw [h2]
    nlinarith

/-- Theorem 1.6(ii) for `n ≥ 14`. -/
theorem limits_large {n : ℕ} (hn : 14 ≤ n) : ∃ (g : ℕ → Polynomial ℝ) (x : Fin n → ℂ),
    (∀ k, 1 ≤ k → k ≤ n - 1 → (∀ i, 0 ≤ (g k).coeff i) ∧ 0 < (g k).coeff 0) ∧
    Function.Injective x ∧ ¬ IsRegularPolygon x ∧
    ∀ k, 1 ≤ k → k ≤ n - 1 → sys (fun k y => (g k).eval y) k x = 0 := by
  obtain ⟨N, hodd, hNn, hN⟩ : ∃ N, Odd N ∧ n ≤ N ∧ N ≤ n + 1 ∧ 15 ≤ N := by
    rcases Nat.even_or_odd n with h | h
    · exact ⟨n + 1, h.add_one, by omega, le_rfl, by omega⟩
    · have : n ≠ 14 := fun h' => by rw [h'] at h; exact absurd h (by decide)
      exact ⟨n, h, le_rfl, by omega, by omega⟩
  obtain ⟨L, hL⟩ : ∃ L, L = N / 4 + 1 := ⟨_, rfl⟩
  have hodd' := Nat.odd_iff.1 hodd
  have hN0 : (0 : ℝ) < N := by exact_mod_cast hodd.pos
  refine limits_criterion L (n - 2 * L) (by omega) (by omega) (limits_angle N) (fun q hq => ?_) fun k hk1 hk2 => ?_
  · refine (Real.sin_pos_of_pos_of_lt_pi ?_ ?_).ne'
    · rw [limits_angle]
      positivity
    · have h1 : (2 * (q : ℝ) + 1) < N := by exact_mod_cast (by omega : 2 * q + 1 < N)
      rw [limits_angle, ← mul_div_assoc, div_lt_iff₀ hN0, mul_comm]
      exact mul_lt_mul_of_pos_left h1 Real.pi_pos
  · rcases Nat.lt_or_ge (2 * k) N with hk | hk
    · exact limits_sign_change hN.2 hL (by omega) hk1 hk
    · obtain ⟨v, hv, w, hw, h⟩ := limits_sign_change (k := N - k) (m := n - 2 * L) hN.2 hL (by omega) (by omega) (by omega)
      refine ⟨v, hv, w, hw, ?_⟩
      simp only [limits_block_reflect hodd L _ (show k ≤ N by omega), Finset.sum_neg_distrib, neg_mul_neg] at h
      exact h

/-! ### The theorem -/

/-- **Theorem 1.6(ii).**  For every `n ≥ 5` there are polynomials `g_1, …, g_{n-1}` with nonnegative coefficients and
`g_k(0) > 0` and a zero `x` of the system `∑_j x_j^k g_k(|x_j|^2) = 0` with pairwise different coordinates that is not a
regular `n`-gon. -/
theorem exists_irregular_zero {n : ℕ} (hn : 5 ≤ n) : ∃ (g : ℕ → Polynomial ℝ) (x : Fin n → ℂ),
    (∀ k, 1 ≤ k → k ≤ n - 1 → (∀ i, 0 ≤ (g k).coeff i) ∧ 0 < (g k).coeff 0) ∧
    Function.Injective x ∧ ¬ IsRegularPolygon x ∧
    ∀ k, 1 ≤ k → k ≤ n - 1 → sys (fun k y => (g k).eval y) k x = 0 := by
  rcases Nat.lt_or_ge n 14 with h | h
  · exact limits_small hn (by omega)
  · exact limits_large h

end NR
