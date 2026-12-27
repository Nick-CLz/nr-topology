module

public import NRConjecture.Nondegenerate
public import NRConjecture.Criterion
public import NRConjecture.Main

@[expose] public section

/-!
# Stability, and small negative shifts (Theorem 1.3(ii) and (iii) of the paper)

Let `m = n - 1`.  For `x ≠ 0` and `H > -1` put `a = x/‖x‖`, `α = 1/(1+H)` and `β = (1+H)/(1+H+‖x‖²)`.  Then
`E_k(x; H) = ‖x‖^k (1+H+‖x‖²)^(m-k) Φ_k(a; α, β)`, where `Φ_k(a; α, β) = sys (stabG m α β) k a` is a polynomial in all variables
(`stab_chart`).  The shifts `H ≥ 0` correspond to `0 < α ≤ 1`, `0 < β < 1`.

* (A) `stab_regular_of_zero` (Proposition 8.2 of the paper): for `(α, β)` in the closed square `[0,1]²` all zeros `a ≠ 0` of
  `Φ(·; α, β)` are regular `n`-gons.  In the interior this is the main theorem, for `β = 1` it follows from Newton's identities,
  and for `α β = 0`, `β < 1` from the paired Fejér test.
* (B) `stab_local_regular` (Lemma 8.3): near a regular `n`-gon the distance to the regular `n`-gons is at most `C ‖Φ‖`, because
  the kernel of the derivative is only the complex line through the `n`-gon (Lemma 8.1).
* (C) `stab_uniform`: by compactness of `S × [0,1]²` the same estimate holds, with one constant, on a neighbourhood of this set.
  For `α ≤ 1` it gives (ii); zeros with `α` slightly larger than `1` give (iii).
-/

open Finset ComplexConjugate

namespace NR

/-- The Euclidean norm on `ℂ^n`. -/
noncomputable def enorm2 {n : ℕ} (x : Fin n → ℂ) : ℝ := √(∑ j, Complex.normSq (x j))

/-! ### The coefficients -/

/-- Homogeneity of the coefficients: `coef m k (t A) (t² y) = t^(m-k) coef m k A y`, written without subtraction. -/
theorem stab_coef_scale (t A y : ℝ) (m : ℕ) : ∀ k : ℕ,
    t ^ k * coef m k (t * A) (t ^ 2 * y) = t ^ m * coef m k A y := by
  induction m with
  | zero => intro k; cases k <;> simp [coef]
  | succ m ih =>
    intro k
    cases k with
    | zero =>
      simp only [coef]
      linear_combination t * A * ih 0 + 2 * t * y * ih 1
    | succ k =>
      simp only [coef]
      linear_combination t * A * ih (k + 1) + t * ih k + t * y * ih (k + 2)

/-- For `y = 0` only the binomial term remains. -/
theorem stab_coef_zero (A : ℝ) (m : ℕ) : ∀ k : ℕ, k ≤ m → coef m k A 0 = m.choose k * A ^ (m - k) := by
  have h0 : ∀ m k : ℕ, m < k → coef m k A 0 = 0 := by
    intro m
    induction m with
    | zero => intro k hk; cases k <;> simp_all [coef]
    | succ m ih =>
      intro k hk
      cases k with
      | zero => omega
      | succ k => simp [coef, ih (k + 1) (by omega), ih k (by omega)]
  induction m with
  | zero => intro k hk; obtain rfl : k = 0 := by omega
            simp [coef]
  | succ m ih =>
    intro k hk
    cases k with
    | zero => simp [coef, ih 0 (Nat.zero_le _), pow_succ']
    | succ k =>
      rcases Nat.lt_or_ge k m with h | h
      · have e : m - k = m - (k + 1) + 1 := by omega
        simp only [coef]
        rw [ih (k + 1) h, ih k (by omega), Nat.choose_succ_succ, Nat.add_sub_add_right, e, pow_succ]
        push_cast
        ring
      · obtain rfl : k = m := by omega
        simp [coef, h0 k (k + 1) (by omega), ih k le_rfl]

/-- The coefficients are nonnegative for `A, y ≥ 0`. -/
theorem stab_coef_nonneg {A y : ℝ} (hA : 0 ≤ A) (hy : 0 ≤ y) (m : ℕ) : ∀ k : ℕ, 0 ≤ coef m k A y := by
  induction m with
  | zero => intro k; cases k <;> simp [coef]
  | succ m ih =>
    intro k
    cases k with
    | zero =>
      have h0 := mul_nonneg hA (ih 0)
      have h1 := mul_nonneg hy (ih 1)
      simp only [coef]
      linarith
    | succ k =>
      have h0 := mul_nonneg hA (ih (k + 1))
      have h1 := mul_nonneg hy (ih (k + 2))
      have h2 := ih k
      simp only [coef]
      linarith

/-- The coefficients of order `k ≤ m` are positive for `A > 0`, `y ≥ 0`. -/
theorem stab_coef_pos {A y : ℝ} (hA : 0 < A) (hy : 0 ≤ y) (m : ℕ) : ∀ k : ℕ, k ≤ m → 0 < coef m k A y := by
  induction m with
  | zero => intro k hk; obtain rfl : k = 0 := by omega
            simp [coef]
  | succ m ih =>
    intro k hk
    cases k with
    | zero =>
      have h0 := mul_pos hA (ih 0 (Nat.zero_le _))
      have h1 := mul_nonneg hy (stab_coef_nonneg hA.le hy m 1)
      simp only [coef]
      linarith
    | succ k =>
      have h0 := mul_nonneg hA.le (stab_coef_nonneg hA.le hy m (k + 1))
      have h1 := mul_nonneg hy (stab_coef_nonneg hA.le hy m (k + 2))
      have h2 := ih k (by omega)
      simp only [coef]
      linarith

/-- Along nonnegative functions `A(t)`, `Y(t)` with nonnegative derivatives the coefficients have nonnegative derivatives. -/
theorem stab_coef_hasDerivAt {A Y : ℝ → ℝ} {A' Y' t : ℝ} (hA : HasDerivAt A A' t) (hY : HasDerivAt Y Y' t)
    (hA0 : 0 ≤ A t) (hY0 : 0 ≤ Y t) (hA' : 0 ≤ A') (hY' : 0 ≤ Y') (m : ℕ) : ∀ k : ℕ,
    ∃ d : ℝ, 0 ≤ d ∧ HasDerivAt (fun s => coef m k (A s) (Y s)) d t := by
  induction m with
  | zero =>
    intro k
    cases k with
    | zero => exact ⟨0, le_rfl, hasDerivAt_const t (1 : ℝ)⟩
    | succ k => exact ⟨0, le_rfl, hasDerivAt_const t (0 : ℝ)⟩
  | succ m ih =>
    intro k
    cases k with
    | zero =>
      obtain ⟨d0, h0, h0'⟩ := ih 0
      obtain ⟨d1, h1, h1'⟩ := ih 1
      have c0 := stab_coef_nonneg hA0 hY0 m 0
      have c1 := stab_coef_nonneg hA0 hY0 m 1
      refine ⟨_, ?_, (hA.mul h0').add ((hY.const_mul 2).mul h1')⟩
      positivity
    | succ k =>
      obtain ⟨d0, h0, h0'⟩ := ih (k + 1)
      obtain ⟨d1, h1, h1'⟩ := ih k
      obtain ⟨d2, h2, h2'⟩ := ih (k + 2)
      have c0 := stab_coef_nonneg hA0 hY0 m (k + 1)
      have c1 := stab_coef_nonneg hA0 hY0 m (k + 2)
      refine ⟨_, ?_, ((hA.mul h0').add h1').add (hY.mul h2')⟩
      positivity

/-- The coefficients are polynomials in `A` and `y`, hence smooth. -/
theorem stab_coef_contDiff {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] {A Y : X → ℝ}
    (hA : ContDiff ℝ 1 A) (hY : ContDiff ℝ 1 Y) (m : ℕ) : ∀ k : ℕ,
    ContDiff ℝ 1 (fun p => coef m k (A p) (Y p)) := by
  induction m with
  | zero => intro k; cases k <;> exact contDiff_const
  | succ m ih =>
    intro k
    cases k with
    | zero => exact (hA.mul (ih 0)).add ((contDiff_const.mul hY).mul (ih 1))
    | succ k => exact ((hA.mul (ih (k + 1))).add (ih k)).add (hY.mul (ih (k + 2)))

/-! ### Strict positivity of the pair kernel of the limiting systems -/

/-- The sequence `k ↦ 1/(a + k)`, `a > 0`, lies in the cone. -/
theorem stab_cone_inv (m : ℕ) : ∀ a : ℝ, 0 < a → Cone m (fun k => (a + k)⁻¹) := by
  induction m with
  | zero => intro a ha; show 0 ≤ (a + ((0 : ℕ) : ℝ))⁻¹; positivity
  | succ m ih =>
    intro a ha
    have hm : (0 : ℝ) < (m : ℝ) + 1 := by positivity
    refine ⟨(a + m + 1)⁻¹, fun k => (a + m + 1)⁻¹ * ((a + k)⁻¹ * ((m : ℝ) + 1 + k)⁻¹), by positivity,
      ((ih a ha).mul (ih _ hm)).smul (by positivity), fun k _ => ?_⟩
    have h1 : a + (k : ℝ) ≠ 0 := by positivity
    have h2 : a + m + 1 ≠ 0 := by positivity
    have h3 : (m : ℝ) + 1 + k ≠ 0 := by positivity
    field_simp
    ring

/-- The sequence `k ↦ (m - k) τ = τ (m² - k²)/(m + k)`, `τ ≥ 0`, lies in the cone. -/
theorem stab_cone_linear (m : ℕ) {τ : ℝ} (hτ : 0 ≤ τ) : Cone m (fun k => ((m : ℝ) - k) * τ) := by
  cases m with
  | zero => show 0 ≤ (((0 : ℕ) : ℝ) - ((0 : ℕ) : ℝ)) * τ; simp
  | succ m =>
    refine (((stab_cone_inv m (m + 1) (by positivity)).raise).smul hτ).congr fun k _ => ?_
    have h3 : (m : ℝ) + 1 + k ≠ 0 := by positivity
    push_cast
    field_simp
    ring

/-- `m^(2i)` dominates `2 m (m-1)^(2i)` for large `i`. -/
theorem stab_exists_pow {m : ℕ} (hm : 1 ≤ m) :
    ∃ i : ℕ, 2 * (m : ℝ) * ((m : ℝ) - 1) ^ (2 * i) < (m : ℝ) ^ (2 * i) := by
  have hm' : (1 : ℝ) ≤ m := by exact_mod_cast hm
  have hm0 : (0 : ℝ) < m := by linarith
  have hb : (((m : ℝ) - 1) / m) ^ 2 < 1 := by
    rw [div_pow, div_lt_one (by positivity)]
    nlinarith
  obtain ⟨i, hi⟩ := exists_pow_lt_of_lt_one (show 0 < 1 / (2 * (m : ℝ)) by positivity) hb
  refine ⟨i, ?_⟩
  rw [← pow_mul, div_pow, div_lt_div_iff₀ (by positivity) (by positivity)] at hi
  linarith

/-- The cosine sum of `cosh ((m - k) τ)` is strictly positive for `τ > 0`. -/
theorem stab_cosh_sum_pos {m : ℕ} (hm : 1 ≤ m) {τ : ℝ} (hτ : 0 < τ) {w : ℂ} (hw : Complex.normSq w = 1) :
    0 < ∑ k ∈ range (m + 1), wt m w k * Real.cosh (((m : ℝ) - k) * τ) := by
  have hs : HasSum (fun i : ℕ => ∑ k ∈ range (m + 1),
      wt m w k * ((((m : ℝ) - k) * τ) ^ (2 * i) / ((2 * i).factorial : ℝ)))
      (∑ k ∈ range (m + 1), wt m w k * Real.cosh (((m : ℝ) - k) * τ)) :=
    hasSum_sum fun k _ => (Real.hasSum_cosh _).mul_left (wt m w k)
  have e : ∀ i : ℕ, ∑ k ∈ range (m + 1), wt m w k * ((((m : ℝ) - k) * τ) ^ (2 * i) / ((2 * i).factorial : ℝ)) =
      (∑ k ∈ range (m + 1), wt m w k * (((m : ℝ) - k) * τ) ^ (2 * i)) / ((2 * i).factorial : ℝ) := by
    intro i
    rw [Finset.sum_div]
    exact Finset.sum_congr rfl fun k _ => (mul_div_assoc _ _ _).symm
  -- all terms are nonnegative
  have h0 : ∀ i : ℕ, 0 ≤ ∑ k ∈ range (m + 1),
      wt m w k * ((((m : ℝ) - k) * τ) ^ (2 * i) / ((2 * i).factorial : ℝ)) := by
    intro i
    rw [e]
    exact div_nonneg (((stab_cone_linear m hτ.le).pow (2 * i)).sum_nonneg (wt m w)
      (fun j hj => kernel_sum_nonneg m j hj hw)) (Nat.cast_nonneg _)
  -- one of them is positive
  obtain ⟨i, hi⟩ := stab_exists_pow hm
  refine lt_of_lt_of_le ?_ (le_hasSum hs i fun j _ => h0 j)
  rw [e]
  refine div_pos ?_ (by positivity)
  have hwn : ‖w‖ = 1 := by
    have h := Complex.normSq_eq_norm_sq w
    rw [hw] at h
    exact (pow_eq_one_iff_of_nonneg (norm_nonneg w) two_ne_zero).1 h.symm
  have hterm : ∀ k ∈ range m, -(2 * ((m : ℝ) - 1) ^ (2 * i) * τ ^ (2 * i)) ≤
      wt m w (k + 1) * (((m : ℝ) - ((k + 1 : ℕ) : ℝ)) * τ) ^ (2 * i) := by
    intro k hk
    have hk' : (k : ℝ) + 1 ≤ m := by exact_mod_cast Finset.mem_range.1 hk
    have hk0 : (0 : ℝ) ≤ k := Nat.cast_nonneg k
    have h1 : |wt m w (k + 1)| ≤ 2 := by
      have h2 : |(w ^ (k + 1)).re| ≤ 1 := by
        refine (Complex.abs_re_le_norm _).trans ?_
        rw [norm_pow, hwn, one_pow]
      have h3 : 0 ≤ 1 - ((k : ℝ) + 1) / ((m : ℝ) + 1) := by
        rw [sub_nonneg, div_le_one (by positivity)]
        linarith
      have h4 : 1 - ((k : ℝ) + 1) / ((m : ℝ) + 1) ≤ 1 := by
        have : 0 ≤ ((k : ℝ) + 1) / ((m : ℝ) + 1) := by positivity
        linarith
      rw [wt_succ, abs_mul, abs_mul, abs_of_nonneg h3, abs_two]
      nlinarith [abs_nonneg (w ^ (k + 1)).re]
    have h5 : ((m : ℝ) - ((k + 1 : ℕ) : ℝ)) ^ (2 * i) ≤ ((m : ℝ) - 1) ^ (2 * i) := by
      refine pow_le_pow_left₀ ?_ ?_ _ <;> push_cast <;> linarith
    have h6 : 0 ≤ ((m : ℝ) - ((k + 1 : ℕ) : ℝ)) ^ (2 * i) := (even_two_mul i).pow_nonneg _
    have h7 : 0 < τ ^ (2 * i) := by positivity
    rw [mul_pow, ← mul_assoc]
    have h8 : -(2 * ((m : ℝ) - 1) ^ (2 * i)) ≤ wt m w (k + 1) * ((m : ℝ) - ((k + 1 : ℕ) : ℝ)) ^ (2 * i) := by
      have h9 := (abs_le.1 h1).1
      nlinarith
    calc -(2 * ((m : ℝ) - 1) ^ (2 * i) * τ ^ (2 * i)) = -(2 * ((m : ℝ) - 1) ^ (2 * i)) * τ ^ (2 * i) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right h8 h7.le
  have h2 := Finset.sum_le_sum hterm
  rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul] at h2
  rw [Finset.sum_range_succ', wt_zero, one_mul]
  have h7 : 0 < τ ^ (2 * i) := by positivity
  have h3 : (((m : ℝ) - ((0 : ℕ) : ℝ)) * τ) ^ (2 * i) = (m : ℝ) ^ (2 * i) * τ ^ (2 * i) := by
    rw [Nat.cast_zero, sub_zero, mul_pow]
  rw [h3]
  have h4 := mul_lt_mul_of_pos_right hi h7
  linarith

/-- The weights `wt` in the notation of the pair kernel. -/
theorem stab_sum_wt (m : ℕ) (θ : ℝ) (φ : ℕ → ℝ) :
    ∑ k ∈ range (m + 1), wt m (Complex.exp (θ * Complex.I)) k * φ k =
      φ 0 + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * φ k * Real.cos (k * θ) := by
  have h1 : ∀ (f : ℕ → ℝ) (M : ℕ), ∑ k ∈ Icc 1 M, f k = ∑ k ∈ range M, f (k + 1) := by
    intro f M
    induction M with
    | zero => simp
    | succ M ih => rw [Finset.sum_Icc_succ_top (by omega), ih, Finset.sum_range_succ]
  have h2 : ∀ k : ℕ, (Complex.exp (θ * Complex.I) ^ k).re = Real.cos (k * θ) := by
    intro k
    rw [← Complex.exp_natCast_mul, ← mul_assoc]
    exact_mod_cast Complex.exp_ofReal_mul_I_re (k * θ)
  rw [Finset.sum_range_succ', wt_zero, h1, Finset.mul_sum, add_comm, one_mul]
  congr 1
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [wt_succ, h2]
  push_cast
  ring

/-- `cosh` is strictly increasing on `[0, ∞)`. -/
theorem stab_cosh_lt {x y : ℝ} (hx : 0 ≤ x) (hxy : x < y) : Real.cosh x < Real.cosh y := by
  rw [Real.cosh_eq, Real.cosh_eq, Real.exp_neg, Real.exp_neg]
  have h1 : 1 ≤ Real.exp x := Real.one_le_exp hx
  have h2 : Real.exp x < Real.exp y := Real.exp_lt_exp.2 hxy
  generalize Real.exp x = u at h1 h2 ⊢
  generalize Real.exp y = v at h2 ⊢
  have hu : 0 < u := by linarith
  have hv : 0 < v := by linarith
  have h3 : (u * v)⁻¹ < 1 := inv_lt_one_of_one_lt₀ (by nlinarith)
  have h4 : v + v⁻¹ - (u + u⁻¹) = (v - u) * (1 - (u * v)⁻¹) := by
    field_simp
    ring
  have h5 : 0 < (v - u) * (1 - (u * v)⁻¹) := mul_pos (by linarith) (by linarith)
  linarith

/-- Positivity of the pair kernel, abstract form: `0 ≤ τ ≤ l`, `l > 0`. -/
theorem stab_pair_pos {m : ℕ} (hm : 1 ≤ m) {τ l : ℝ} (hτ : 0 ≤ τ) (hl : 0 < l) (hτl : τ ≤ l) (θ : ℝ) :
    0 < Real.cosh (m * l) + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) *
      Real.cosh (((m : ℝ) - k) * τ) * Real.cos (k * θ) := by
  have hm0 : (0 : ℝ) < m := by exact_mod_cast hm
  have hw : Complex.normSq (Complex.exp (θ * Complex.I)) = 1 := by
    rw [Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow]
  have h := stab_sum_wt m θ (fun k => Real.cosh (((m : ℝ) - k) * τ))
  simp only [Nat.cast_zero, sub_zero] at h
  rcases hτ.eq_or_lt with h0 | h0
  · have h1 := (stab_cone_linear m hτ).cosh_sum_nonneg (wt m (Complex.exp (θ * Complex.I)))
      (fun j hj => kernel_sum_nonneg m j hj hw)
    rw [h] at h1
    have h2 : Real.cosh (m * τ) < Real.cosh (m * l) :=
      stab_cosh_lt (by positivity) (mul_lt_mul_of_pos_left (h0 ▸ hl) hm0)
    linarith
  · have h1 := stab_cosh_sum_pos hm h0 hw
    rw [h] at h1
    have h2 : Real.cosh (m * τ) ≤ Real.cosh (m * l) := by
      rcases hτl.eq_or_lt with h3 | h3
      · rw [h3]
      · exact (stab_cosh_lt (by positivity) (mul_lt_mul_of_pos_left h3 hm0)).le
    linarith

/-- The function `q(r) = β/r + (1-β) r` changes at most as fast as `r` on the logarithmic scale. -/
theorem stab_log_le {β : ℝ} (hβ0 : 0 ≤ β) (hβ1 : β < 1) {r s : ℝ} (hr : 0 < r) (hs : 0 < s) :
    |Real.log ((β / r + (1 - β) * r) / (β / s + (1 - β) * s))| ≤ |Real.log (r / s)| := by
  have hq : ∀ t : ℝ, 0 < t → 0 < β / t + (1 - β) * t := by
    intro t ht
    have h1 : 0 < (1 - β) * t := mul_pos (by linarith) ht
    have h2 : 0 ≤ β / t := by positivity
    linarith
  -- the case `s ≤ r`
  have main : ∀ r s : ℝ, 0 < r → 0 < s → s ≤ r →
      |Real.log ((β / r + (1 - β) * r) / (β / s + (1 - β) * s))| ≤ |Real.log (r / s)| := by
    intro r s hr hs hsr
    have h1 : β / r ≤ β / s := div_le_div_of_nonneg_left hβ0 hs hsr
    have hqr := hq r hr
    have hqs := hq s hs
    have h2 : (β / r + (1 - β) * r) / (β / s + (1 - β) * s) ≤ r / s := by
      rw [div_le_div_iff₀ hqs hs]
      have e1 : r * (β / s + (1 - β) * s) - (β / r + (1 - β) * r) * s = r * (β / s) - s * (β / r) := by ring
      have e2 : s * (β / r) ≤ r * (β / s) := mul_le_mul hsr h1 (by positivity) hr.le
      linarith
    have h3 : s / r ≤ (β / r + (1 - β) * r) / (β / s + (1 - β) * s) := by
      rw [div_le_div_iff₀ hr hqs]
      have e1 : (β / r + (1 - β) * r) * r - s * (β / s + (1 - β) * s) = (1 - β) * (r ^ 2 - s ^ 2) := by
        field_simp
        ring
      have e2 : 0 ≤ (1 - β) * (r ^ 2 - s ^ 2) := mul_nonneg (by linarith) (by nlinarith)
      linarith
    have h4 : 0 ≤ Real.log (r / s) := Real.log_nonneg ((one_le_div hs).2 hsr)
    rw [abs_of_nonneg h4, abs_le]
    constructor
    · rw [← Real.log_inv, inv_div]
      exact Real.log_le_log (by positivity) h3
    · exact Real.log_le_log (by positivity) h2
  rcases le_total s r with h | h
  · exact main r s hr hs h
  · have h1 := main s r hs hr h
    rwa [← inv_div, Real.log_inv, abs_neg, ← inv_div r s, Real.log_inv, abs_neg] at h1

/-! ### Regular polygons -/

/-- All vertices of a regular polygon have the same modulus. -/
theorem stab_normSq_eq {n : ℕ} {x : Fin n → ℂ} (hx : IsRegularPolygon x) :
    ∃ t : ℝ, ∀ j, Complex.normSq (x j) = t := by
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · exact ⟨0, fun j => j.elim0⟩
  obtain ⟨-, a, -, hxa⟩ := hx
  refine ⟨Complex.normSq (x ⟨0, hn⟩), fun j => ?_⟩
  have h1 : Complex.normSq (x j) ^ n = Complex.normSq (x ⟨0, hn⟩) ^ n := by
    rw [← map_pow, ← map_pow, hxa, hxa]
  exact (pow_left_inj₀ (Complex.normSq_nonneg _) (Complex.normSq_nonneg _) hn.ne').1 h1

/-- A regular polygon is a zero of every system `sys g`. -/
theorem stab_sys_regular {n : ℕ} {x : Fin n → ℂ} (hx : IsRegularPolygon x) (g : ℕ → ℝ → ℝ) {k : ℕ}
    (hk : 1 ≤ k) (hkn : k ≤ n - 1) : sys g k x = 0 := by
  obtain ⟨t, ht⟩ := stab_normSq_eq hx
  simp only [sys, ht, ← Finset.sum_mul]
  rw [hx.psum_eq_zero (by omega) (by omega), zero_mul]

/-- Nonzero multiples of regular polygons are regular polygons. -/
theorem stab_regular_mul {n : ℕ} {x : Fin n → ℂ} (hx : IsRegularPolygon x) {c : ℂ} (hc : c ≠ 0) :
    IsRegularPolygon (fun j => c * x j) := by
  obtain ⟨hinj, a, ha, hxa⟩ := hx
  refine ⟨fun i j hij => hinj (mul_left_cancel₀ hc hij), c ^ n * a, mul_ne_zero (pow_ne_zero n hc) ha, fun j => ?_⟩
  rw [mul_pow, hxa]

/-- There are regular polygons. -/
theorem stab_exists_regular {n : ℕ} (hn : 2 ≤ n) : ∃ x : Fin n → ℂ, IsRegularPolygon x := by
  have h := Complex.isPrimitiveRoot_exp n (by omega)
  refine ⟨fun j => Complex.exp (2 * Real.pi * Complex.I / n) ^ (j : ℕ), fun i j hij => ?_, 1, one_ne_zero, fun j => ?_⟩
  · exact Fin.ext (h.pow_inj i.2 j.2 hij)
  · rw [← pow_mul, mul_comm (j : ℕ) n, pow_mul, h.pow_eq_one, one_pow]

/-! ### The compact family of systems -/

/-- The radial functions of the compact family (label `eq:Phi` in the paper): `Φ_k(a; α, β) = sys (stabG (n-1) α β) k a`. -/
noncomputable def stabG (m : ℕ) (α β : ℝ) (k : ℕ) (y : ℝ) : ℝ :=
  coef m k (β + (1 - β) * y) (α * β * (1 - β) * y)

/-- The relation between `E` and `Φ` (label `eq:EPhi` in the paper), `E_k(ρ a; H) = ρ^k D^(m-k) Φ_k(a; α, β)`, written without
subtraction in the exponent. -/
theorem stab_E_eq {n : ℕ} {H ρ D α β : ℝ} (h1 : H + 1 = D * β) (h2 : ρ ^ 2 = D * (1 - β))
    (h3 : ρ ^ 2 = D ^ 2 * (α * β * (1 - β))) (a : Fin n → ℂ) (k : ℕ) :
    (D : ℂ) ^ k * E n H k (fun j => (ρ : ℂ) * a j) =
      (ρ : ℂ) ^ k * (D : ℂ) ^ (n - 1) * sys (stabG (n - 1) α β) k a := by
  unfold E sys
  rw [Finset.mul_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  have e : Complex.normSq ((ρ : ℂ) * a j) = ρ ^ 2 * Complex.normSq (a j) := by
    rw [map_mul, Complex.normSq_ofReal, sq]
  have e1 : Gk n H k (Complex.normSq ((ρ : ℂ) * a j)) =
      coef (n - 1) k (D * (β + (1 - β) * Complex.normSq (a j)))
        (D ^ 2 * (α * β * (1 - β) * Complex.normSq (a j))) := by
    unfold Gk
    rw [e]
    congr 1
    · linear_combination h1 + Complex.normSq (a j) * h2
    · linear_combination Complex.normSq (a j) * h3
  have h := congrArg (fun s : ℝ => (s : ℂ)) (stab_coef_scale D (β + (1 - β) * Complex.normSq (a j))
    (α * β * (1 - β) * Complex.normSq (a j)) (n - 1) k)
  simp only [Complex.ofReal_mul, Complex.ofReal_pow] at h
  rw [e1, mul_pow]
  unfold stabG
  linear_combination (ρ : ℂ) ^ k * a j ^ k * h

/-- The case `β < 1`, `α β = 0` of Proposition 8.2 of the paper: the paired test for the limiting systems. -/
theorem stab_regular_of_limit {n : ℕ} (hn : 2 ≤ n) {β : ℝ} (hβ0 : 0 ≤ β) (hβ1 : β < 1)
    {a : Fin n → ℂ} (ha : a ≠ 0)
    (h : ∀ k, 1 ≤ k → k ≤ n - 1 →
      ∑ j, a j ^ k * (((β + (1 - β) * Complex.normSq (a j)) ^ (n - 1 - k) : ℝ) : ℂ) = 0) :
    IsRegularPolygon a := by
  have hn1 : ((n : ℕ) : ℝ) = ((n - 1 : ℕ) : ℝ) + 1 := by
    rw [Nat.cast_sub (by omega)]
    push_cast
    ring
  have hq : ∀ t : ℝ, 0 < t → 0 < β + (1 - β) * t ^ 2 := by
    intro t ht
    have h1 : 0 < (1 - β) * t ^ 2 := mul_pos (by linarith) (by positivity)
    linarith
  -- the quotients `f_k / w`
  have hquot : ∀ k : ℕ, k ≤ n - 1 → ∀ t : ℝ, 0 < t →
      t ^ k * (β + (1 - β) * t ^ 2) ^ (n - 1 - k) / t ^ (n - 1) = (β / t + (1 - β) * t) ^ (n - 1 - k) := by
    intro k hk t ht
    have e1 : t ^ (n - 1) = t ^ k * t ^ (n - 1 - k) := by rw [← pow_add]; congr 1; omega
    have e2 : β / t + (1 - β) * t = (β + (1 - β) * t ^ 2) / t := by
      field_simp
    rw [e1, e2, div_pow, mul_div_mul_left _ _ (by positivity)]
  refine regular_of_pair_test hn (A := Set.Ioi 0) (fun r hr => hr) (fun r => r ^ (n - 1))
    (fun k r => r ^ k * (β + (1 - β) * r ^ 2) ^ (n - 1 - k)) (fun r hr => pow_pos hr _)
    (fun k _ _ r hr => mul_pos (pow_pos hr _) (pow_pos (hq r hr) _))
    (fun k hk _ => by rw [zero_pow (by omega), zero_mul]) ?_ ha ?_ ?_
  · intro r hr s hs hrs θ
    have hr0 : 0 < r := hr
    have hs0 : 0 < s := hs
    have hl : 0 < |Real.log (r / s)| := by
      rw [abs_pos]
      refine Real.log_ne_zero_of_pos_of_ne_one (by positivity) ?_
      rw [Ne, div_eq_one_iff_eq hs0.ne']
      exact hrs
    have hpos := stab_pair_pos (m := n - 1) (by omega) (abs_nonneg _) hl (stab_log_le hβ0 hβ1 hr0 hs0) θ
    refine hpos.trans_eq ?_
    unfold pairV
    congr 1
    · have e1 : ((n - 1 : ℕ) : ℝ) * |Real.log (r / s)| = |Real.log (r ^ (n - 1) / s ^ (n - 1))| := by
        rw [← div_pow, Real.log_pow, abs_mul, Nat.abs_cast]
      rw [e1, Real.cosh_abs, Real.cosh_log (by positivity), inv_div]
    · congr 1
      refine Finset.sum_congr rfl fun k hk => ?_
      have hk2 : k ≤ n - 1 := (Finset.mem_Icc.1 hk).2
      have e2 : ((n - 1 - k : ℕ) : ℝ) = ((n - 1 : ℕ) : ℝ) - k := Nat.cast_sub hk2
      have e3 : ∀ T : ℝ, Real.cosh ((((n - 1 : ℕ) : ℝ) - k) * |T|) = Real.cosh (((n - 1 - k : ℕ) : ℝ) * T) := by
        intro T
        rw [← e2, ← Real.cosh_abs (((n - 1 - k : ℕ) : ℝ) * T), abs_mul, Nat.abs_cast]
      simp only
      rw [hquot k hk2 r hr0, hquot k hk2 s hs0, ← div_pow, Real.log_pow, e3, hn1]
  · intro j
    rcases eq_or_ne (a j) 0 with h0 | h0
    · exact Or.inl h0
    · exact Or.inr (norm_pos_iff.2 h0)
  · intro k hk1 hk2
    rw [← h k hk1 hk2]
    refine Finset.sum_congr rfl fun j _ => ?_
    have e1 : a j ^ k = (‖a j‖ : ℂ) ^ k * dir (a j) ^ k := by rw [← mul_pow, norm_mul_dir]
    rw [e1, Complex.normSq_eq_norm_sq]
    push_cast
    ring

/-- **Proposition 8.2 of the paper**: for `(α, β)` in the closed square `[0,1]²` the zeros `a ≠ 0` of
`Φ(·; α, β)` are regular `n`-gons. -/
theorem stab_regular_of_zero {n : ℕ} (hn : 2 ≤ n) {α β : ℝ} (hα0 : 0 ≤ α) (hα1 : α ≤ 1) (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1)
    {a : Fin n → ℂ} (ha : a ≠ 0) (h : ∀ k, 1 ≤ k → k ≤ n - 1 → sys (stabG (n - 1) α β) k a = 0) :
    IsRegularPolygon a := by
  rcases hβ1.eq_or_lt with hβ | hβ
  · -- `β = 1`: Newton's identities
    have hp : ∀ k, 0 < k → k < n → ∑ j, a j ^ k = 0 := by
      intro k hk0 hkn
      have h1 := h k hk0 (by omega)
      have h2 : ∀ y : ℝ, stabG (n - 1) α β k y = (n - 1).choose k := by
        intro y
        have e : stabG (n - 1) α β k y = coef (n - 1) k 1 0 := by
          unfold stabG
          rw [hβ]
          congr 1 <;> ring
        rw [e, stab_coef_zero _ _ _ (by omega), one_pow, mul_one]
      simp only [sys, h2, ← Finset.sum_mul] at h1
      refine (mul_eq_zero.1 h1).resolve_right ?_
      have h3 := Nat.choose_pos (show k ≤ n - 1 by omega)
      exact_mod_cast h3.ne'
    exact isRegularPolygon_of_psum_eq_zero hn a
      (injective_of_psum_eq_zero (by omega) a (Function.ne_iff.1 ha) hp) hp
  rcases (mul_nonneg hα0 hβ0).eq_or_lt with h0 | h0
  · -- `α β = 0`: the paired test
    refine stab_regular_of_limit hn hβ0 hβ ha fun k hk1 hk2 => ?_
    have h1 := h k hk1 hk2
    have h2 : ∀ y : ℝ, stabG (n - 1) α β k y = (n - 1).choose k * (β + (1 - β) * y) ^ (n - 1 - k) := by
      intro y
      unfold stabG
      rw [← h0, zero_mul, zero_mul, stab_coef_zero _ _ _ hk2]
    have h3 := Nat.choose_pos hk2
    have h4 : (((n - 1).choose k : ℕ) : ℂ) ≠ 0 := by exact_mod_cast h3.ne'
    refine (mul_eq_zero.1 (Eq.trans ?_ h1)).resolve_left h4
    unfold sys
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [h2]
    push_cast
    ring
  · -- `0 < α ≤ 1`, `0 < β < 1`: the main theorem
    have hβ' : 0 < β := by
      rcases hβ0.eq_or_lt with h1 | h1
      · rw [← h1, mul_zero] at h0
        exact absurd h0 (lt_irrefl _)
      · exact h1
    have hα' : 0 < α := (mul_pos_iff_of_pos_right hβ').1 h0
    obtain ⟨D, hD⟩ : ∃ D : ℝ, D = (α * β)⁻¹ := ⟨_, rfl⟩
    have hD0 : 0 < D := by rw [hD]; positivity
    have hD1 : D * (α * β) = 1 := by rw [hD]; exact inv_mul_cancel₀ h0.ne'
    have hρ : 0 < D * (1 - β) := mul_pos hD0 (by linarith)
    have hsq : √(D * (1 - β)) ^ 2 = D * (1 - β) := Real.sq_sqrt hρ.le
    have hρ0 : ((√(D * (1 - β)) : ℝ) : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 (Real.sqrt_pos.2 hρ).ne'
    have hH : 0 ≤ D * β - 1 := by nlinarith [mul_nonneg (mul_pos hD0 hβ').le (sub_nonneg.2 hα1)]
    have hE : ∀ k, 1 ≤ k → k ≤ n - 1 →
        E n (D * β - 1) k (fun j => ((√(D * (1 - β)) : ℝ) : ℂ) * a j) = 0 := by
      intro k hk1 hk2
      have h1 := stab_E_eq (n := n) (H := D * β - 1) (ρ := √(D * (1 - β))) (D := D) (α := α) (β := β)
        (by ring) hsq (by rw [hsq]; linear_combination (-(D * (1 - β))) * hD1) a k
      rw [h k hk1 hk2, mul_zero] at h1
      exact (mul_eq_zero.1 h1).resolve_left (pow_ne_zero _ (Complex.ofReal_ne_zero.2 hD0.ne'))
    have hx : (fun j => ((√(D * (1 - β)) : ℝ) : ℂ) * a j) ≠ 0 := by
      obtain ⟨j, hj⟩ := Function.ne_iff.1 ha
      exact Function.ne_iff.2 ⟨j, mul_ne_zero hρ0 hj⟩
    have h2 := stab_regular_mul ((constOnCircle_iff hn hH hx).1 ((constOnCircle_iff_E _ _ _).2 hE)) (inv_ne_zero hρ0)
    simpa only [inv_mul_cancel_left₀ hρ0] using h2

/-! ### Smoothness and the local estimate -/

/-- The family `Φ(a; α, β)` as a map of all variables. -/
noncomputable def stabF (n : ℕ) (p : (Fin n → ℂ) × ℝ × ℝ) : Fin (n - 1) → ℂ :=
  sysMap (stabG (n - 1) p.2.1 p.2.2) p.1

/-- `Φ` is smooth in all variables (it is a polynomial in the real coordinates). -/
theorem stabF_contDiff (n : ℕ) : ContDiff ℝ 1 (stabF n) := by
  rw [contDiff_pi]
  intro i
  unfold stabF sysMap sys stabG
  refine ContDiff.sum fun j _ => ?_
  have h1 : ContDiff ℝ 1 (fun p : (Fin n → ℂ) × ℝ × ℝ => p.1 j) := by fun_prop
  have hα : ContDiff ℝ 1 (fun p : (Fin n → ℂ) × ℝ × ℝ => p.2.1) := contDiff_fst.comp contDiff_snd
  have hβ : ContDiff ℝ 1 (fun p : (Fin n → ℂ) × ℝ × ℝ => p.2.2) := contDiff_snd.comp contDiff_snd
  have h2 : ContDiff ℝ 1 (fun p : (Fin n → ℂ) × ℝ × ℝ => Complex.normSq (p.1 j)) := by
    simp only [Complex.normSq_apply]
    have hr := Complex.reCLM.contDiff.comp h1
    have hi := Complex.imCLM.contDiff.comp h1
    exact (hr.mul hr).add (hi.mul hi)
  exact (h1.pow _).mul (Complex.ofRealCLM.contDiff.comp (stab_coef_contDiff
    (hβ.add ((contDiff_const.sub hβ).mul h2)) (((hα.mul hβ).mul (contDiff_const.sub hβ)).mul h2) _ _))

/-- `Φ` vanishes at regular polygons, for all real parameters. -/
theorem stabF_regular {n : ℕ} {a : Fin n → ℂ} (ha : IsRegularPolygon a) (q : ℝ × ℝ) : stabF n (a, q) = 0 := by
  funext i
  exact stab_sys_regular ha _ (by omega) (by have := i.2; omega)

/-- `Φ(a; α, β) = 0` means that all sums vanish. -/
theorem stabF_eq_zero_iff {n : ℕ} (a : Fin n → ℂ) (α β : ℝ) :
    stabF n (a, α, β) = 0 ↔ ∀ k, 1 ≤ k → k ≤ n - 1 → sys (stabG (n - 1) α β) k a = 0 := by
  constructor
  · intro h k hk1 hk2
    have h1 := congrFun h ⟨k - 1, by omega⟩
    have h2 : k - 1 + 1 = k := by omega
    simpa [stabF, sysMap, h2] using h1
  · intro h
    funext i
    exact h (i + 1) (by omega) (by have := i.2; omega)

/-- For `α ≥ 0` and `β ∈ [0,1]` the radial functions `stabG` have nonnegative derivatives on `(0, ∞)`. -/
theorem stabG_deriv {m : ℕ} {α β : ℝ} (hα : 0 ≤ α) (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1) (k : ℕ) {y : ℝ} (hy : 0 < y) :
    ∃ d : ℝ, 0 ≤ d ∧ HasDerivAt (stabG m α β k) d y := by
  have hβ' : 0 ≤ 1 - β := by linarith
  have h1 : HasDerivAt (fun y : ℝ => β + (1 - β) * y) (1 - β) y := by
    simpa using ((hasDerivAt_id y).const_mul (1 - β)).const_add β
  have h2 : HasDerivAt (fun y : ℝ => α * β * (1 - β) * y) (α * β * (1 - β)) y := by
    simpa using (hasDerivAt_id y).const_mul (α * β * (1 - β))
  exact stab_coef_hasDerivAt h1 h2 (by positivity) (by positivity) hβ' (by positivity) m k

/-- They are positive on `(0, ∞)`. -/
theorem stabG_pos {m : ℕ} {α β : ℝ} (hα : 0 ≤ α) (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1) {k : ℕ} (hk : k ≤ m) {y : ℝ} (hy : 0 < y) :
    0 < stabG m α β k y := by
  have hβ' : 0 ≤ 1 - β := by linarith
  refine stab_coef_pos ?_ (by positivity) m k hk
  rcases hβ0.eq_or_lt with h | h
  · rw [← h]
    simpa using hy
  · positivity

open Topology in
/-- **Lemma 8.3 of the paper** (local estimate).  Near a regular polygon `a₀`, and for parameters near `(α₀, β₀)`, the distance to
the regular polygons is at most a constant times `‖Φ‖`. -/
theorem stab_local_regular {n : ℕ} (hn : 2 ≤ n) {a₀ : Fin n → ℂ} (ha : IsRegularPolygon a₀) {α₀ β₀ : ℝ}
    (hα : 0 ≤ α₀) (hβ0 : 0 ≤ β₀) (hβ1 : β₀ ≤ 1) :
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ p in 𝓝 ((a₀, α₀, β₀) : (Fin n → ℂ) × ℝ × ℝ),
      ∃ b, IsRegularPolygon b ∧ ‖p.1 - b‖ ≤ C * ‖stabF n p‖ := by
  -- the derivative in the direction of `a`
  obtain ⟨-, L, hL, hker, -⟩ := nondegenerate hn (g := stabG (n - 1) α₀ β₀)
    (g' := fun k y => deriv (stabG (n - 1) α₀ β₀ k) y)
    (fun k _ _ y hy => by
      obtain ⟨d, -, hd⟩ := stabG_deriv (m := n - 1) hα hβ0 hβ1 k hy
      rw [hd.deriv]
      exact hd)
    (fun k _ hk y hy => stabG_pos hα hβ0 hβ1 hk hy)
    (fun k _ _ y hy => by
      obtain ⟨d, h0, hd⟩ := stabG_deriv (m := n - 1) hα hβ0 hβ1 k hy
      rw [hd.deriv]
      exact h0) ha
  obtain ⟨F', hF⟩ : ∃ F' : ((Fin n → ℂ) × ℝ × ℝ) →L[ℝ] (Fin (n - 1) → ℂ),
      HasStrictFDerivAt (stabF n) F' (a₀, α₀, β₀) :=
    ⟨_, (stabF_contDiff n).hasStrictFDerivAt one_ne_zero⟩
  have hLF : ∀ v : Fin n → ℂ, F' (v, 0) = L v := by
    intro v
    have h1 : HasFDerivAt (fun a : Fin n → ℂ => stabF n (a, α₀, β₀))
        (F'.comp (ContinuousLinearMap.inl ℝ (Fin n → ℂ) (ℝ × ℝ))) a₀ :=
      HasFDerivAt.comp (g := stabF n) (f := fun a => (a, α₀, β₀)) a₀ hF.hasFDerivAt (hasFDerivAt_prodMk_left a₀ (α₀, β₀))
    have h2 := HasFDerivAt.unique h1 hL
    rw [← h2]
    rfl
  -- the coordinate along `a₀`
  obtain ⟨S, hS⟩ : ∃ S : ℂ, S = ∑ j, a₀ j * conj (a₀ j) := ⟨_, rfl⟩
  have hS0 : S ≠ 0 := by
    have h1 : S = ((∑ j, Complex.normSq (a₀ j) : ℝ) : ℂ) := by
      rw [hS]
      push_cast
      exact Finset.sum_congr rfl fun j _ => Complex.mul_conj _
    obtain ⟨-, c, hc, hac⟩ := ha
    have h2 : a₀ ⟨0, by omega⟩ ≠ 0 := by
      intro h
      apply hc
      rw [← hac ⟨0, by omega⟩, h, zero_pow (by omega)]
    have h3 : 0 < ∑ j, Complex.normSq (a₀ j) :=
      Finset.sum_pos' (fun j _ => Complex.normSq_nonneg _) ⟨_, Finset.mem_univ _, Complex.normSq_pos.2 h2⟩
    rw [h1]
    exact Complex.ofReal_ne_zero.2 h3.ne'
  obtain ⟨s, hs⟩ : ∃ s : (Fin n → ℂ) →ₗ[ℝ] ℂ, ∀ v, s v = ∑ j, v j * conj (a₀ j) :=
    ⟨{ toFun := fun v => ∑ j, v j * conj (a₀ j)
       map_add' := fun v w => by simp only [Pi.add_apply, add_mul, Finset.sum_add_distrib]
       map_smul' := fun c v => by
         simp only [Pi.smul_apply, smul_mul_assoc, Finset.smul_sum, RingHom.id_apply] }, fun _ => rfl⟩
  -- `L` is bounded below on the complement of `a₀`
  obtain ⟨K, hK0, hK⟩ : ∃ K : NNReal, 0 < K ∧ ∀ v, s v = 0 → ‖v‖ ≤ K * ‖L v‖ := by
    have hinj : LinearMap.ker ((L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)).prod s) = ⊥ := by
      rw [LinearMap.ker_eq_bot']
      intro v hv
      have h1 : L v = 0 := congrArg Prod.fst hv
      have h2 : s v = 0 := congrArg Prod.snd hv
      obtain ⟨c, rfl⟩ := (hker v).1 h1
      have h3 : c * S = 0 := by
        rw [← h2, hs, hS, Finset.mul_sum]
        exact Finset.sum_congr rfl fun j _ => (mul_assoc _ _ _).symm
      have h4 : c = 0 := (mul_eq_zero.1 h3).resolve_right hS0
      funext j
      simp [h4]
    obtain ⟨K, hK0, hK⟩ := LinearMap.exists_antilipschitzWith _ hinj
    refine ⟨K, hK0, fun v hv => ?_⟩
    have h1 := hK.le_mul_dist v 0
    simp only [map_zero, dist_zero_right] at h1
    have h2 : ‖((L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)).prod s) v‖ = ‖L v‖ := by
      have e : ((L : (Fin n → ℂ) →ₗ[ℝ] (Fin (n - 1) → ℂ)).prod s) v = (L v, s v) := rfl
      rw [e, hv, Prod.norm_mk, norm_zero, max_eq_left (norm_nonneg _)]
    rwa [h2] at h1
  have hK0' : (0 : ℝ) < K := hK0
  -- the projection to the multiples of `a₀`
  have hcont : Continuous (fun p : (Fin n → ℂ) × ℝ × ℝ => s p.1 / S) := by
    simp only [hs]
    fun_prop
  have hproj : Filter.Tendsto (fun p : (Fin n → ℂ) × ℝ × ℝ =>
      (p, ((fun j => s p.1 / S * a₀ j : Fin n → ℂ), p.2))) (𝓝 (a₀, α₀, β₀)) (𝓝 ((a₀, α₀, β₀), (a₀, α₀, β₀))) := by
    have h1 : Continuous (fun p : (Fin n → ℂ) × ℝ × ℝ => (p, ((fun j => s p.1 / S * a₀ j : Fin n → ℂ), p.2))) := by
      refine continuous_id.prodMk (Continuous.prodMk ?_ continuous_snd)
      exact continuous_pi fun j => hcont.mul continuous_const
    have h2 := h1.tendsto (a₀, α₀, β₀)
    have h3 : s a₀ / S = 1 := by rw [hs, ← hS, div_self hS0]
    simpa only [h3, one_mul] using h2
  have hz : ∀ᶠ p in 𝓝 ((a₀, α₀, β₀) : (Fin n → ℂ) × ℝ × ℝ), s p.1 / S ≠ 0 := by
    refine hcont.continuousAt.eventually_ne ?_
    rw [hs, ← hS, div_self hS0]
    exact one_ne_zero
  have hlit := hproj.eventually (hF.isLittleO.def (show (0 : ℝ) < 1 / (2 * K) by positivity))
  refine ⟨2 * K, by positivity, ?_⟩
  filter_upwards [hz, hlit] with p hp1 hp2
  have hb : IsRegularPolygon (fun j => s p.1 / S * a₀ j) := stab_regular_mul ha hp1
  refine ⟨_, hb, ?_⟩
  have e1 : p - ((fun j => s p.1 / S * a₀ j : Fin n → ℂ), p.2) = (p.1 - (fun j => s p.1 / S * a₀ j), 0) := by
    ext <;> simp
  rw [stabF_regular hb, sub_zero, e1, hLF, Prod.norm_mk, norm_zero, max_eq_left (norm_nonneg _)] at hp2
  have h1 : s (p.1 - (fun j => s p.1 / S * a₀ j)) = 0 := by
    have h2 : s (fun j => s p.1 / S * a₀ j) = s p.1 := by
      rw [hs (fun j => s p.1 / S * a₀ j)]
      simp only [mul_assoc]
      rw [← Finset.mul_sum, ← hS, div_mul_cancel₀ _ hS0]
    rw [map_sub, h2, sub_self]
  have h3 := hK _ h1
  have h4 : ‖L (p.1 - fun j => s p.1 / S * a₀ j)‖ ≤ ‖stabF n p‖ +
      1 / (2 * K) * ‖p.1 - fun j => s p.1 / S * a₀ j‖ := by
    have h5 := norm_sub_norm_le (L (p.1 - fun j => s p.1 / S * a₀ j)) (stabF n p)
    rw [norm_sub_rev] at h5
    linarith
  have h6 := mul_le_mul_of_nonneg_left h4 hK0'.le
  have h7 : (K : ℝ) * (‖stabF n p‖ + 1 / (2 * K) * ‖p.1 - fun j => s p.1 / S * a₀ j‖) =
      K * ‖stabF n p‖ + ‖p.1 - fun j => s p.1 / S * a₀ j‖ / 2 := by
    field_simp
  linarith

/-! ### Compactness -/

open Topology in
/-- The local estimate near every point `(a₀, α₀, β₀)` with `a₀ ≠ 0` and `(α₀, β₀) ∈ [0,1]²`. -/
theorem stab_local {n : ℕ} (hn : 2 ≤ n) {a₀ : Fin n → ℂ} (ha : a₀ ≠ 0) {α₀ β₀ : ℝ}
    (hα0 : 0 ≤ α₀) (hα1 : α₀ ≤ 1) (hβ0 : 0 ≤ β₀) (hβ1 : β₀ ≤ 1) :
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ p in 𝓝 ((a₀, α₀, β₀) : (Fin n → ℂ) × ℝ × ℝ),
      ∃ b, IsRegularPolygon b ∧ ‖p.1 - b‖ ≤ C * ‖stabF n p‖ := by
  by_cases hreg : IsRegularPolygon a₀
  · exact stab_local_regular hn hreg hα0 hβ0 hβ1
  · -- `Φ` is bounded away from `0`, and the distance to a fixed regular polygon is bounded
    have h0 : stabF n (a₀, α₀, β₀) ≠ 0 := fun h =>
      hreg (stab_regular_of_zero hn hα0 hα1 hβ0 hβ1 ha ((stabF_eq_zero_iff _ _ _).1 h))
    have h1 : 0 < ‖stabF n (a₀, α₀, β₀)‖ := norm_pos_iff.2 h0
    obtain ⟨b, hb⟩ := stab_exists_regular hn
    have hc1 : ContinuousAt (fun p : (Fin n → ℂ) × ℝ × ℝ => ‖stabF n p‖) (a₀, α₀, β₀) :=
      (stabF_contDiff n).continuous.norm.continuousAt
    have hc2 : ContinuousAt (fun p : (Fin n → ℂ) × ℝ × ℝ => ‖p.1 - b‖) (a₀, α₀, β₀) := by fun_prop
    have e1 := hc1.eventually_const_lt (half_lt_self h1)
    have e2 := hc2.eventually_lt_const (lt_add_one ‖a₀ - b‖)
    refine ⟨(‖a₀ - b‖ + 1) / (‖stabF n (a₀, α₀, β₀)‖ / 2), by positivity, ?_⟩
    filter_upwards [e1, e2] with p hp1 hp2
    refine ⟨b, hb, ?_⟩
    rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity)]
    exact mul_le_mul hp2.le hp1.le (by positivity) (by positivity)

/-- The compact set `S × [0,1]²`, with the Euclidean unit sphere `S` of `ℂ^n`. -/
def stabK (n : ℕ) : Set ((Fin n → ℂ) × ℝ × ℝ) :=
  {p | ∑ j, Complex.normSq (p.1 j) = 1 ∧ p.2.1 ∈ Set.Icc (0 : ℝ) 1 ∧ p.2.2 ∈ Set.Icc (0 : ℝ) 1}

/-- `S × [0,1]²` is compact. -/
theorem stabK_isCompact (n : ℕ) : IsCompact (stabK n) := by
  have hsub : stabK n ⊆ (Metric.closedBall (0 : Fin n → ℂ) 1) ×ˢ (Set.Icc (0 : ℝ) 1 ×ˢ Set.Icc (0 : ℝ) 1) := by
    rintro ⟨a, α, β⟩ ⟨h1, h2, h3⟩
    refine ⟨?_, h2, h3⟩
    rw [mem_closedBall_zero_iff, pi_norm_le_iff_of_nonneg zero_le_one]
    intro j
    have h4 : Complex.normSq (a j) ≤ 1 := by
      rw [← h1]
      exact Finset.single_le_sum (f := fun j => Complex.normSq (a j)) (fun j _ => Complex.normSq_nonneg _) (Finset.mem_univ j)
    rw [Complex.normSq_eq_norm_sq] at h4
    exact (sq_le_one_iff₀ (norm_nonneg _)).1 h4
  refine ((isCompact_closedBall _ _).prod (isCompact_Icc.prod isCompact_Icc)).of_isClosed_subset ?_ hsub
  have hc : Continuous (fun p : (Fin n → ℂ) × ℝ × ℝ => ∑ j, Complex.normSq (p.1 j)) :=
    continuous_finsetSum _ fun j _ => Complex.continuous_normSq.comp (by fun_prop)
  exact (isClosed_eq hc continuous_const).inter
    ((isClosed_Icc.preimage (by fun_prop)).inter (isClosed_Icc.preimage (by fun_prop)))

/-- The uniform estimate on a neighbourhood of `S × [0,1]²`; it contains `α` slightly larger than `1`. -/
theorem stab_uniform {n : ℕ} (hn : 2 ≤ n) : ∃ C δ : ℝ, 0 < C ∧ 0 < δ ∧
    ∀ (a : Fin n → ℂ) (α β : ℝ), ∑ j, Complex.normSq (a j) = 1 → 0 ≤ α → α < 1 + δ → 0 ≤ β → β ≤ 1 →
      ∃ b, IsRegularPolygon b ∧ ‖a - b‖ ≤ C * ‖stabF n (a, α, β)‖ := by
  have key : ∃ C : ℝ, 0 < C ∧ ∃ U : Set ((Fin n → ℂ) × ℝ × ℝ), IsOpen U ∧ stabK n ⊆ U ∧
      ∀ p ∈ U, ∃ b, IsRegularPolygon b ∧ ‖p.1 - b‖ ≤ C * ‖stabF n p‖ := by
    refine (stabK_isCompact n).induction_on (p := fun s => ∃ C : ℝ, 0 < C ∧ ∃ U : Set ((Fin n → ℂ) × ℝ × ℝ),
      IsOpen U ∧ s ⊆ U ∧ ∀ p ∈ U, ∃ b, IsRegularPolygon b ∧ ‖p.1 - b‖ ≤ C * ‖stabF n p‖) ?_ ?_ ?_ ?_
    · exact ⟨1, one_pos, ∅, isOpen_empty, le_rfl, fun p hp => absurd hp (Set.notMem_empty p)⟩
    · rintro s t hst ⟨C, hC, U, hU, htU, h⟩
      exact ⟨C, hC, U, hU, hst.trans htU, h⟩
    · rintro s t ⟨C, hC, U, hU, hsU, h⟩ ⟨C', hC', U', hU', htU', h'⟩
      refine ⟨max C C', lt_max_of_lt_left hC, U ∪ U', hU.union hU', Set.union_subset_union hsU htU', ?_⟩
      rintro p (hp | hp)
      · obtain ⟨b, hb, hb'⟩ := h p hp
        exact ⟨b, hb, hb'.trans (mul_le_mul_of_nonneg_right (le_max_left _ _) (norm_nonneg _))⟩
      · obtain ⟨b, hb, hb'⟩ := h' p hp
        exact ⟨b, hb, hb'.trans (mul_le_mul_of_nonneg_right (le_max_right _ _) (norm_nonneg _))⟩
    · rintro ⟨a, α, β⟩ ⟨h1, h2, h3⟩
      have ha : a ≠ 0 := by
        rintro rfl
        simp at h1
      obtain ⟨C, hC, hev⟩ := stab_local hn ha h2.1 h2.2 h3.1 h3.2
      obtain ⟨U, hU, hUo, hpU⟩ := eventually_nhds_iff.1 hev
      exact ⟨U, mem_nhdsWithin_of_mem_nhds (hUo.mem_nhds hpU), C, hC, U, hUo, le_rfl, hU⟩
  obtain ⟨C, hC, U, hU, hKU, h⟩ := key
  obtain ⟨δ, hδ, hδU⟩ := (stabK_isCompact n).exists_thickening_subset_open hU hKU
  refine ⟨C, δ, hC, hδ, fun a α β ha hα0 hα1 hβ0 hβ1 => h (a, α, β) ?_⟩
  rcases le_total α 1 with h1 | h1
  · exact hKU ⟨ha, ⟨hα0, h1⟩, ⟨hβ0, hβ1⟩⟩
  · refine hδU (Metric.mem_thickening_iff.2 ⟨(a, 1, β), ⟨ha, ⟨zero_le_one, le_rfl⟩, ⟨hβ0, hβ1⟩⟩, ?_⟩)
    rw [Prod.dist_eq, Prod.dist_eq, dist_self, dist_self, Real.dist_eq, abs_of_nonneg (by linarith)]
    simp only [max_lt_iff]
    exact ⟨hδ, by linarith, hδ⟩

/-! ### Proof of Theorem 1.3(ii) and (iii) -/

/-- The square of the Euclidean norm. -/
theorem stab_enorm2_sq {n : ℕ} (x : Fin n → ℂ) : enorm2 x ^ 2 = ∑ j, Complex.normSq (x j) :=
  Real.sq_sqrt (Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _)

/-- The Euclidean norm of `x ≠ 0` is positive. -/
theorem stab_enorm2_pos {n : ℕ} {x : Fin n → ℂ} (hx : x ≠ 0) : 0 < enorm2 x := by
  obtain ⟨j, hj⟩ := Function.ne_iff.1 hx
  exact Real.sqrt_pos.2 (Finset.sum_pos' (fun j _ => Complex.normSq_nonneg _)
    ⟨j, Finset.mem_univ j, Complex.normSq_pos.2 hj⟩)

/-- Homogeneity of the Euclidean norm. -/
theorem stab_enorm2_mul {n : ℕ} {c : ℝ} (hc : 0 ≤ c) (x : Fin n → ℂ) :
    enorm2 (fun j => (c : ℂ) * x j) = c * enorm2 x := by
  unfold enorm2
  simp only [map_mul, Complex.normSq_ofReal, ← Finset.mul_sum]
  rw [← sq, Real.sqrt_mul (sq_nonneg c), Real.sqrt_sq hc]

/-- Comparison with the maximum norm. -/
theorem stab_enorm2_le {n : ℕ} (x : Fin n → ℂ) : enorm2 x ≤ √n * ‖x‖ := by
  unfold enorm2
  rw [← Real.sqrt_sq (norm_nonneg x), ← Real.sqrt_mul (Nat.cast_nonneg n)]
  refine Real.sqrt_le_sqrt ?_
  have h : ∀ j ∈ (univ : Finset (Fin n)), Complex.normSq (x j) ≤ ‖x‖ ^ 2 := by
    intro j _
    rw [Complex.normSq_eq_norm_sq]
    exact pow_le_pow_left₀ (norm_nonneg _) (norm_le_pi_norm x j) 2
  refine (Finset.sum_le_sum h).trans_eq ?_
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]

/-- The chart (label `eq:chart` in the paper): `x = ‖x‖ a`, `α = 1/(1+H)`, `β = (1+H)/(1+H+‖x‖²)`, and the relation
between `E` and `Φ`. -/
theorem stab_chart {n : ℕ} {H : ℝ} (hH : -1 < H) {x : Fin n → ℂ} (hx : x ≠ 0) :
    ∃ (a : Fin n → ℂ) (β : ℝ), (∀ j, x j = (enorm2 x : ℂ) * a j) ∧ ∑ j, Complex.normSq (a j) = 1 ∧ 0 ≤ β ∧ β ≤ 1 ∧
      ∀ k, k ≤ n - 1 → E n H k x =
        ((enorm2 x ^ k * (1 + H + enorm2 x ^ 2) ^ (n - 1 - k) : ℝ) : ℂ) * sys (stabG (n - 1) (1 + H)⁻¹ β) k a := by
  have hρ := stab_enorm2_pos hx
  have hρ0 : (enorm2 x : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 hρ.ne'
  have hH1 : 0 < 1 + H := by linarith
  have hD : 0 < 1 + H + enorm2 x ^ 2 := by positivity
  have hxa : ∀ j, x j = (enorm2 x : ℂ) * ((enorm2 x : ℂ)⁻¹ * x j) := fun j => (mul_inv_cancel_left₀ hρ0 _).symm
  refine ⟨fun j => (enorm2 x : ℂ)⁻¹ * x j, (1 + H) / (1 + H + enorm2 x ^ 2), hxa, ?_, by positivity, ?_, ?_⟩
  · simp only [map_mul, map_inv₀, Complex.normSq_ofReal, ← Finset.mul_sum]
    rw [← stab_enorm2_sq, ← sq]
    exact inv_mul_cancel₀ (by positivity)
  · rw [div_le_one hD]
    linarith [sq_nonneg (enorm2 x)]
  · intro k hk
    have h1 := stab_E_eq (n := n) (H := H) (ρ := enorm2 x) (D := 1 + H + enorm2 x ^ 2) (α := (1 + H)⁻¹)
      (β := (1 + H) / (1 + H + enorm2 x ^ 2)) (by field_simp; ring) (by field_simp; ring) (by field_simp; ring)
      (fun j => (enorm2 x : ℂ)⁻¹ * x j) k
    simp only [← hxa] at h1
    have h2 : (((1 + H + enorm2 x ^ 2 : ℝ) : ℂ)) ^ k ≠ 0 := pow_ne_zero _ (Complex.ofReal_ne_zero.2 hD.ne')
    refine mul_left_cancel₀ h2 (h1.trans ?_)
    have h3 : (((1 + H + enorm2 x ^ 2 : ℝ) : ℂ)) ^ (n - 1) =
        ((1 + H + enorm2 x ^ 2 : ℝ) : ℂ) ^ k * ((1 + H + enorm2 x ^ 2 : ℝ) : ℂ) ^ (n - 1 - k) := by
      rw [← pow_add]
      congr 1
      omega
    rw [h3, Complex.ofReal_mul, Complex.ofReal_pow, Complex.ofReal_pow]
    ring

/-- **Theorem 1.3(ii).**  There is a constant `C`, which depends only on `n`, such that for all `H ≥ 0` and all `x ≠ 0` there is a
regular `n`-gon `y` whose distance from `x` is at most `C ‖x‖` times the normalised size of `(E_1, …, E_{n-1})`. -/
theorem stability {n : ℕ} (hn : 2 ≤ n) : ∃ C : ℝ, 0 < C ∧ ∀ H : ℝ, 0 ≤ H → ∀ x : Fin n → ℂ, x ≠ 0 →
    ∃ y : Fin n → ℂ, IsRegularPolygon y ∧ enorm2 (fun j => x j - y j) ≤ C * enorm2 x *
      √(∑ k ∈ Icc 1 (n - 1), Complex.normSq (E n H k x) /
        (enorm2 x ^ (2 * k) * (1 + H + enorm2 x ^ 2) ^ (2 * (n - 1 - k)))) := by
  obtain ⟨C, δ, hC, hδ, h⟩ := stab_uniform hn
  have hn0 : (0 : ℝ) < n := by exact_mod_cast (show 0 < n by omega)
  refine ⟨√n * C, mul_pos (Real.sqrt_pos.2 hn0) hC, fun H hH x hx => ?_⟩
  obtain ⟨a, β, hxa, ha1, hβ0, hβ1, hE⟩ := stab_chart (show -1 < H by linarith) hx
  have hα1 : (1 + H)⁻¹ < 1 + δ := lt_of_le_of_lt (inv_le_one_of_one_le₀ (by linarith)) (by linarith)
  obtain ⟨b, hb, hab⟩ := h a (1 + H)⁻¹ β ha1 (by positivity) hα1 hβ0 hβ1
  have hρ := stab_enorm2_pos hx
  refine ⟨fun j => (enorm2 x : ℂ) * b j, stab_regular_mul hb (Complex.ofReal_ne_zero.2 hρ.ne'), ?_⟩
  -- the terms of the sum are `|Φ_k|²`
  have hterm : ∀ k ∈ Icc 1 (n - 1), Complex.normSq (E n H k x) /
      (enorm2 x ^ (2 * k) * (1 + H + enorm2 x ^ 2) ^ (2 * (n - 1 - k))) =
      Complex.normSq (sys (stabG (n - 1) (1 + H)⁻¹ β) k a) := by
    intro k hk
    have hD : 0 < 1 + H + enorm2 x ^ 2 := by positivity
    rw [hE k (Finset.mem_Icc.1 hk).2, map_mul, Complex.normSq_ofReal]
    rw [div_eq_iff (by positivity)]
    ring
  rw [Finset.sum_congr rfl hterm]
  have hF : ‖stabF n (a, (1 + H)⁻¹, β)‖ ≤
      √(∑ k ∈ Icc 1 (n - 1), Complex.normSq (sys (stabG (n - 1) (1 + H)⁻¹ β) k a)) := by
    rw [pi_norm_le_iff_of_nonneg (Real.sqrt_nonneg _)]
    intro i
    refine Real.le_sqrt_of_sq_le ?_
    rw [← Complex.normSq_eq_norm_sq]
    exact Finset.single_le_sum (f := fun k => Complex.normSq (sys (stabG (n - 1) (1 + H)⁻¹ β) k a))
      (fun k _ => Complex.normSq_nonneg _) (Finset.mem_Icc.2 ⟨by omega, by have := i.2; omega⟩)
  have e1 : enorm2 (fun j => x j - (enorm2 x : ℂ) * b j) = enorm2 x * enorm2 (a - b) := by
    rw [← stab_enorm2_mul hρ.le]
    congr 1
    funext j
    rw [Pi.sub_apply, mul_sub, ← hxa]
  rw [e1]
  calc enorm2 x * enorm2 (a - b) ≤ enorm2 x * (√n * (C * ‖stabF n (a, (1 + H)⁻¹, β)‖)) :=
        mul_le_mul_of_nonneg_left ((stab_enorm2_le _).trans
          (mul_le_mul_of_nonneg_left hab (Real.sqrt_nonneg _))) hρ.le
    _ = √n * C * enorm2 x * ‖stabF n (a, (1 + H)⁻¹, β)‖ := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left hF (by positivity)

/-- **Theorem 1.3(iii).**  There is `η > 0`, which depends only on `n`, such that the theorem remains true for `H > -η`. -/
theorem exists_negative_shift {n : ℕ} (hn : 2 ≤ n) : ∃ η : ℝ, 0 < η ∧ ∀ H : ℝ, -η < H → ∀ x : Fin n → ℂ, x ≠ 0 →
    (ConstOnCircle n H x ↔ IsRegularPolygon x) := by
  obtain ⟨C, δ, hC, hδ, h⟩ := stab_uniform hn
  refine ⟨δ / (1 + δ), by positivity, fun H hH x hx => ⟨fun hc => ?_, fun hr => hr.constOnCircle H⟩⟩
  -- `1/(1+H) < 1 + δ`
  have h1 : (1 + δ)⁻¹ < 1 + H := by
    have e : (1 + δ)⁻¹ = 1 - δ / (1 + δ) := by
      field_simp
      ring
    linarith
  have hH1 : 0 < 1 + H := lt_trans (by positivity) h1
  have hα1 : (1 + H)⁻¹ < 1 + δ := inv_lt_of_inv_lt₀ (by positivity) h1
  obtain ⟨a, β, hxa, ha1, hβ0, hβ1, hE⟩ := stab_chart (show -1 < H by linarith) hx
  obtain ⟨b, hb, hab⟩ := h a (1 + H)⁻¹ β ha1 (by positivity) hα1 hβ0 hβ1
  have hρ := stab_enorm2_pos hx
  have hF : stabF n (a, (1 + H)⁻¹, β) = 0 := by
    rw [stabF_eq_zero_iff]
    intro k hk1 hk2
    have h2 := (constOnCircle_iff_E n H x).1 hc k hk1 hk2
    rw [hE k hk2] at h2
    exact (mul_eq_zero.1 h2).resolve_left (Complex.ofReal_ne_zero.2 (by positivity))
  rw [hF, norm_zero, mul_zero] at hab
  have hba : a = b := sub_eq_zero.1 (norm_le_zero_iff.1 hab)
  have h3 := stab_regular_mul hb (Complex.ofReal_ne_zero.2 hρ.ne')
  rw [← hba] at h3
  simpa only [← hxa] using h3

end NR
