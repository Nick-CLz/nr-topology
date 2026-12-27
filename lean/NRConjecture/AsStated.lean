module

public import NRConjecture.Cosine
public import NRConjecture.RealExponent
public import NRConjecture.StabilityNeg

@[expose] public section

/-!
# Auxiliary results in the literal form of the paper

The other files prove the auxiliary results in the form in which they are used.  Here they are restated with the definitions of the
paper, so that the comparison is easier.  The definitions in this file are not used in any other file.

* Theorem 1.2 with given functions as derivatives: `theorem_1_2`, `theorem_1_2_strict`;
* the cone `K_m` of Section 7.1 (`P`, `K`), formula (eq:cone) and the four parts of Lemma 7.5: `cone_iff`, `lemma_7_5_i_…`, …, `lemma_7_5_iv`;
* the functions `g_{m,k}` and `β_{m,k}` and Lemma 7.6: `g`, `g_coefficient`, `beta`, `lemma_7_6_ode`, `lemma_7_6_recursion`, `lemma_7_6_cone`;
* the functions `h_k` (formula (eq:hk)), Theorem 7.1 for all real `p ≥ n - 1`, and Remark 7.7: `h`, `theorem_7_1`, `remark_7_7`;
* the function `κ` (formula (eq:kappa)), Theorem 9.1, Lemma 9.3, Corollary 9.4, Proposition 9.7: `kappa`, `theorem_9_1`, `lemma_9_3`,
  `corollary_9_4`, `proposition_9_7`;
* the maps `Ψ` (formula (eq:Psi)) and Lemma 9.9: `Psi`, `lemma_9_9_zeros`, `lemma_9_9_kernel`.
-/

open Finset Filter Topology

namespace NR.AsStated

/-! ### Theorem 1.2 -/

theorem iteratedDeriv_eq {m : ℕ} (φ : ℝ → ℝ) (D : ℕ → ℝ → ℝ)
    (h0 : ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), D 0 y = φ y)
    (hD : ∀ j < m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), HasDerivAt (D j) (D (j + 1) y) y) :
    ∀ j ≤ m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), iteratedDeriv j φ y = D j y := by
  intro j
  induction j with
  | zero => intro _ y hy; rw [iteratedDeriv_zero, h0 y hy]
  | succ j ih =>
    intro hj y hy
    have h1 : iteratedDeriv j φ =ᶠ[𝓝 y] D j := by
      filter_upwards [isOpen_Ioo.mem_nhds hy] with z hz using ih (by omega) z hz
    rw [iteratedDeriv_succ, h1.deriv_eq, (hD j (by omega) y hy).deriv]

theorem differentiableAt_iteratedDeriv {m : ℕ} (φ : ℝ → ℝ) (D : ℕ → ℝ → ℝ)
    (h0 : ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), D 0 y = φ y)
    (hD : ∀ j < m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), HasDerivAt (D j) (D (j + 1) y) y) :
    ∀ j < m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), DifferentiableAt ℝ (iteratedDeriv j φ) y := by
  intro j hj y hy
  have h1 : iteratedDeriv j φ =ᶠ[𝓝 y] D j := by
    filter_upwards [isOpen_Ioo.mem_nhds hy] with z hz using iteratedDeriv_eq φ D h0 hD j hj.le z hz
  exact h1.differentiableAt_iff.2 (hD j hj y hy).differentiableAt

/-- **Theorem 1.2**: `φ` is continuous on `[0, m²]`, its derivatives `D 0 = φ, D 1, …, D m` on `(0, m²)` satisfy `(-1)^j D j ≥ 0`. -/
theorem theorem_1_2 {m : ℕ} (hm : 1 ≤ m) (φ : ℝ → ℝ) (D : ℕ → ℝ → ℝ) (hφ : ContinuousOn φ (Set.Icc 0 ((m : ℝ) ^ 2)))
    (h0 : ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), D 0 y = φ y)
    (hD : ∀ j < m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), HasDerivAt (D j) (D (j + 1) y) y)
    (hs : ∀ j ≤ m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), 0 ≤ (-1) ^ j * D j y) (θ : ℝ) :
    0 ≤ φ 0 + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * φ ((k : ℝ) ^ 2) * Real.cos (k * θ) := by
  refine cosine_sum_nonneg hm hφ (differentiableAt_iteratedDeriv φ D h0 hD) (fun j hj y hy => ?_) θ
  rw [iteratedDeriv_eq φ D h0 hD j hj y hy]
  exact hs j hj y hy

/-- **Theorem 1.2**, the strict inequality for `(-1)^m D m > 0`. -/
theorem theorem_1_2_strict {m : ℕ} (hm : 1 ≤ m) (φ : ℝ → ℝ) (D : ℕ → ℝ → ℝ)
    (hφ : ContinuousOn φ (Set.Icc 0 ((m : ℝ) ^ 2)))
    (h0 : ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), D 0 y = φ y)
    (hD : ∀ j < m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), HasDerivAt (D j) (D (j + 1) y) y)
    (hs : ∀ j ≤ m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), 0 ≤ (-1) ^ j * D j y)
    (hpos : ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), 0 < (-1) ^ m * D m y) (θ : ℝ) :
    0 < φ 0 + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * φ ((k : ℝ) ^ 2) * Real.cos (k * θ) := by
  refine cosine_sum_pos hm hφ (differentiableAt_iteratedDeriv φ D h0 hD) (fun j hj y hy => ?_) (fun y hy => ?_) θ
  · rw [iteratedDeriv_eq φ D h0 hD j hj y hy]; exact hs j hj y hy
  · rw [iteratedDeriv_eq φ D h0 hD m le_rfl y hy]; exact hpos y hy

/-! ### The cone `K_m` and Lemma 7.5 -/

/-- `P_{m,j}(k) = ∏_{i<j} ((m-i)² - k²)`. -/
noncomputable def P (m j k : ℕ) : ℝ := ∏ i ∈ range j, (((m : ℝ) - i) ^ 2 - (k : ℝ) ^ 2)

/-- The cone `K_m`: the functions `φ = ∑_{j=0}^m a_j P_{m,j}`, `a_j ≥ 0`, on `{0, …, m}`. -/
def K (m : ℕ) (φ : ℕ → ℝ) : Prop := ∃ a : ℕ → ℝ, (∀ j ≤ m, 0 ≤ a j) ∧ ∀ k ≤ m, φ k = ∑ j ∈ range (m + 1), a j * P m j k

theorem P_eq (m j k : ℕ) : P m j k = nodeProd m j k := rfl

/-- The recursive definition `Cone` that is used in the other files describes the same cone. -/
theorem K_iff (m : ℕ) (φ : ℕ → ℝ) : K m φ ↔ Cone m φ := by
  constructor
  · rintro ⟨a, ha, h⟩
    exact cone_of_newton ha fun k hk => by rw [h k hk]; exact Finset.sum_congr rfl fun j _ => by rw [P_eq]
  · intro h
    obtain ⟨a, ha, h2⟩ := h.exists_newton
    exact ⟨a, fun j _ => ha j, fun k hk => by rw [h2 k hk]; exact Finset.sum_congr rfl fun j _ => by rw [P_eq]⟩

/-- Formula (eq:cone). -/
theorem cone_iff {m : ℕ} (φ : ℕ → ℝ) : K (m + 1) φ ↔ ∃ (a : ℝ) (φ₁ : ℕ → ℝ), 0 ≤ a ∧ K m φ₁ ∧
    ∀ k ≤ m + 1, φ k = a + (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * φ₁ k := by
  simp only [K_iff]
  rfl

theorem lemma_7_5_i_const (m : ℕ) {a : ℝ} (ha : 0 ≤ a) : K m fun _ => a := (K_iff _ _).2 (Cone.const m ha)

theorem lemma_7_5_i_cone {m : ℕ} {φ χ : ℕ → ℝ} (h : K m φ) (h' : K m χ) {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) :
    K m fun k => a * φ k + b * χ k :=
  (K_iff _ _).2 ((((K_iff _ _).1 h).smul ha).add (((K_iff _ _).1 h').smul hb))

theorem lemma_7_5_i_closed {m : ℕ} {Φ : ℕ → ℕ → ℝ} {φ : ℕ → ℝ} (h : ∀ i, K m (Φ i))
    (hl : ∀ k ≤ m, Tendsto (fun i => Φ i k) atTop (𝓝 (φ k))) : K m φ :=
  (K_iff _ _).2 (rexp_cone_of_tendsto (Eventually.of_forall fun i => (K_iff _ _).1 (h i)) hl)

theorem lemma_7_5_i_restrict {m : ℕ} (hm : 1 ≤ m) {φ : ℕ → ℝ} (h : K m φ) : K (m - 1) φ := by
  obtain ⟨m, rfl⟩ : ∃ l, m = l + 1 := ⟨m - 1, by omega⟩
  exact (K_iff _ _).2 ((K_iff _ _).1 h).restrict

theorem lemma_7_5_ii {m : ℕ} {φ χ : ℕ → ℝ} (h : K m φ) (h' : K m χ) : K m fun k => φ k * χ k :=
  (K_iff _ _).2 (((K_iff _ _).1 h).mul ((K_iff _ _).1 h'))

theorem lemma_7_5_iii {m : ℕ} {φ : ℕ → ℝ} (h : K m φ) {A B : ℝ} (hB : 0 ≤ B) (hp : ∀ k ≤ m, 0 < A - B * φ k) :
    K m fun k => 1 / (A - B * φ k) :=
  (K_iff _ _).2 ((((K_iff _ _).1 h).inv_sub hB hp).congr fun _ _ => one_div _)

theorem lemma_7_5_iv {m : ℕ} {φ : ℕ → ℝ} (h : K m φ) (θ : ℝ) :
    0 ≤ φ 0 + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * φ k * Real.cos (k * θ) := by
  have hw : Complex.normSq (Complex.exp (θ * Complex.I)) = 1 := by
    rw [Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow]
  have h1 := ((K_iff _ _).1 h).sum_nonneg (wt m (Complex.exp (θ * Complex.I))) fun j hj => kernel_sum_nonneg m j hj hw
  rwa [stab_sum_wt] at h1

/-! ### The functions `g_{m,k}` and `β_{m,k}`, and Lemma 7.6 -/

/-- `g_{m,k}(C) = ∑_l γ_{k,l} C^{m-2l-k}`, `γ_{k,l} = m!/(l! (l+k)! (m-2l-k)!)`, `0 ≤ k ≤ m`. -/
noncomputable def g (m k : ℕ) (C : ℝ) : ℝ := ∑ l ∈ range ((m - k) / 2 + 1),
  (m.factorial : ℝ) / ((l.factorial : ℝ) * ((l + k).factorial : ℝ) * ((m - 2 * l - k).factorial : ℝ)) * C ^ (m - 2 * l - k)

/-- `β_{m,k}(C) = C g_{m,k}'(C)/g_{m,k}(C)`. -/
noncomputable def beta (m k : ℕ) (C : ℝ) : ℝ := C * deriv (g m k) C / g m k C

/-- The recursively defined functions `G` of the other files are the functions `g`. -/
theorem g_eq {m k : ℕ} (hk : k ≤ m) (C : ℝ) : g m k C = G m k C := by
  have h := coef_pow_mul_G (r := 1) one_ne_zero C m k
  simp only [one_pow, one_mul, div_one] at h
  rw [h, coef_eq_sum' hk]
  simp [g]

theorem g_fun_eq {m k : ℕ} (hk : k ≤ m) : g m k = fun C => G m k C := funext fun C => g_eq hk C

/-- `g_{m,k}(C)` is the coefficient of `w^k` and of `w^{-k}` in `(C + w + w⁻¹)^m`. -/
theorem g_coefficient (m : ℕ) (C : ℝ) {w : ℂ} (hw : w ≠ 0) :
    ((C : ℂ) + w + w⁻¹) ^ m = (g m 0 C : ℂ) + ∑ k ∈ Icc 1 m, (g m k C : ℂ) * (w ^ k + w⁻¹ ^ k) := by
  have h1 : ∑ k ∈ Icc 1 m, (g m k C : ℂ) * (w ^ k + w⁻¹ ^ k) = ∑ k ∈ Icc 1 m, (G m k C : ℂ) * (w ^ k + w⁻¹ ^ k) :=
    Finset.sum_congr rfl fun k hk => by rw [g_eq (Finset.mem_Icc.1 hk).2]
  have h2 : ∑ k ∈ Icc 1 m, (G m k C : ℂ) * (w ^ k + w⁻¹ ^ k) =
      ∑ k ∈ range m, (G m (k + 1) C : ℂ) * (w ^ (k + 1) + w⁻¹ ^ (k + 1)) := by
    refine Finset.sum_nbij' (fun k => k - 1) (fun k => k + 1) ?_ ?_ ?_ ?_ ?_
    · intro k hk; simp only [mem_Icc, mem_range] at *; omega
    · intro k hk; simp only [mem_Icc, mem_range] at *; omega
    · intro k hk; simp only [mem_Icc] at *; omega
    · intro k hk; simp only [mem_range] at *; omega
    · intro k hk; simp only [mem_Icc] at hk; rw [Nat.sub_add_cancel hk.1]
  rw [h1, h2, g_eq (Nat.zero_le m)]
  exact pow_expand w w⁻¹ (mul_inv_cancel₀ hw) C m m le_rfl

theorem deriv_G (m k : ℕ) : deriv (fun s => G m k s) = fun s => (m : ℝ) * G (m - 1) k s :=
  funext fun C => (hasDerivAt_G m k C).deriv

theorem beta_eq {m k : ℕ} (hk : k ≤ m) (C : ℝ) : beta m k C = bet m k C := by
  rw [beta, bet, g_fun_eq hk, deriv_G]

/-- **Lemma 7.6**, the differential equation (eq:odeC). -/
theorem lemma_7_6_ode {m k : ℕ} (hk : k ≤ m) (C : ℝ) :
    (C ^ 2 - 4) * deriv (deriv (g m k)) C + (1 - 2 * m) * C * deriv (g m k) C + ((m : ℝ) ^ 2 - (k : ℝ) ^ 2) * g m k C = 0 := by
  rw [g_fun_eq hk]
  have h2 : deriv (deriv (fun s => G m k s)) C = (m : ℝ) * (((m - 1 : ℕ) : ℝ) * G (m - 1 - 1) k C) := by
    rw [deriv_G]
    exact ((hasDerivAt_G (m - 1) k C).const_mul (m : ℝ)).deriv
  rw [h2, deriv_G]
  rcases m with _ | _ | m
  · obtain rfl : k = 0 := by omega
    simp [G]
  · rcases k with _ | _ | k
    · simp [G]
      ring
    · simp [G]
    · omega
  · have h := G_three_term C (m + 1) k
    simp only [Nat.add_sub_cancel] at h ⊢
    push_cast at h ⊢
    linear_combination h

/-- **Lemma 7.6**, the recursion (eq:recursion); its denominator is positive. -/
theorem lemma_7_6_recursion {m k : ℕ} (hk : k ≤ m) {C : ℝ} (hC : 0 < C) :
    0 < 2 * (m : ℝ) + 1 - (1 - 4 / C ^ 2) * beta m k C ∧
    beta (m + 1) k C = (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) / (2 * (m : ℝ) + 1 - (1 - 4 / C ^ 2) * beta m k C) := by
  have h1 := bet_succ_mul hk hC
  have h2 := bet_factor_pos hk hC
  have hC2 : 0 < C ^ 2 := by positivity
  have e : 2 * (m : ℝ) + 1 - (1 - 4 / C ^ 2) * bet m k C =
      ((2 * (m : ℝ) + 1) * C ^ 2 - (C ^ 2 - 4) * bet m k C) / C ^ 2 := by
    field_simp
  rw [beta_eq hk, beta_eq (hk.trans (Nat.le_succ m)), e]
  refine ⟨div_pos h2 hC2, ?_⟩
  rw [div_div_eq_mul_div, eq_div_iff h2.ne', h1]
  ring

theorem lemma_7_6_top (m : ℕ) (C : ℝ) : beta m m C = 0 := by rw [beta_eq le_rfl, bet_top]

/-- **Lemma 7.6**, the last statement: `k ↦ β_{m,k}(C)` belongs to `K_m` for `C ≥ 2`. -/
theorem lemma_7_6_cone {C : ℝ} (hC : 2 ≤ C) (m : ℕ) : K m fun k => beta m k C := by
  refine (K_iff _ _).2 (((cone_logDeriv hC m).smul (a := C) (by linarith)).congr fun k hk => ?_)
  show beta m k C = _
  rw [beta_eq hk, bet, mul_div_assoc]

/-! ### Theorem 7.1 and Remark 7.7 -/

/-- The functions `h_k` of the paper, formula (eq:hk). -/
noncomputable def h (p : ℝ) (k : ℕ) (y : ℝ) : ℝ :=
  (-1) ^ k / (2 * Real.pi) * ∫ ψ in (0 : ℝ)..(2 * Real.pi), (2 * Real.cosh y - 2 * Real.cos ψ) ^ p * Real.cos (k * ψ)

theorem two_le_two_cosh (y : ℝ) : 2 ≤ 2 * Real.cosh y := by
  rw [Real.cosh_eq]; linarith [Real.add_one_le_exp y, Real.add_one_le_exp (-y)]

/-- `h_k(y) = g_{p,k}(2 cosh y)/(2π)` with the integrals `rexpG` of `RealExponent.lean`. -/
theorem h_eq {p : ℝ} (hp : 0 ≤ p) (k : ℕ) (y : ℝ) : h p k y = rexpG p k (2 * Real.cosh y) / (2 * Real.pi) := by
  have hc : Continuous fun ψ : ℝ => (((2 * Real.cosh y - 2 * Real.cos ψ) ^ p * Real.cos (k * ψ) : ℝ) : ℂ) := by
    refine Complex.continuous_ofReal.comp (((continuous_const.sub (continuous_const.mul Real.continuous_cos)).rpow_const
      fun _ => Or.inr hp).mul (Real.continuous_cos.comp (continuous_const.mul continuous_id)))
  have hper : ∀ t : ℝ, (((2 * Real.cosh y - 2 * Real.cos (t + 2 * Real.pi)) ^ p * Real.cos (k * (t + 2 * Real.pi)) : ℝ) : ℂ) =
      (((2 * Real.cosh y - 2 * Real.cos t) ^ p * Real.cos (k * t) : ℝ) : ℂ) := by
    intro t
    rw [Real.cos_add_two_pi, mul_add, Real.cos_add_nat_mul_two_pi]
  have h1 := rexp_shift hc hper Real.pi
  rw [intervalIntegral.integral_ofReal, intervalIntegral.integral_ofReal, Complex.ofReal_inj] at h1
  have h2 : ∀ t : ℝ, (2 * Real.cosh y - 2 * Real.cos (t - Real.pi)) ^ p * Real.cos (k * (t - Real.pi)) =
      (-1) ^ k * ((2 * Real.cosh y + 2 * Real.cos t) ^ p * Real.cos (k * t)) := by
    intro t
    rw [Real.cos_sub_pi, mul_sub, Real.cos_sub_nat_mul_pi, mul_neg, sub_neg_eq_add]
    ring
  simp only [h2] at h1
  rw [intervalIntegral.integral_const_mul] at h1
  have h3 : ((-1 : ℝ) ^ k) * (-1) ^ k = 1 := by rw [← mul_pow]; norm_num
  rw [h, ← h1, rexpG, div_mul_eq_mul_div, ← mul_assoc, h3, one_mul]

theorem cone_cosh_sub_one {m : ℕ} {L : ℕ → ℝ} (h : Cone m L) : Cone m (fun k => Real.cosh (L k) - 1) := by
  refine rexp_cone_of_tendsto (l := atTop)
    (Φ := fun N k => ∑ i ∈ range N, L k ^ (2 * (i + 1)) / ((2 * (i + 1)).factorial : ℝ))
    (Eventually.of_forall fun N => ?_) fun k _ => ?_
  · induction N with
    | zero => exact (Cone.const m le_rfl).congr fun k _ => by simp
    | succ N ih =>
      refine (ih.add ((h.pow (2 * (N + 1))).smul (a := ((2 * (N + 1)).factorial : ℝ)⁻¹) (by positivity))).congr fun k _ => ?_
      rw [Finset.sum_range_succ, div_eq_inv_mul]
  · have h1 := (hasSum_nat_add_iff' 1).2 (Real.hasSum_cosh (L k))
    simpa using h1.tendsto_sum_nat

/-- The kernel minus the Fejér kernel, in the variables `C = 2 cosh y₁`, `D = 2 cosh y₂`. -/
theorem kernel_sub_fejer_nonneg {p : ℝ} (hp : 1 ≤ p) {m : ℕ} (hm : (m : ℝ) ≤ p) {C D : ℝ} (hC : 2 ≤ C) (hD : 2 ≤ D) {w : ℂ}
    (hw : Complex.normSq w = 1) :
    0 ≤ ∑ k ∈ range (m + 1), wt m w k * (Real.cosh (Real.log (rexpG p k C) - Real.log (rexpG p k D)) - 1) := by
  have h1 : ∀ C D : ℝ, 2 < D → D ≤ C →
      0 ≤ ∑ k ∈ range (m + 1), wt m w k * (Real.cosh (Real.log (rexpG p k C) - Real.log (rexpG p k D)) - 1) :=
    fun C D hD hDC => (cone_cosh_sub_one (rexp_cone_log_of_cone hm (rexp_cone hp m hm) hD hDC)).sum_nonneg (wt m w)
      fun j hj => kernel_sum_nonneg m j hj hw
  have h2 : ∀ C D : ℝ, 2 < C → 2 < D →
      0 ≤ ∑ k ∈ range (m + 1), wt m w k * (Real.cosh (Real.log (rexpG p k C) - Real.log (rexpG p k D)) - 1) := by
    intro C D hC hD
    rcases le_total D C with h | h
    · exact h1 C D hD h
    · refine (h1 D C hC h).trans_eq (Finset.sum_congr rfl fun k _ => ?_)
      rw [← Real.cosh_neg, neg_sub]
  have h3 : ∀ k ∈ range (m + 1), ∀ C : ℝ, 2 ≤ C →
      Tendsto (fun ε : ℝ => Real.log (rexpG p k (C + ε))) (𝓝[>] 0) (𝓝 (Real.log (rexpG p k C))) := by
    intro k hk C hC
    have hk' : (k : ℝ) ≤ m := Nat.cast_le.2 (by have := Finset.mem_range.1 hk; omega)
    have h4 : ContinuousAt (fun ε : ℝ => Real.log (rexpG p k (C + ε))) 0 := by
      refine ContinuousAt.log ((rexp_continuous_C (by linarith) k).comp (continuous_const.add continuous_id)).continuousAt ?_
      show rexpG p k (C + 0) ≠ 0
      rw [add_zero]
      exact (rexp_pos hp (by linarith) hC).ne'
    have h5 := h4.tendsto
    rw [add_zero] at h5
    exact h5.mono_left nhdsWithin_le_nhds
  refine ge_of_tendsto (tendsto_finsetSum (range (m + 1)) fun k hk =>
    (((Real.continuous_cosh.tendsto _).comp ((h3 k hk C hC).sub (h3 k hk D hD))).sub_const 1).const_mul (wt m w k)) ?_
  filter_upwards [self_mem_nhdsWithin] with ε hε
  have hε' : 0 < ε := hε
  exact h2 (C + ε) (D + ε) (by linarith) (by linarith)

/-- **Theorem 7.1**: for `n ≥ 2`, real `p ≥ n - 1` and all real `y₁`, `y₂`, `θ` the pair kernel is at least the Fejér kernel `F_n(θ)`. -/
theorem theorem_7_1 {n : ℕ} (hn : 2 ≤ n) {p : ℝ} (hp : (n : ℝ) - 1 ≤ p) (y₁ y₂ : ℝ) (θ : ℝ) :
    fejer n θ ≤ Real.cosh (Real.log (h p 0 y₁ / h p 0 y₂)) +
      2 * ∑ k ∈ Icc 1 (n - 1), (1 - (k : ℝ) / n) * Real.cosh (Real.log (h p k y₁ / h p k y₂)) * Real.cos (k * θ) := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have hm1 : (1 : ℝ) ≤ m := by exact_mod_cast (by omega : 1 ≤ m)
  have hm : (m : ℝ) ≤ p := by push_cast at hp; linarith
  have hp1 : 1 ≤ p := hm1.trans hm
  have hw : Complex.normSq (Complex.exp (θ * Complex.I)) = 1 := by
    rw [Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow]
  have h1 := kernel_sub_fejer_nonneg hp1 hm (two_le_two_cosh y₁) (two_le_two_cosh y₂) hw
  have hL : ∀ k ≤ m, Real.log (h p k y₁ / h p k y₂) =
      Real.log (rexpG p k (2 * Real.cosh y₁)) - Real.log (rexpG p k (2 * Real.cosh y₂)) := by
    intro k hk
    have hk' : (k : ℝ) - 1 < p := by
      have : (k : ℝ) ≤ m := Nat.cast_le.2 hk
      linarith
    have a1 := rexp_pos hp1 hk' (two_le_two_cosh y₁)
    have a2 := rexp_pos hp1 hk' (two_le_two_cosh y₂)
    rw [h_eq (by linarith), h_eq (by linarith), div_div_div_cancel_right₀ (by positivity), Real.log_div a1.ne' a2.ne']
  rw [stab_sum_wt m θ (fun k => Real.cosh (Real.log (rexpG p k (2 * Real.cosh y₁)) -
    Real.log (rexpG p k (2 * Real.cosh y₂))) - 1)] at h1
  have h2 : ∀ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * (Real.cosh (Real.log (rexpG p k (2 * Real.cosh y₁)) -
      Real.log (rexpG p k (2 * Real.cosh y₂))) - 1) * Real.cos (k * θ) =
      (1 - (k : ℝ) / ((m + 1 : ℕ) : ℝ)) * Real.cosh (Real.log (h p k y₁ / h p k y₂)) * Real.cos (k * θ) -
        (1 - (k : ℝ) / ((m + 1 : ℕ) : ℝ)) * Real.cos (k * θ) := by
    intro k hk
    rw [hL k (Finset.mem_Icc.1 hk).2]
    push_cast
    ring
  rw [Finset.sum_congr rfl h2, Finset.sum_sub_distrib, ← hL 0 (Nat.zero_le _)] at h1
  rw [fejer, Nat.add_sub_cancel]
  linarith

/-- **Remark 7.7**: `k ↦ b(y; k²) = (d/dy) log h_k(y)` belongs to `K_m` for `y > 0` and real `p ≥ m`, `p ≥ 1`. -/
theorem remark_7_7 {p : ℝ} (hp : 1 ≤ p) {m : ℕ} (hm : (m : ℝ) ≤ p) {y : ℝ} (hy : 0 < y) :
    K m fun k => deriv (fun t => Real.log (h p k t)) y := by
  have hC : 2 < 2 * Real.cosh y := by
    rw [Real.cosh_eq]; linarith [Real.add_one_lt_exp hy.ne', Real.add_one_lt_exp (neg_ne_zero.2 hy.ne')]
  have hs : 0 < Real.sinh y := by
    rw [Real.sinh_eq]; linarith [Real.exp_lt_exp.2 (show -y < y by linarith)]
  refine (K_iff _ _).2 (((rexp_cone hp m hm _ hC).smul (a := 2 * Real.sinh y) (by linarith)).congr fun k hk => ?_)
  have hk' : (k : ℝ) - 1 < p := by
    have : (k : ℝ) ≤ m := Nat.cast_le.2 hk
    linarith
  have h0 := rexp_pos hp hk' hC.le
  have h1 : HasDerivAt (fun t : ℝ => 2 * Real.cosh t) (2 * Real.sinh y) y := by
    have e1 : (fun t : ℝ => 2 * Real.cosh t) = fun t => Real.exp t + Real.exp (-t) := by
      funext t; rw [Real.cosh_eq]; ring
    have e2 : 2 * Real.sinh y = Real.exp y + Real.exp (-y) * -1 := by rw [Real.sinh_eq]; ring
    rw [e1, e2]
    exact (Real.hasDerivAt_exp y).add ((hasDerivAt_neg y).exp)
  have h3 : HasDerivAt (fun t : ℝ => rexpG p k (2 * Real.cosh t)) (p * rexpG (p - 1) k (2 * Real.cosh y) * (2 * Real.sinh y)) y := by
    have h4 : HasDerivAt (fun C => rexpG p k C) (p * rexpG (p - 1) k (2 * Real.cosh y)) ((fun t : ℝ => 2 * Real.cosh t) y) :=
      rexp_hasDerivAt p k hC
    exact HasDerivAt.comp (h₂ := fun C => rexpG p k C) (h := fun t : ℝ => 2 * Real.cosh t) y h4 h1
  have e : (fun t => Real.log (h p k t)) = fun t => Real.log (rexpG p k (2 * Real.cosh t) / (2 * Real.pi)) := by
    funext t
    rw [h_eq (by linarith)]
  have h2 := (h3.div_const (2 * Real.pi)).log (div_pos h0 (by positivity)).ne'
  show deriv (fun t => Real.log (h p k t)) y = _
  rw [e]
  refine h2.deriv.trans ?_
  show p * rexpG (p - 1) k (2 * Real.cosh y) * (2 * Real.sinh y) / (2 * Real.pi) / (rexpG p k (2 * Real.cosh y) / (2 * Real.pi)) =
    2 * Real.sinh y * (p * rexpG (p - 1) k (2 * Real.cosh y) / rexpG p k (2 * Real.cosh y))
  rw [div_div_div_cancel_right₀ (by positivity)]
  ring

/-! ### Section 9: Theorem 9.1, Lemma 9.3, Corollary 9.4 and Proposition 9.7 -/

/-- **Theorem 9.1** for `n = m + 1 ≥ 9`: with `τ = log (C₁/C₂)` and `L_k = log (g_k(C₁)/g_k(C₂))` the kernel is positive. -/
theorem theorem_9_1 {m : ℕ} (hm : 8 ≤ m) {C₁ C₂ : ℝ} (h2 : 0 < C₂) (h1 : C₂ < C₁) (θ : ℝ) :
    0 < Real.cosh (m * Real.log (C₁ / C₂)) + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) *
      Real.cosh (Real.log (g m k C₁ / g m k C₂)) * Real.cos (k * θ) := by
  refine (kernel_pos hm h2 h1 θ).trans_eq ?_
  congr 2
  refine Finset.sum_congr rfl fun k hk => ?_
  have hk' := (Finset.mem_Icc.1 hk).2
  rw [g_eq hk', g_eq hk', Real.log_div (G_pos (h2.trans h1) m k hk').ne' (G_pos h2 m k hk').ne']

/-- `κ(C; x) = (m² - x²)/(m + W(C; x))`, `W(C; x) = √(x² + (4/C²)(m² - x²))`, formula (eq:kappa). -/
noncomputable def kappa (m : ℕ) (C x : ℝ) : ℝ := (m ^ 2 - x ^ 2) / (m + √(x ^ 2 + 4 / C ^ 2 * (m ^ 2 - x ^ 2)))

theorem kappa_eq {m : ℕ} {C x : ℝ} (hC : 0 < C) : kappa m C x = kap m C x := by
  have h1 : zz m C x = C * √(x ^ 2 + 4 / C ^ 2 * (m ^ 2 - x ^ 2)) := by
    rw [zz, show 4 * ((m : ℝ) ^ 2 - x ^ 2) + C ^ 2 * x ^ 2 = C ^ 2 * (x ^ 2 + 4 / C ^ 2 * (m ^ 2 - x ^ 2)) by field_simp; ring,
      Real.sqrt_mul (sq_nonneg C), Real.sqrt_sq hC.le]
  rw [kappa, kap, h1, mul_comm (m : ℝ) C, ← mul_add, mul_div_mul_left _ _ hC.ne']

/-- **Lemma 9.3.** -/
theorem lemma_9_3 {m k : ℕ} (hm : 2 ≤ m) (hk : k ≤ m) :
    (∀ C : ℝ, 0 < C → C ≤ 2 → |beta m k C - kappa m C k| ≤ 2 / (C + 2)) ∧
    ∀ C : ℝ, 2 ≤ C → C ≤ 4 → kappa m C k ≤ beta m k C ∧ beta m k C ≤ (1 + 1 / (2 * (m : ℝ) - 3)) * kappa m C k := by
  refine ⟨fun C hC hC2 => ?_, fun C hC hC4 => ?_⟩
  · rw [kappa_eq hC, beta_eq hk]
    exact bet_sub_kap_le hk hC hC2
  · rw [kappa_eq (by linarith), beta_eq hk, mul_comm]
    exact bet_of_two_le hm hk hC hC4

/-- `∫_{C₂}^{C₁} 2/(C+2) dC/C` in terms of logarithms. -/
theorem integral_error {C₁ C₂ : ℝ} (h2 : 0 < C₂) (h1 : C₂ ≤ C₁) : ∫ C in C₂..C₁, 2 / (C + 2) / C =
    (Real.log C₁ - Real.log (C₁ + 2)) - (Real.log C₂ - Real.log (C₂ + 2)) := by
  have hpos : ∀ C ∈ Set.uIcc C₂ C₁, 0 < C := fun C hC => by
    rw [Set.uIcc_of_le h1] at hC
    exact h2.trans_le hC.1
  refine intervalIntegral.integral_eq_sub_of_hasDerivAt (f := fun C => Real.log C - Real.log (C + 2)) (fun C hC => ?_) ?_
  · have h3 := hpos C hC
    have h4 : HasDerivAt (fun C : ℝ => Real.log (C + 2)) (1 / (C + 2)) C := ((hasDerivAt_id C).add_const 2).log (by simp only [id]; linarith)
    refine ((Real.hasDerivAt_log h3.ne').sub h4).congr_deriv ?_
    field_simp
    ring
  · refine ContinuousOn.intervalIntegrable fun C hC => ?_
    have h3 := hpos C hC
    exact ((continuousAt_const.div (continuousAt_id.add continuousAt_const) (show C + 2 ≠ 0 by linarith)).div continuousAt_id
      h3.ne').continuousWithinAt

/-- **Corollary 9.4**, with `K_k = ∫ κ_k(C) dC/C` and `E = ∫ 2/(C+2) dC/C` over `[C₂, C₁]`. -/
theorem corollary_9_4 {m : ℕ} (hm : 6 ≤ m) {C₁ C₂ : ℝ} (h0 : 0 < C₂) (h2 : C₂ < 2) (h1 : C₂ < C₁) (h4 : C₁ ≤ 4) :
    (∫ C in C₂..C₁, kappa m C 0 / C) + m * (∫ C in C₂..C₁, 2 / (C + 2) / C) = m * Real.log (C₁ / C₂) ∧
    ∀ k ≤ m, 0 ≤ (∫ C in C₂..C₁, kappa m C k / C) ∧
      (∫ C in C₂..C₁, kappa m C k / C) ≤ (∫ C in C₂..C₁, kappa m C 0 / C) ∧
      |Real.log (g m k C₁ / g m k C₂) - ∫ C in C₂..C₁, kappa m C k / C| ≤ ∫ C in C₂..C₁, 2 / (C + 2) / C := by
  have hC1 : 0 < C₁ := h0.trans h1
  have hK : ∀ x : ℝ, ∫ C in C₂..C₁, kappa m C x / C = ∫ C in C₂..C₁, kap m C x / C := by
    intro x
    refine intervalIntegral.integral_congr fun C hC => ?_
    rw [Set.uIcc_of_le h1.le] at hC
    show kappa m C x / C = kap m C x / C
    rw [kappa_eq (h0.trans_le hC.1)]
  have hK0 : ∫ C in C₂..C₁, kap m C 0 / C = kk m C₂ (0 : ℕ) C₁ := by rw [kk, Nat.cast_zero]
  have hm0 : 0 < m := by omega
  refine ⟨?_, fun k hk => ⟨?_, ?_, ?_⟩⟩
  · rw [hK, hK0, kneg_kk_zero hm0 h0 h1.le, integral_error h0 h1.le, Real.log_div hC1.ne' h0.ne']
    ring
  · rw [hK]
    exact kneg_kk_nonneg hm0 hk h0 h1.le
  · rw [hK, hK, hK0]
    exact kneg_kk_le_zero hm0 hk h0 h1.le
  · rw [hK, integral_error h0 h1.le, g_eq hk, g_eq hk, Real.log_div (G_pos hC1 m k hk).ne' (G_pos h0 m k hk).ne']
    exact kneg_abs_le hm hk h0 h2 h1.le h4

/-- **Proposition 9.7**: at least two factors `κ(ζ_j; ·)` with `0 < ζ_j ≤ 4`, `m ≥ 8`. -/
theorem proposition_9_7 {m : ℕ} (hm : 8 ≤ m) {J : ℕ} (hJ : 2 ≤ J) (ζ : Fin J → ℝ) (hζ : ∀ j, 0 < ζ j ∧ ζ j ≤ 4) (θ : ℝ) :
    0 ≤ (∏ j, kappa m (ζ j) 0) +
      2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * (∏ j, kappa m (ζ j) k) * Real.cos (k * θ) := by
  have h1 := fsum_prod_nonneg hm (l := List.ofFn ζ) (by rwa [List.length_ofFn])
    (fun C hC => by obtain ⟨j, rfl⟩ := (List.mem_ofFn' ζ C).1 hC; exact hζ j) θ
  have h2 : ∀ x : ℝ, ((List.ofFn ζ).map fun C => kap m C x).prod = ∏ j, kappa m (ζ j) x := by
    intro x
    rw [List.map_ofFn, List.prod_ofFn]
    exact Finset.prod_congr rfl fun j _ => (kappa_eq (hζ j).1).symm
  simp only [fsum, h2, Nat.cast_zero] at h1
  exact h1

/-! ### Lemma 9.9 -/

/-- The maps `Ψ_k(a; β, s)`, formula (eq:Psi), `m = n - 1`. -/
noncomputable def Psi {n : ℕ} (β s : ℝ) (k : ℕ) (a : Fin n → ℂ) : ℂ :=
  ∑ j, a j ^ k * ((∑ l ∈ range ((n - 1 - k) / 2 + 1),
    ((n - 1).factorial : ℝ) / ((l.factorial : ℝ) * ((l + k).factorial : ℝ) * ((n - 1 - 2 * l - k).factorial : ℝ)) *
      s ^ l * (1 - s) ^ ((n - 1 - k) / 2 - l) * ‖a j‖ ^ (2 * l) * (β + (1 - β) * ‖a j‖ ^ 2) ^ (n - 1 - 2 * l - k) : ℝ) : ℂ)

theorem Psi_eq {n : ℕ} (β s : ℝ) (k : ℕ) (a : Fin n → ℂ) : Psi β s k a = sys (stabnegG (n - 1) β s) k a := by
  refine Finset.sum_congr rfl fun j _ => ?_
  congr 2
  refine Finset.sum_congr rfl fun l _ => ?_
  rw [stabnegC, Complex.normSq_eq_norm_sq, pow_mul]
  ring

/-- **Lemma 9.9**, the zeros: for `0 ≤ β, s ≤ 1` the zeros `a ≠ 0` of `Ψ(·; β, s)` are exactly the regular `n`-gons. -/
theorem lemma_9_9_zeros {n : ℕ} (hn : 2 ≤ n) {β s : ℝ} (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1) (hs0 : 0 ≤ s) (hs1 : s ≤ 1)
    {a : Fin n → ℂ} (ha : a ≠ 0) : (∀ k, 1 ≤ k → k ≤ n - 1 → Psi β s k a = 0) ↔ IsRegularPolygon a := by
  simp only [Psi_eq]
  exact ⟨stabneg_regular_of_zero hn hβ0 hβ1 hs0 hs1 ha, fun h k hk1 hk2 => stab_sys_regular h _ hk1 hk2⟩

/-- **Lemma 9.9**, the kernel: at a regular `n`-gon `a` the real derivative of `(Ψ_1, …, Ψ_{n-1})` has the kernel `ℂ a`. -/
theorem lemma_9_9_kernel {n : ℕ} (hn : 2 ≤ n) {β s : ℝ} (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1) (hs0 : 0 ≤ s) (hs1 : s ≤ 1)
    {a : Fin n → ℂ} (ha : IsRegularPolygon a) : ∃ L : (Fin n → ℂ) →L[ℝ] (Fin (n - 1) → ℂ),
      HasFDerivAt (fun a (i : Fin (n - 1)) => Psi β s (i + 1) a) L a ∧ ∀ v, L v = 0 ↔ ∃ c : ℂ, v = fun j => c * a j := by
  obtain ⟨-, L, hL, hker, -⟩ := nondegenerate hn (g := stabnegG (n - 1) β s)
    (g' := fun k y => (stabnegP (n - 1) β s k).derivative.eval y)
    (fun k _ _ y hy => (stabneg_G_deriv _ hβ0 hβ1 hs0 hs1 k hy).1)
    (fun k _ _ y hy => stabneg_G_pos _ hβ0 hβ1 hs0 hs1 k hy)
    (fun k _ _ y hy => (stabneg_G_deriv _ hβ0 hβ1 hs0 hs1 k hy).2) ha
  have e : (fun (a : Fin n → ℂ) (i : Fin (n - 1)) => Psi β s (i + 1) a) = sysMap (stabnegG (n - 1) β s) := by
    funext a i
    rw [Psi_eq, sysMap]
  rw [e]
  exact ⟨L, hL, hker⟩

end NR.AsStated
