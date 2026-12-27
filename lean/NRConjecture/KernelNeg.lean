module

public import NRConjecture.Approx
public import NRConjecture.Bet
public import NRConjecture.Product
public import NRConjecture.Slack
public import NRConjecture.PairTest
public import NRConjecture.Criterion

@[expose] public section

/-!
# The pair kernel for all `C > D > 0` (`m ≥ 8`)

For `g_k(C) = G m k C`, `L_k = log g_k(C) - log g_k(D)` and `c_k = 1 - k/(m+1)` we prove
`cosh (m log (C/D)) + 2 ∑_{k=1}^m c_k cosh(L_k) cos(k θ) > 0` for all real `θ`, all `m ≥ 8` and all `C > D > 0` (theorem `kernel_pos`).
For `D ≥ 2` this is the paired Fejér test of `PairTest.lean` (the sequence `L_k` lies in the cone).  For `D < 2`, `C ≥ 4` the first term
is larger than the sum of the absolute values of all other terms.  For `D < 2`, `C ≤ 4` we compare `L_k` with `K_k = ∫_D^C κ_k(t) dt/t`:

* `∑ c_k (∏ κ_k(C_i)) K_k^r cos(k θ)` (with the usual constant term) is nonnegative if there are at least two factors: for `r = 0` this is
  `fsum_prod_nonneg`, and the derivative with respect to `C` replaces one factor `K_k` by `κ_k(C)/C` (`kneg_mul_pow_nonneg`);
* hence the sum with the coefficients `cosh K_k` is nonnegative (`kneg_cosh_nonneg`);
* `K_0 = m log ((C+2)/(D+2))`, and with `E = log (C/(C+2)) - log (D/(D+2))` we have `K_0 + m E = m log (C/D)`, `0 ≤ K_k ≤ K_0` and
  `|L_k - K_k| ≤ E` (`kneg_kk_zero`, `kneg_kk_le_zero`, `kneg_abs_le`); so the errors are smaller than `cosh (m log (C/D)) - cosh K_0`
  (`slack_sum` in `Slack.lean`).
-/

open Finset

namespace NR

/-! ### Sums of the Fejér type and comparison of increments -/

theorem kneg_fsum_congr {m : ℕ} {φ χ : ℕ → ℝ} (h : ∀ k ≤ m, φ k = χ k) (θ : ℝ) : fsum m φ θ = fsum m χ θ := by
  unfold fsum
  rw [h 0 (Nat.zero_le m)]
  congr 2
  exact Finset.sum_congr rfl fun k hk => by rw [h k (Finset.mem_Icc.1 hk).2]

theorem kneg_fsum_mul (m : ℕ) (c : ℝ) (φ : ℕ → ℝ) (θ : ℝ) : fsum m (fun k => c * φ k) θ = c * fsum m φ θ := by
  have h : ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * (c * φ k) * Real.cos (k * θ) =
      c * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * φ k * Real.cos (k * θ) := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun k _ => by ring
  unfold fsum
  rw [h]
  ring

theorem kneg_hasDerivAt_fsum {m : ℕ} {f : ℝ → ℕ → ℝ} {f' : ℕ → ℝ} {t : ℝ}
    (h : ∀ k ≤ m, HasDerivAt (fun s => f s k) (f' k) t) (θ : ℝ) :
    HasDerivAt (fun s => fsum m (f s) θ) (fsum m f' θ) t := by
  unfold fsum
  refine (h 0 (Nat.zero_le m)).add (HasDerivAt.const_mul 2 (HasDerivAt.fun_sum fun k hk => ?_))
  exact ((h k (Finset.mem_Icc.1 hk).2).const_mul _).mul_const _

/-- Comparison of increments by comparison of the derivatives. -/
theorem kneg_incr_le {a b : ℝ} (hab : a ≤ b) {f g f' g' : ℝ → ℝ} (hf : ∀ t ∈ Set.Icc a b, HasDerivAt f (f' t) t)
    (hg : ∀ t ∈ Set.Icc a b, HasDerivAt g (g' t) t) (h : ∀ t ∈ Set.Icc a b, f' t ≤ g' t) :
    f b - f a ≤ g b - g a := by
  rcases hab.eq_or_lt with h0 | h0
  · rw [h0, sub_self, sub_self]
  · obtain ⟨t, ht, hs⟩ := exists_hasDerivAt_eq_slope (fun t => g t - f t) (fun t => g' t - f' t) h0
      (fun t ht => ((hg t ht).sub (hf t ht)).continuousAt.continuousWithinAt)
      (fun t ht => (hg t (Set.Ioo_subset_Icc_self ht)).sub (hf t (Set.Ioo_subset_Icc_self ht)))
    have h1 := h t (Set.Ioo_subset_Icc_self ht)
    have h2 : 0 < b - a := sub_pos.2 h0
    rw [eq_div_iff h2.ne'] at hs
    have h3 := mul_nonneg (sub_nonneg.2 h1) h2.le
    linarith

/-! ### The power step -/

/-- **Power step.**  Products of at least two factors, each of them `κ(C)` for some `C ∈ (0, 4]` or `K = ∫_D^C κ(t) dt/t`,
have a nonnegative sum. -/
theorem kneg_mul_pow_nonneg {m : ℕ} (hm : 8 ≤ m) {D : ℝ} (hD : 0 < D) (θ : ℝ) (r : ℕ) :
    ∀ {l : List ℝ}, (∀ C ∈ l, 0 < C ∧ C ≤ 4) → 2 ≤ l.length + r → ∀ {C : ℝ}, D ≤ C → C ≤ 4 →
    0 ≤ fsum m (fun k => (l.map fun C => kap m C k).prod * kk m D k C ^ r) θ := by
  induction r with
  | zero =>
    intro l hl h2 C hDC hC
    simp only [pow_zero, mul_one]
    exact fsum_prod_nonneg hm (by omega) hl θ
  | succ r ih =>
    intro l hl h2 C hDC hC
    have h1 : ∀ t ∈ Set.Icc D C,
        HasDerivAt (fun s => fsum m (fun k => (l.map fun C => kap m C k).prod * kk m D k s ^ (r + 1)) θ)
          (((r : ℝ) + 1) / t * fsum m (fun k => ((t :: l).map fun C => kap m C k).prod * kk m D k t ^ r) θ) t := by
      intro t ht
      have ht0 : 0 < t := hD.trans_le ht.1
      have h := kneg_hasDerivAt_fsum (m := m)
        (f := fun s k => (l.map fun C => kap m C k).prod * kk m D k s ^ (r + 1))
        (fun k hk => ((hasDerivAt_kk (by omega) hk hD ht0).fun_pow (r + 1)).const_mul _) θ
      refine h.congr_deriv ?_
      rw [← kneg_fsum_mul]
      refine kneg_fsum_congr (fun k _ => ?_) θ
      rw [List.map_cons, List.prod_cons, Nat.add_sub_cancel]
      push_cast
      ring
    have h3 := kneg_incr_le hDC (f := fun _ => 0) (f' := fun _ => 0) (fun t _ => hasDerivAt_const t (0 : ℝ)) h1
      fun t ht => by
        have ht0 : 0 < t := hD.trans_le ht.1
        refine mul_nonneg (by positivity) (ih (l := t :: l) ?_ ?_ ht.1 (ht.2.trans hC))
        · intro C' hC'
          rcases List.mem_cons.1 hC' with h | h
          · rw [h]
            exact ⟨ht0, ht.2.trans hC⟩
          · exact hl C' h
        · rw [List.length_cons]
          omega
    have h4 : fsum m (fun k => (l.map fun C => kap m C k).prod * kk m D k D ^ (r + 1)) θ = 0 := by
      refine Eq.trans (kneg_fsum_congr (fun k _ => ?_) θ) ((kneg_fsum_mul m 0 (fun _ => 0) θ).trans (zero_mul _))
      rw [kk_self, zero_pow (Nat.succ_ne_zero r), mul_zero, mul_zero]
    rw [h4, sub_self, sub_zero] at h3
    exact h3

/-- The sum with the coefficients `cosh K_k`, `K_k = ∫_D^C κ_k(t) dt/t`, is nonnegative. -/
theorem kneg_cosh_nonneg {m : ℕ} (hm : 8 ≤ m) {C D : ℝ} (hD : 0 < D) (hDC : D ≤ C) (hC : C ≤ 4) (θ : ℝ) :
    0 ≤ fsum m (fun k => Real.cosh (kk m D k C)) θ := by
  have hs : HasSum (fun i : ℕ => fsum m (fun k => kk m D k C ^ (2 * i) / ((2 * i).factorial : ℝ)) θ)
      (fsum m (fun k => Real.cosh (kk m D k C)) θ) := by
    unfold fsum
    refine (Real.hasSum_cosh _).add (HasSum.mul_left 2 (hasSum_sum fun k _ => ?_))
    exact ((Real.hasSum_cosh _).mul_left _).mul_right _
  refine hasSum_le (fun i => ?_) hasSum_zero hs
  have h1 : fsum m (fun k => kk m D k C ^ (2 * i) / ((2 * i).factorial : ℝ)) θ =
      ((2 * i).factorial : ℝ)⁻¹ * fsum m (fun k => kk m D k C ^ (2 * i)) θ := by
    rw [← kneg_fsum_mul]
    exact kneg_fsum_congr (fun k _ => div_eq_inv_mul _ _) θ
  rw [h1]
  refine mul_nonneg (inv_nonneg.2 (Nat.cast_nonneg _)) ?_
  rcases Nat.eq_zero_or_pos i with h | h
  · subst h
    have h2 := fejer_nonneg (n := m + 1) (by omega) θ
    unfold fejer at h2
    unfold fsum
    simpa using h2
  · have h2 := kneg_mul_pow_nonneg hm hD θ (2 * i) (l := []) (by simp) (by simp only [List.length_nil]; omega) hDC hC
    simpa using h2

/-! ### The numbers `K_k` and the difference `log g_k - K_k` -/

theorem kneg_hasDerivAt_log {t : ℝ} (ht : 0 < t) (c : ℝ) : HasDerivAt (fun s => c * Real.log s) (c / t) t :=
  ((Real.hasDerivAt_log ht.ne').const_mul c).congr_deriv (div_eq_mul_inv c t).symm

theorem kneg_hasDerivAt_log_add {t : ℝ} (ht : 0 < t) (c : ℝ) :
    HasDerivAt (fun s => c * Real.log (s + 2)) (c / (t + 2)) t := by
  have h : HasDerivAt (fun s : ℝ => s + 2) 1 t := (hasDerivAt_id t).add_const 2
  have h2 : t + 2 ≠ 0 := by positivity
  exact ((h.log h2).const_mul c).congr_deriv (mul_one_div c (t + 2))

/-- `κ_k ≤ κ_0`. -/
theorem kneg_kap_le_zero {m k : ℕ} (hm : 0 < m) (hk : k ≤ m) {t : ℝ} (ht : 0 < t) : kap m t k ≤ m * t / (t + 2) := by
  have hm' : (0 : ℝ) < m := Nat.cast_pos.2 hm
  have hk' : (k : ℝ) ≤ m := Nat.cast_le.2 hk
  have h0 := kap_nonneg hm' ht k.cast_nonneg hk'
  have h1 := kap_quad hm' ht k.cast_nonneg hk'
  have h2 := kap_quad hm' ht le_rfl hm'.le
  rw [kap_zero hm' ht] at h2
  obtain ⟨u, hu⟩ : ∃ u, u = (m : ℝ) * t / (t + 2) := ⟨_, rfl⟩
  rw [← hu] at h2 ⊢
  have hu0 : 0 < u := by rw [hu]; positivity
  have hum : u ≤ m := by
    rw [hu, div_le_iff₀ (by linarith)]
    linarith
  by_contra h
  rw [not_le] at h
  have ht2 : 0 < t ^ 2 := by positivity
  -- the quadratic function `(4 - t²) x² + 2 m t² x` is increasing on `[0, m]`
  have h3 : kap m t k ≤ m := by
    have h4 := kap_denom_pos hm' ht (k : ℝ)
    rw [kap, div_le_iff₀ h4]
    have h5 := mul_nonneg hm'.le (zz_nonneg (m : ℝ) t k)
    have h6 : 0 ≤ t * (k : ℝ) ^ 2 := by positivity
    linarith
  have h5 : 0 < (kap m t k - u) * (4 * (kap m t k + u) + t ^ 2 * ((m - kap m t k) + (m - u))) := by
    refine mul_pos (sub_pos.2 h) ?_
    have h6 := mul_nonneg ht2.le (add_nonneg (sub_nonneg.2 h3) (sub_nonneg.2 hum))
    linarith
  have h6 : 0 ≤ t ^ 2 * (k : ℝ) ^ 2 := by positivity
  linarith

theorem kneg_kk_nonneg {m k : ℕ} (hm : 0 < m) (hk : k ≤ m) {D C : ℝ} (hD : 0 < D) (hDC : D ≤ C) : 0 ≤ kk m D k C := by
  have hm' : (0 : ℝ) < m := Nat.cast_pos.2 hm
  have hk' : (k : ℝ) ≤ m := Nat.cast_le.2 hk
  have h := kneg_incr_le hDC (f := fun _ => 0) (f' := fun _ => 0) (fun t _ => hasDerivAt_const t (0 : ℝ))
    (fun t ht => hasDerivAt_kk hm hk hD (hD.trans_le ht.1))
    fun t ht => div_nonneg (kap_nonneg hm' (hD.trans_le ht.1) k.cast_nonneg hk') (hD.trans_le ht.1).le
  rw [kk_self, sub_self, sub_zero] at h
  exact h

/-- `K_0 = m log ((C+2)/(D+2))`. -/
theorem kneg_kk_zero {m : ℕ} (hm : 0 < m) {D C : ℝ} (hD : 0 < D) (hDC : D ≤ C) :
    kk m D (0 : ℕ) C = m * Real.log (C + 2) - m * Real.log (D + 2) := by
  have hm' : (0 : ℝ) < m := Nat.cast_pos.2 hm
  have h0 : ∀ t ∈ Set.Icc D C, 0 < t := fun t ht => hD.trans_le ht.1
  have h1 : ∀ t ∈ Set.Icc D C, kap m t (0 : ℕ) / t = m / (t + 2) := by
    intro t ht
    have h2 := h0 t ht
    rw [Nat.cast_zero, kap_zero hm' h2]
    field_simp
  have h2 := kneg_incr_le hDC (fun t ht => hasDerivAt_kk hm (Nat.zero_le m) hD (h0 t ht))
    (fun t ht => kneg_hasDerivAt_log_add (h0 t ht) (m : ℝ)) fun t ht => (h1 t ht).le
  have h3 := kneg_incr_le hDC (fun t ht => kneg_hasDerivAt_log_add (h0 t ht) (m : ℝ))
    (fun t ht => hasDerivAt_kk hm (Nat.zero_le m) hD (h0 t ht)) fun t ht => (h1 t ht).ge
  rw [kk_self] at h2 h3
  linarith

/-- `K_k ≤ K_0`. -/
theorem kneg_kk_le_zero {m k : ℕ} (hm : 0 < m) (hk : k ≤ m) {D C : ℝ} (hD : 0 < D) (hDC : D ≤ C) :
    kk m D k C ≤ kk m D (0 : ℕ) C := by
  have hm' : (0 : ℝ) < m := Nat.cast_pos.2 hm
  have h0 : ∀ t ∈ Set.Icc D C, 0 < t := fun t ht => hD.trans_le ht.1
  have h := kneg_incr_le hDC (fun t ht => hasDerivAt_kk hm hk hD (h0 t ht))
    (fun t ht => hasDerivAt_kk hm (Nat.zero_le m) hD (h0 t ht)) fun t ht => by
      refine div_le_div_of_nonneg_right ?_ (h0 t ht).le
      rw [Nat.cast_zero, kap_zero hm' (h0 t ht)]
      exact kneg_kap_le_zero hm hk (h0 t ht)
  rwa [kk_self, kk_self, sub_zero, sub_zero] at h

/-- `K_m = 0`. -/
theorem kneg_kk_top {m : ℕ} (hm : 0 < m) {D C : ℝ} (hD : 0 < D) (hDC : D ≤ C) : kk m D m C = 0 := by
  have h0 : ∀ t ∈ Set.Icc D C, 0 < t := fun t ht => hD.trans_le ht.1
  have h := kneg_incr_le hDC (fun t ht => hasDerivAt_kk hm le_rfl hD (h0 t ht)) (g := fun _ => 0) (g' := fun _ => 0)
    (fun t _ => hasDerivAt_const t (0 : ℝ)) fun t ht => by rw [kap_top, zero_div]
  rw [kk_self, sub_self, sub_zero] at h
  exact le_antisymm h (kneg_kk_nonneg hm le_rfl hD hDC)

/-- The increments of `log g_k` and of `K_k` differ by at most the increment of `log t - log (t + 2)`, for `a ≤ b ≤ 2`. -/
theorem kneg_err_le_two {m k : ℕ} (hm : 0 < m) (hk : k ≤ m) {D a b : ℝ} (hD : 0 < D) (ha : 0 < a) (hab : a ≤ b)
    (hb : b ≤ 2) :
    |Real.log (G m k b) - Real.log (G m k a) - (kk m D k b - kk m D k a)| ≤
      (Real.log b - Real.log (b + 2)) - (Real.log a - Real.log (a + 2)) := by
  have h0 : ∀ t ∈ Set.Icc a b, 0 < t := fun t ht => ha.trans_le ht.1
  have hd : ∀ t ∈ Set.Icc a b, HasDerivAt (fun t => Real.log (G m k t) - kk m D k t) (bet m k t / t - kap m t k / t) t :=
    fun t ht => (hasDerivAt_log_G hk (h0 t ht)).sub (hasDerivAt_kk hm hk hD (h0 t ht))
  have he : ∀ c : ℝ, ∀ t ∈ Set.Icc a b,
      HasDerivAt (fun t => c * Real.log t - c * Real.log (t + 2)) (c / t - c / (t + 2)) t :=
    fun c t ht => (kneg_hasDerivAt_log (h0 t ht) c).sub (kneg_hasDerivAt_log_add (h0 t ht) c)
  have h3 : ∀ t ∈ Set.Icc a b, 2 / (t + 2) / t = 1 / t - 1 / (t + 2) := by
    intro t ht
    have h4 := h0 t ht
    field_simp
    ring
  have h4 : ∀ t ∈ Set.Icc a b, |bet m k t / t - kap m t k / t| ≤ 1 / t - 1 / (t + 2) := by
    intro t ht
    rw [← sub_div, abs_div, abs_of_pos (h0 t ht), ← h3 t ht]
    exact div_le_div_of_nonneg_right (bet_sub_kap_le hk (h0 t ht) (ht.2.trans hb)) (h0 t ht).le
  have h1 := kneg_incr_le hab hd (he 1) fun t ht => (abs_le.1 (h4 t ht)).2
  have h2 := kneg_incr_le hab (he (-1)) hd fun t ht => by
    have h5 := (abs_le.1 (h4 t ht)).1
    rw [neg_div, neg_div]
    linarith
  rw [abs_le]
  constructor <;> linarith

/-- The increments of `log g_k` are larger than those of `K_k` by at most `m (log (b+2) - log (a+2))/(2m-3)` for `2 ≤ a ≤ b ≤ 4`. -/
theorem kneg_err_two_le {m k : ℕ} (hm : 2 ≤ m) (hk : k ≤ m) {D a b : ℝ} (hD : 0 < D) (ha : 2 ≤ a) (hab : a ≤ b)
    (hb : b ≤ 4) :
    0 ≤ Real.log (G m k b) - Real.log (G m k a) - (kk m D k b - kk m D k a) ∧
    Real.log (G m k b) - Real.log (G m k a) - (kk m D k b - kk m D k a) ≤
      m / (2 * (m : ℝ) - 3) * (Real.log (b + 2) - Real.log (a + 2)) := by
  have h0 : ∀ t ∈ Set.Icc a b, 0 < t := fun t ht => by linarith [ht.1]
  have hm2 : (2 : ℝ) ≤ m := by exact_mod_cast hm
  have hm3 : (0 : ℝ) < 2 * (m : ℝ) - 3 := by linarith
  have hd : ∀ t ∈ Set.Icc a b, HasDerivAt (fun t => Real.log (G m k t) - kk m D k t) (bet m k t / t - kap m t k / t) t :=
    fun t ht => (hasDerivAt_log_G hk (h0 t ht)).sub (hasDerivAt_kk (by omega) hk hD (h0 t ht))
  have h1 := kneg_incr_le hab hd
    (fun t ht => kneg_hasDerivAt_log_add (h0 t ht) (m / (2 * (m : ℝ) - 3))) fun t ht => by
    have ht0 := h0 t ht
    have h3 := (bet_of_two_le hm hk (ha.trans ht.1) (ht.2.trans hb)).2
    have h4 := div_le_div_of_nonneg_right (kneg_kap_le_zero (by omega : 0 < m) hk ht0) hm3.le
    have h5 : m / (2 * (m : ℝ) - 3) / (t + 2) = m * t / (t + 2) / (2 * (m : ℝ) - 3) / t := by
      have h6 := hm3.ne'
      field_simp
    rw [← sub_div, h5]
    refine div_le_div_of_nonneg_right ?_ ht0.le
    have h6 : kap m t k * (1 + 1 / (2 * (m : ℝ) - 3)) = kap m t k + kap m t k / (2 * (m : ℝ) - 3) := by ring
    linarith
  have h2 := kneg_incr_le hab (f := fun _ => 0) (f' := fun _ => 0) (fun t _ => hasDerivAt_const t (0 : ℝ)) hd fun t ht => by
    rw [← sub_div]
    exact div_nonneg (sub_nonneg.2 (bet_of_two_le hm hk (ha.trans ht.1) (ht.2.trans hb)).1) (h0 t ht).le
  constructor <;> linarith

/-- `log ((s+1)/2) ≤ (3/5) log s` for `1 ≤ s ≤ 2`. -/
theorem kneg_log_le {s : ℝ} (h1 : 1 ≤ s) (h2 : s ≤ 2) : Real.log ((s + 1) / 2) ≤ 3 / 5 * Real.log s := by
  have h3 : ((s + 1) / 2) ^ 5 ≤ s ^ 3 := by
    obtain ⟨u, rfl⟩ : ∃ u, s = 1 + u := ⟨s - 1, by ring⟩
    have hu0 : 0 ≤ u := by linarith
    have hu1 : 0 ≤ 1 - u := by linarith
    have h4 : 0 ≤ u * (13 + (1 - u) * (u ^ 3 + 11 * u ^ 2 + 19 * u + 3)) := by positivity
    linear_combination h4 / 32
  have h4 := Real.log_le_log (by positivity) h3
  rw [Real.log_pow, Real.log_pow] at h4
  push_cast at h4
  linarith

/-- **The error bound**: `|L_k - K_k| ≤ E = log (C/(C+2)) - log (D/(D+2))` for `D < 2` and `D ≤ C ≤ 4`. -/
theorem kneg_abs_le {m k : ℕ} (hm : 6 ≤ m) (hk : k ≤ m) {C D : ℝ} (hD : 0 < D) (hD2 : D < 2) (hDC : D ≤ C) (hC : C ≤ 4) :
    |Real.log (G m k C) - Real.log (G m k D) - kk m D k C| ≤
      (Real.log C - Real.log (C + 2)) - (Real.log D - Real.log (D + 2)) := by
  rcases le_total C 2 with h | h
  · have h1 := kneg_err_le_two (by omega : 0 < m) hk hD hD hDC h
    rwa [kk_self, sub_zero] at h1
  · have hC0 : 0 < C := by linarith
    have h22 : (2 : ℝ) + 2 = 4 := by norm_num
    have h1 := kneg_err_le_two (by omega : 0 < m) hk hD hD hD2.le le_rfl
    rw [kk_self, sub_zero, h22] at h1
    obtain ⟨h2, h3⟩ := kneg_err_two_le (by omega : 2 ≤ m) hk hD le_rfl h hC
    rw [h22] at h3
    -- on `[2, C]` the bound is at most `(2/3) log ((C+2)/4) ≤ log (C/2) - log ((C+2)/4)`
    have h4 := kneg_log_le (s := C / 2) (by linarith) (by linarith)
    rw [show (C / 2 + 1) / 2 = (C + 2) / 4 by ring, Real.log_div (by linarith) (by norm_num),
      Real.log_div hC0.ne' two_ne_zero] at h4
    have h5 : 0 ≤ Real.log (C + 2) - Real.log 4 := sub_nonneg.2 (Real.log_le_log (by norm_num) (by linarith))
    have h6 : (m : ℝ) / (2 * (m : ℝ) - 3) ≤ 2 / 3 := by
      have hm6 : (6 : ℝ) ≤ m := by exact_mod_cast hm
      rw [div_le_div_iff₀ (by linarith) (by norm_num)]
      linarith
    have h7 := h3.trans (mul_le_mul_of_nonneg_right h6 h5)
    obtain ⟨h8, h9⟩ := abs_le.1 h1
    rw [abs_le]
    constructor <;> linarith

/-! ### The cases `D ≥ 2` and `D < 2`, `C ≥ 4` -/

/-- `cosh` is strictly increasing on `[0, ∞)`. -/
theorem kneg_cosh_lt {x y : ℝ} (hx : 0 ≤ x) (hxy : x < y) : Real.cosh x < Real.cosh y := by
  have h1 : 1 ≤ Real.exp x := Real.one_le_exp hx
  have h2 : Real.exp x < Real.exp y := Real.exp_lt_exp.2 hxy
  have h0 : 0 < Real.exp x := Real.exp_pos x
  have h0' : 0 < Real.exp y := Real.exp_pos y
  have h3 : 1 < Real.exp x * Real.exp y := by nlinarith
  have h5 : (Real.exp x)⁻¹ - (Real.exp y)⁻¹ = (Real.exp y - Real.exp x) / (Real.exp x * Real.exp y) := by
    field_simp
  have h6 : (Real.exp y - Real.exp x) / (Real.exp x * Real.exp y) < Real.exp y - Real.exp x :=
    div_lt_self (sub_pos.2 h2) h3
  rw [Real.cosh_eq, Real.cosh_eq, Real.exp_neg, Real.exp_neg]
  linarith

theorem kneg_log_nonneg {m k : ℕ} (hk : k ≤ m) {C D : ℝ} (hD : 0 < D) (hDC : D ≤ C) :
    0 ≤ Real.log (G m k C) - Real.log (G m k D) := by
  have hC := hD.trans_le hDC
  have h1 := G_scale_le zero_le_one le_rfl hD.le hC.le (by linarith : (1 : ℝ) * D ≤ 1 * C) m k
  rw [one_pow, one_mul, one_mul] at h1
  exact sub_nonneg.2 (Real.log_le_log (G_pos hD m k hk) h1)

/-- `log g_0(C) - log g_0(D) < m log (C/D)` for `0 < D < C` and `m ≥ 2`. -/
theorem kneg_log_zero_lt {m : ℕ} (hm : 2 ≤ m) {C D : ℝ} (hD : 0 < D) (hDC : D < C) :
    Real.log (G m 0 C) - Real.log (G m 0 D) < m * Real.log (C / D) := by
  obtain ⟨p, rfl⟩ : ∃ p, m = p + 1 := ⟨m - 1, by omega⟩
  have hC := hD.trans hDC
  have h1 : D ^ (p + 1) * G (p + 1) 0 C < C ^ (p + 1) * G (p + 1) 0 D := by
    have h2 := G_scale_le hD.le hDC.le hC.le hD.le (mul_comm D C).le p
    have h6 : 0 < C ^ p * G p 1 D := mul_pos (pow_pos hC p) (G_pos hD p 1 (by omega))
    have h7 : D * C * (D ^ p * G p 0 C) ≤ D * C * (C ^ p * G p 0 D) := mul_le_mul_of_nonneg_left (h2 0) (by positivity)
    have h8 : D * (D ^ p * G p 1 C) ≤ D * (C ^ p * G p 1 D) := mul_le_mul_of_nonneg_left (h2 1) hD.le
    have h9 : D * (C ^ p * G p 1 D) < C * (C ^ p * G p 1 D) := mul_lt_mul_of_pos_right hDC h6
    have e1 : D ^ (p + 1) * G (p + 1) 0 C = D * C * (D ^ p * G p 0 C) + 2 * (D * (D ^ p * G p 1 C)) := by
      rw [G_succ_zero]; ring
    have e2 : C ^ (p + 1) * G (p + 1) 0 D = D * C * (C ^ p * G p 0 D) + 2 * (C * (C ^ p * G p 1 D)) := by
      rw [G_succ_zero]; ring
    rw [e1, e2]
    linarith
  have hGC := G_pos hC (p + 1) 0 (Nat.zero_le _)
  have hGD := G_pos hD (p + 1) 0 (Nat.zero_le _)
  have h2 := Real.log_lt_log (mul_pos (pow_pos hD _) hGC) h1
  rw [Real.log_mul (pow_pos hD _).ne' hGC.ne', Real.log_mul (pow_pos hC _).ne' hGD.ne', Real.log_pow, Real.log_pow] at h2
  rw [Real.log_div hC.ne' hD.ne']
  linarith

/-- **The case `D ≥ 2`.** -/
theorem kneg_case_two_le {m : ℕ} (hm : 2 ≤ m) {C D : ℝ} (hD : 2 ≤ D) (hDC : D < C) (θ : ℝ) :
    0 < Real.cosh (m * Real.log (C / D)) + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) *
      Real.cosh (Real.log (G m k C) - Real.log (G m k D)) * Real.cos (k * θ) := by
  have hD0 : 0 < D := by linarith
  have hC0 : 0 < C := by linarith
  have hw : Complex.normSq (Complex.exp (θ * Complex.I)) = 1 := by
    rw [Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow]
  have hre : ∀ k : ℕ, (Complex.exp (θ * Complex.I) ^ k).re = Real.cos (k * θ) := by
    intro k
    rw [← Complex.exp_natCast_mul, show (k : ℂ) * (θ * Complex.I) = ((k * θ : ℝ) : ℂ) * Complex.I by push_cast; ring,
      Complex.exp_ofReal_mul_I_re]
  have hch : ∀ k ≤ m, (G m k C / G m k D + G m k D / G m k C) / 2 =
      Real.cosh (Real.log (G m k C) - Real.log (G m k D)) := by
    intro k hk
    rw [Real.cosh_eq, neg_sub, Real.exp_sub, Real.exp_sub, Real.exp_log (G_pos hC0 m k hk),
      Real.exp_log (G_pos hD0 m k hk)]
  have h := pairK_nonneg m (hD.trans hDC.le) hD hw
  have h1 : ∑ k ∈ range m, wt m (Complex.exp (θ * Complex.I)) (k + 1) *
      ((G m (k + 1) C / G m (k + 1) D + G m (k + 1) D / G m (k + 1) C) / 2) =
      2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) *
        Real.cosh (Real.log (G m k C) - Real.log (G m k D)) * Real.cos (k * θ) := by
    rw [criterion_sum_Icc, Finset.mul_sum]
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [wt_succ, hre, hch (k + 1) (Finset.mem_range.1 hk)]
    push_cast
    ring
  rw [Finset.sum_range_succ', wt_zero, one_mul, hch 0 (Nat.zero_le m), h1] at h
  have h2 := kneg_cosh_lt (kneg_log_nonneg (Nat.zero_le m) hD0 hDC.le) (kneg_log_zero_lt hm hD0 hDC)
  linarith

/-- **The case `D < 2`, `C ≥ 4`.** -/
theorem kneg_case_four_le {m : ℕ} (hm : 8 ≤ m) {C D : ℝ} (hD : 0 < D) (hD2 : D < 2) (hC : 4 ≤ C) (θ : ℝ) :
    0 < Real.cosh (m * Real.log (C / D)) + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) *
      Real.cosh (Real.log (G m k C) - Real.log (G m k D)) * Real.cos (k * θ) := by
  have hC0 : 0 < C := by linarith
  have hm8 : (8 : ℝ) ≤ m := by exact_mod_cast hm
  have hm0 : (0 : ℝ) < m := by linarith
  have hdiv : Real.log (C / D) = Real.log C - Real.log D := Real.log_div hC0.ne' hD.ne'
  -- `β_k ≤ m - k`
  have key : ∀ k ≤ m, ∀ a b : ℝ, 0 < a → a ≤ b →
      Real.log (G m k b) - Real.log (G m k a) ≤ (m - k) * Real.log b - (m - k) * Real.log a := by
    intro k hk a b ha hab
    exact kneg_incr_le hab (fun t ht => hasDerivAt_log_G hk (ha.trans_le ht.1))
      (fun t ht => kneg_hasDerivAt_log (ha.trans_le ht.1) ((m : ℝ) - k)) fun t ht =>
        div_le_div_of_nonneg_right (bet_le hk (ha.trans_le ht.1)) (ha.trans_le ht.1).le
  have key1 : ∀ k ≤ m, ∀ a b : ℝ, 0 < a → a ≤ b →
      Real.log (G m k b) - Real.log (G m k a) ≤ m * Real.log b - m * Real.log a := by
    intro k hk a b ha hab
    have h1 := mul_nonneg k.cast_nonneg (sub_nonneg.2 (Real.log_le_log ha hab))
    linarith [key k hk a b ha hab]
  -- `β_k ≤ (14/13) κ_0` on `[2, 4]`
  have key2 : ∀ k ≤ m, Real.log (G m k 4) - Real.log (G m k 2) ≤ m * (14 / 13 * Real.log (3 / 2)) := by
    intro k hk
    have h1 := kneg_incr_le (by norm_num : (2 : ℝ) ≤ 4) (fun t ht => hasDerivAt_log_G hk (two_pos.trans_le ht.1))
      (fun t ht => kneg_hasDerivAt_log_add (two_pos.trans_le ht.1) (m * (14 / 13))) fun t ht => by
      have ht0 : 0 < t := two_pos.trans_le ht.1
      have h2 := (bet_of_two_le (by omega : 2 ≤ m) hk ht.1 ht.2).2
      have h3 := kneg_kap_le_zero (by omega : 0 < m) hk ht0
      have h4 : 1 / (2 * (m : ℝ) - 3) ≤ 1 / 13 := one_div_le_one_div_of_le (by norm_num) (by linarith)
      have h5 := mul_le_mul_of_nonneg_left h4 (kap_nonneg hm0 ht0 k.cast_nonneg (Nat.cast_le.2 hk))
      have h6 : m * (14 / 13) / (t + 2) = 14 / 13 * (m * t / (t + 2)) / t := by field_simp
      rw [h6]
      refine div_le_div_of_nonneg_right ?_ ht0.le
      linarith
    have h2 : Real.log (3 / 2) = Real.log (4 + 2) - Real.log (2 + 2) := by
      rw [← Real.log_div (by norm_num) (by norm_num)]
      norm_num
    rw [h2]
    linarith
  have hlog4 : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.log_pow]
    norm_num
  have hdom := domination hm (τ := Real.log (C / D)) (L := fun k => Real.log (G m k C) - Real.log (G m k D))
    (Real.log_le_log two_pos (by rw [le_div_iff₀ hD]; linarith))
    (fun k hk => kneg_log_nonneg (Finset.mem_Icc.1 hk).2 hD (by linarith))
    (fun k hk => by
      rw [hdiv, mul_sub]
      exact key k (Finset.mem_Icc.1 hk).2 D C hD (by linarith))
    fun k hk => by
      have hk' := (Finset.mem_Icc.1 hk).2
      have h1 := key1 k hk' D 2 hD hD2.le
      have h2 := key2 k hk'
      have h3 := key1 k hk' 4 C (by norm_num) hC
      have h4 := mul_le_mul_of_nonneg_left slack_log_bound hm0.le
      rw [hdiv]
      rw [hlog4] at h3
      linarith
  have h1 : -(∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * Real.cosh (Real.log (G m k C) - Real.log (G m k D))) ≤
      ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * Real.cosh (Real.log (G m k C) - Real.log (G m k D)) *
        Real.cos (k * θ) := by
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_le_sum fun k hk => ?_
    have h2 := mul_nonneg (slack_weight_nonneg (Finset.mem_Icc.1 hk).2)
      (Real.cosh_pos (Real.log (G m k C) - Real.log (G m k D))).le
    have h3 := mul_le_mul_of_nonneg_left (Real.neg_one_le_cos (k * θ)) h2
    linarith
  linarith

/-! ### The case `D < 2`, `C ≤ 4` -/

/-- **The case `D < 2`, `C ≤ 4`.** -/
theorem kneg_case_le_four {m : ℕ} (hm : 8 ≤ m) {C D : ℝ} (hD : 0 < D) (hD2 : D < 2) (hDC : D < C) (hC : C ≤ 4) (θ : ℝ) :
    0 < Real.cosh (m * Real.log (C / D)) + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) *
      Real.cosh (Real.log (G m k C) - Real.log (G m k D)) * Real.cos (k * θ) := by
  have hC0 : 0 < C := hD.trans hDC
  have hm0 : 0 < m := by omega
  obtain ⟨E, hE⟩ : ∃ E, E = (Real.log C - Real.log (C + 2)) - (Real.log D - Real.log (D + 2)) := ⟨_, rfl⟩
  have hE0 : 0 < E := by
    have h1 : Real.log (D * (C + 2)) < Real.log (C * (D + 2)) := Real.log_lt_log (by positivity) (by linarith)
    rw [Real.log_mul hD.ne' (by linarith), Real.log_mul hC0.ne' (by linarith)] at h1
    linarith
  have hKE : kk m D (0 : ℕ) C + m * E = m * Real.log (C / D) := by
    rw [kneg_kk_zero hm0 hD hDC.le, hE, Real.log_div hC0.ne' hD.ne']
    ring
  have h5 := slack_sum (by omega : 1 ≤ m) (K := fun k => kk m D k C) (L := fun k => Real.log (G m k C) - Real.log (G m k D)) hE0
    (fun k hk => kneg_kk_nonneg hm0 hk hD hDC.le) (fun k hk => kneg_kk_le_zero hm0 hk hD hDC.le)
    (fun k hk => by
      rw [hE]
      exact kneg_abs_le (by omega) hk hD hD2 hDC.le hC)
    (by rw [G_self, G_self, sub_self, kneg_kk_top hm0 hD hDC.le])
  rw [hKE] at h5
  have h6 := kneg_cosh_nonneg hm hD hDC.le hC θ
  unfold fsum at h6
  have h7 : ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * Real.cosh (kk m D k C) * Real.cos (k * θ) ≤
      ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) *
        |Real.cosh (Real.log (G m k C) - Real.log (G m k D)) - Real.cosh (kk m D k C)| +
      ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) *
        Real.cosh (Real.log (G m k C) - Real.log (G m k D)) * Real.cos (k * θ) := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun k hk => ?_
    obtain ⟨u, hu⟩ : ∃ u, u = Real.cosh (Real.log (G m k C) - Real.log (G m k D)) := ⟨_, rfl⟩
    obtain ⟨v, hv⟩ : ∃ v, v = Real.cosh (kk m D k C) := ⟨_, rfl⟩
    rw [← hu, ← hv, mul_assoc, mul_assoc, ← mul_add]
    refine mul_le_mul_of_nonneg_left ?_ (slack_weight_nonneg (Finset.mem_Icc.1 hk).2)
    have h8 : (v - u) * Real.cos (k * θ) ≤ |u - v| := by
      refine (le_abs_self _).trans ?_
      rw [abs_mul, abs_sub_comm]
      exact mul_le_of_le_one_right (abs_nonneg _) (Real.abs_cos_le_one _)
    linarith
  linarith

/-- **The pair kernel is positive for all `C > D > 0` if `m ≥ 8`.** -/
theorem kernel_pos {m : ℕ} (hm : 8 ≤ m) {C D : ℝ} (hD : 0 < D) (hDC : D < C) (θ : ℝ) :
    0 < Real.cosh (m * Real.log (C / D)) + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) *
      Real.cosh (Real.log (G m k C) - Real.log (G m k D)) * Real.cos (k * θ) := by
  rcases le_or_gt 2 D with h | h
  · exact kneg_case_two_le (by omega) h hDC θ
  · rcases le_total C 4 with h4 | h4
    · exact kneg_case_le_four hm hD h hDC h4 θ
    · exact kneg_case_four_le hm hD h h4 θ

end NR
