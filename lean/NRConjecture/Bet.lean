module

public import NRConjecture.Approx
public import NRConjecture.Monotone

@[expose] public section

/-!
# The logarithmic derivatives `β_k` of the radial polynomials

`β_k(C) = C g_k'(C)/g_k(C)` for `g_k = G m k` (this is `bet m k C`).  First the simple bounds `0 ≤ β_k ≤ m - k`.  Then the comparison with the
explicit function `κ` of `Approx.lean`, for all `m`:

* `|β_k - κ_k| ≤ 2/(C + 2)` if `0 < C ≤ 2` (`bet_sub_kap_le`),
* `κ_k ≤ β_k ≤ κ_k (1 + 1/(2m - 3))` if `2 ≤ C ≤ 4` and `m ≥ 2` (`bet_of_two_le`).

Only the recursion in `m` is used.  Let `β` belong to `m` and `β'` to `m + 1`.  The three-term recursion of `G` gives
`β' ((2m+1) C² + (4 - C²) β) = C² ((m+1)² - k²)`, and `κ' ((2m+2) C² + (4 - C²) κ') = C² ((m+1)² - k²)` is the quadratic equation of `κ`.
By induction `|β' - β| ≤ 1` (`bet_succ_sub_le`), and the difference of the two equations is
`(β' - κ') ((2m+2) C² + (4 - C²) (β' + κ')) = β' (C² + (4 - C²) (β' - β))` (`bet_sub_kap_mul`).
-/

open Finset

namespace NR

/-! ### Simple bounds -/

/-- `β_k ≥ 0`. -/
theorem bet_nonneg {m k : ℕ} (hk : k ≤ m) {C : ℝ} (hC : 0 < C) : 0 ≤ bet m k C :=
  div_nonneg (mul_nonneg hC.le (mul_nonneg m.cast_nonneg (G_nonneg hC.le _ _))) (G_pos hC m k hk).le

/-- `β_k ≤ m - k`. -/
theorem bet_le {m k : ℕ} (hk : k ≤ m) {C : ℝ} (hC : 0 < C) : bet m k C ≤ m - k := by
  rw [bet, div_le_iff₀ (G_pos hC m k hk)]
  cases m with
  | zero =>
    obtain rfl : k = 0 := by omega
    simp
  | succ m =>
    have h := G_plus C m k
    have h1 : 0 ≤ ((m : ℝ) + 1) * G m (k + 1) C := mul_nonneg (by positivity) (G_nonneg hC.le m (k + 1))
    rw [Nat.add_sub_cancel]
    push_cast
    linarith

/-- `(log g_k)' = β_k/C`. -/
theorem hasDerivAt_log_G {m k : ℕ} (hk : k ≤ m) {C : ℝ} (hC : 0 < C) :
    HasDerivAt (fun C => Real.log (G m k C)) (bet m k C / C) C := by
  refine ((hasDerivAt_G m k C).log (G_pos hC m k hk).ne').congr_deriv ?_
  rw [bet, div_right_comm, mul_div_cancel_left₀ _ hC.ne']

/-- `β_m = 0`. -/
theorem bet_top (m : ℕ) (C : ℝ) : bet m m C = 0 := by
  cases m with
  | zero => simp [bet]
  | succ m => rw [bet, Nat.add_sub_cancel, G_eq_zero C m (m + 1) (Nat.lt_succ_self m), mul_zero, mul_zero, zero_div]

/-! ### The recursion in `m` -/

/-- The recursion for `β`, from `G_three_term`. -/
theorem bet_succ_mul {m k : ℕ} (hk : k ≤ m) {C : ℝ} (hC : 0 < C) :
    bet (m + 1) k C * ((2 * (m : ℝ) + 1) * C ^ 2 - (C ^ 2 - 4) * bet m k C) =
      C ^ 2 * (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) := by
  have h := G_three_term C m k
  have h1 := (G_pos hC m k hk).ne'
  have h2 := (G_pos hC (m + 1) k (by omega)).ne'
  rw [bet, bet, Nat.add_sub_cancel]
  push_cast
  field_simp
  linear_combination -h

/-- The second factor in the recursion is positive. -/
theorem bet_factor_pos {m k : ℕ} (hk : k ≤ m) {C : ℝ} (hC : 0 < C) :
    0 < (2 * (m : ℝ) + 1) * C ^ 2 - (C ^ 2 - 4) * bet m k C := by
  have h1 := bet_le hk hC
  have h2 := bet_nonneg hk hC
  have h3 : (0 : ℝ) ≤ k := k.cast_nonneg
  have h4 : 0 < C ^ 2 := by positivity
  have h5 := mul_le_mul_of_nonneg_left (by linarith : bet m k C ≤ m) h4.le
  have h6 := mul_nonneg m.cast_nonneg h4.le
  linarith

/-! ### Consecutive values of `m` -/

/-- `|β_{m+1} - β_m| ≤ 1`. -/
theorem bet_succ_sub_le {m k : ℕ} (hk : k ≤ m) {C : ℝ} (hC : 0 < C) : |bet (m + 1) k C - bet m k C| ≤ 1 := by
  have hC2 : 0 < C ^ 2 := by positivity
  induction m, hk using Nat.le_induction with
  | base =>
    have h1 := bet_succ_mul (le_refl k) hC
    have h2 : (2 * (k : ℝ) + 1) * C ^ 2 ≠ 0 := by positivity
    have h3 : bet (k + 1) k C = 1 := by
      refine mul_right_cancel₀ h2 ?_
      rw [bet_top] at h1
      linarith
    rw [h3, bet_top, sub_zero, abs_one]
  | succ m hk ih =>
    have hk' : k ≤ m + 1 := hk.trans m.le_succ
    have h1 := bet_succ_mul hk hC
    have h2 := bet_succ_mul hk' hC
    have h3 := bet_factor_pos hk' hC
    have h4 := bet_nonneg hk' hC
    have h5 := bet_le hk' hC
    have h6 : (0 : ℝ) ≤ k := k.cast_nonneg
    obtain ⟨h7, h8⟩ := abs_le.1 ih
    push_cast at h2 h3 h5
    have h9 : 0 ≤ bet (m + 1) k C * (C ^ 2 * (1 - (bet (m + 1) k C - bet m k C)) + 4 * (1 + (bet (m + 1) k C - bet m k C))) :=
      mul_nonneg h4 (add_nonneg (mul_nonneg hC2.le (by linarith)) (by linarith))
    have h10 : 0 ≤ bet (m + 1) k C * (C ^ 2 * (1 + (bet (m + 1) k C - bet m k C)) + 4 * (1 - (bet (m + 1) k C - bet m k C))) :=
      mul_nonneg h4 (add_nonneg (mul_nonneg hC2.le (by linarith)) (by linarith))
    have h11 : 0 ≤ C ^ 2 * ((m : ℝ) + 1 - bet (m + 1) k C) := mul_nonneg hC2.le (by linarith)
    rw [abs_le]
    constructor
    · refine le_of_mul_le_mul_right ?_ h3
      linarith
    · refine le_of_mul_le_mul_right ?_ h3
      linarith

/-! ### The difference of `β` and `κ` -/

/-- `(β' - κ') ((2m+2) C² + (4 - C²) (β' + κ')) = β' (C² + (4 - C²) (β' - β))`, where `β', κ'` belong to `m + 1` and `β` to `m`. -/
theorem bet_sub_kap_mul {m k : ℕ} (hk : k ≤ m) {C : ℝ} (hC : 0 < C) :
    (bet (m + 1) k C - kap ((m : ℝ) + 1) C k) *
        (2 * ((m : ℝ) + 1) * C ^ 2 + (4 - C ^ 2) * (bet (m + 1) k C + kap ((m : ℝ) + 1) C k)) =
      bet (m + 1) k C * (C ^ 2 + (4 - C ^ 2) * (bet (m + 1) k C - bet m k C)) := by
  have hkm : (k : ℝ) ≤ m := Nat.cast_le.2 hk
  have h1 := bet_succ_mul hk hC
  have h2 := kap_quad (m := (m : ℝ) + 1) (by positivity) hC k.cast_nonneg (by linarith)
  linear_combination h1 - h2

/-- **Comparison of `β_k` with `κ_k` for `0 < C ≤ 2`.** -/
theorem bet_sub_kap_le {m k : ℕ} (hk : k ≤ m) {C : ℝ} (hC : 0 < C) (hC2 : C ≤ 2) :
    |bet m k C - kap m C k| ≤ 2 / (C + 2) := by
  have hC3 : 0 < C + 2 := by linarith
  rcases hk.eq_or_lt with h | h
  · rw [h, bet_top, kap_top, sub_self, abs_zero]
    positivity
  obtain ⟨p, rfl⟩ : ∃ p, m = p + 1 := ⟨m - 1, by omega⟩
  have hkp : k ≤ p := by omega
  have hkp' : (k : ℝ) ≤ p := Nat.cast_le.2 hkp
  have hk0 : (0 : ℝ) ≤ k := k.cast_nonneg
  have hp : (0 : ℝ) < (p : ℝ) + 1 := by positivity
  have h1 := bet_sub_kap_mul hkp hC
  obtain ⟨h2, h3⟩ := abs_le.1 (bet_succ_sub_le hkp hC)
  have h4 := bet_nonneg hk hC
  have h5 := kap_nonneg hp hC hk0 (by linarith)
  have h6 := bet_le hk hC
  have h7 := kap_mul hp hC hk0 (by linarith)
  -- `2 (m - k) ≤ Z`
  have h8 : 2 * ((p : ℝ) + 1 - k) ≤ zz ((p : ℝ) + 1) C k := by
    refine Real.le_sqrt_of_sq_le ?_
    have h9 : 0 ≤ (k : ℝ) * ((p : ℝ) + 1 - k) := mul_nonneg hk0 (by linarith)
    have h10 : 0 ≤ C ^ 2 * (k : ℝ) ^ 2 := by positivity
    linarith
  have hq : 0 ≤ 4 - C ^ 2 := by nlinarith
  push_cast at h6 ⊢
  -- the second factor is at least `2 (C + 2) β`
  have h9 : 2 * (C + 2) * bet (p + 1) k C ≤
      2 * ((p : ℝ) + 1) * C ^ 2 + (4 - C ^ 2) * (bet (p + 1) k C + kap ((p : ℝ) + 1) C k) := by
    have h10 := mul_le_mul_of_nonneg_left h6 (by positivity : 0 ≤ C * (C + 2))
    have h11 := mul_le_mul_of_nonneg_left h8 hC.le
    have h12 : 0 ≤ C ^ 2 * k := by positivity
    linarith
  have h10 : 0 < 2 * ((p : ℝ) + 1) * C ^ 2 + (4 - C ^ 2) * (bet (p + 1) k C + kap ((p : ℝ) + 1) C k) := by
    have h11 : 0 < 2 * ((p : ℝ) + 1) * C ^ 2 := by positivity
    have h12 := mul_nonneg hq (add_nonneg h4 h5)
    linarith
  rw [abs_le, ← neg_div, div_le_iff₀ hC3, le_div_iff₀ hC3]
  constructor
  · rcases le_total (kap ((p : ℝ) + 1) C k) (bet (p + 1) k C) with h11 | h11
    · have := mul_nonneg (sub_nonneg.2 h11) hC3.le
      linarith
    · refine le_of_mul_le_mul_right ?_ h10
      have h12 : 0 ≤ (C + 2) * (bet (p + 1) k C * ((4 - C ^ 2) * (1 + (bet (p + 1) k C - bet p k C)) + C ^ 2)) :=
        mul_nonneg hC3.le (mul_nonneg h4 (add_nonneg (mul_nonneg hq (by linarith)) (by positivity)))
      have h13 : 0 ≤ (4 - C ^ 2) * (kap ((p : ℝ) + 1) C k - bet (p + 1) k C) := mul_nonneg hq (sub_nonneg.2 h11)
      have h14 : 0 ≤ (2 - C) * ((4 - C ^ 2) * bet (p + 1) k C) := mul_nonneg (by linarith) (mul_nonneg hq h4)
      have h15 : 0 ≤ ((p : ℝ) + 1) * C ^ 2 := by positivity
      have h16 := congrArg (fun t => (C + 2) * t) h1
      linarith
  · refine le_of_mul_le_mul_right ?_ h10
    have h12 : 0 ≤ (C + 2) * (bet (p + 1) k C * ((4 - C ^ 2) * (1 - (bet (p + 1) k C - bet p k C)))) :=
      mul_nonneg hC3.le (mul_nonneg h4 (mul_nonneg hq (by linarith)))
    have h16 := congrArg (fun t => (C + 2) * t) h1
    linarith

/-! ### The case `C ≥ 2` -/

/-- `κ_k ≤ β_k` for `C ≥ 2`. -/
theorem bet_ge_kap {m k : ℕ} (hk : k ≤ m) {C : ℝ} (hC : 2 ≤ C) : kap m C k ≤ bet m k C := by
  have hC0 : 0 < C := by linarith
  have hq : 0 ≤ C ^ 2 - 4 := by nlinarith
  rcases hk.eq_or_lt with h | h
  · rw [h, bet_top, kap_top]
  obtain ⟨p, rfl⟩ : ∃ p, m = p + 1 := ⟨m - 1, by omega⟩
  have hkp : k ≤ p := by omega
  have hkp' : (k : ℝ) ≤ p := Nat.cast_le.2 hkp
  have hk0 : (0 : ℝ) ≤ k := k.cast_nonneg
  have hp : (0 : ℝ) < (p : ℝ) + 1 := by positivity
  have h1 := bet_sub_kap_mul hkp hC0
  have h3 := (abs_le.1 (bet_succ_sub_le hkp hC0)).2
  have h4 := bet_nonneg hk hC0
  have h6 := bet_le hk hC0
  have h7 := kap_mul hp hC0 hk0 (by linarith)
  have h8 := zz_nonneg ((p : ℝ) + 1) C k
  push_cast at h6 ⊢
  have h10 : 0 < 2 * ((p : ℝ) + 1) * C ^ 2 + (4 - C ^ 2) * (bet (p + 1) k C + kap ((p : ℝ) + 1) C k) := by
    have h11 := mul_nonneg hq (by linarith : 0 ≤ (p : ℝ) + 1 - bet (p + 1) k C)
    have h12 := mul_nonneg hC0.le h8
    linarith
  have h11 : 0 ≤ bet (p + 1) k C * (C ^ 2 + (4 - C ^ 2) * (bet (p + 1) k C - bet p k C)) := by
    refine mul_nonneg h4 ?_
    have := mul_nonneg hq (by linarith : 0 ≤ 1 - (bet (p + 1) k C - bet p k C))
    linarith
  rw [← h1] at h11
  exact sub_nonneg.1 (nonneg_of_mul_nonneg_left h11 h10)

/-- `(C² - 4) κ ≤ C (C - 2) m`. -/
theorem bet_mul_kap_le {m C x : ℝ} (hm : 0 < m) (hC : 2 ≤ C) (hx : 0 ≤ x) (hxm : x ≤ m) :
    (C ^ 2 - 4) * kap m C x ≤ C * (C - 2) * m := by
  have hC0 : 0 < C := by linarith
  have h1 := kap_mul hm hC0 hx hxm
  have h2 := mul_le_mul_of_nonneg_left (zz_mem_of_two_le hm hC hx hxm).1 hC0.le
  linarith

/-- `κ/m` is increasing in `m`. -/
theorem bet_kap_mono {m C x : ℝ} (hm : 0 < m) (hC : 2 ≤ C) (hx : 0 ≤ x) (hxm : x ≤ m) :
    (m + 1) * kap m C x ≤ m * kap (m + 1) C x := by
  have hC0 : 0 < C := by linarith
  have h1 := kap_quad hm hC0 hx hxm
  have h2 := kap_quad (m := m + 1) (by linarith) hC0 hx (by linarith)
  have h3 := bet_mul_kap_le hm hC hx hxm
  have h4 := bet_mul_kap_le (m := m + 1) (by linarith) hC hx (by linarith)
  set u := kap m C x
  set v := kap (m + 1) C x
  have h5 : (m * v - (m + 1) * u) * (2 * (m * (m + 1)) * C ^ 2 - (C ^ 2 - 4) * (m * v + (m + 1) * u)) =
      C ^ 2 * x ^ 2 * (2 * m + 1) := by
    linear_combination m ^ 2 * h2 - (m + 1) ^ 2 * h1
  have h6 : 0 < 2 * (m * (m + 1)) * C ^ 2 - (C ^ 2 - 4) * (m * v + (m + 1) * u) := by
    have h7 := mul_le_mul_of_nonneg_left h4 hm.le
    have h8 := mul_le_mul_of_nonneg_left h3 (by linarith : 0 ≤ m + 1)
    have h9 : 0 < C * (m * (m + 1)) := by positivity
    linarith
  have h7 : 0 ≤ C ^ 2 * x ^ 2 * (2 * m + 1) := by positivity
  rw [← h5] at h7
  have := nonneg_of_mul_nonneg_left h7 h6
  linarith

/-- The algebra of the induction step for the upper bound: `b, b'` stand for `β` and `u, v` for `κ`, belonging to `M` and `M + 1`; the
hypotheses `e0` and `e1` on the factors `μ, μ'` are the cases `(C² - 4) u = 0` and `(C² - 4) u = C² M/2` of a linear inequality. -/
theorem bet_upper_aux {M C b b' u v D μ μ' : ℝ} (hM : 0 < M) (hC : 2 ≤ C) (hC4 : C ≤ 4) (hμ : 0 ≤ μ')
    (e0 : 2 * (M + 1) ≤ μ' * (2 * M + 1)) (e1 : 3 * (M + 1) ≤ μ' * (4 * M + 2 - μ * M)) (ih : b ≤ u * μ)
    (h1 : b' * ((2 * M + 1) * C ^ 2 - (C ^ 2 - 4) * b) = D)
    (h2 : 0 < (2 * M + 1) * C ^ 2 - (C ^ 2 - 4) * b)
    (h3 : (4 - C ^ 2) * v ^ 2 + 2 * (M + 1) * C ^ 2 * v = D)
    (hu : 0 ≤ u) (h4 : 0 ≤ v) (h5 : (C ^ 2 - 4) * u ≤ C * (C - 2) * M) (h6 : (M + 1) * u ≤ M * v) :
    b' ≤ v * μ' := by
  have hq : 0 ≤ C ^ 2 - 4 := by nlinarith
  have hC2 : 0 < C ^ 2 := by positivity
  have hx0 : 0 ≤ (C ^ 2 - 4) * u := mul_nonneg hq hu
  have hx1 : 2 * ((C ^ 2 - 4) * u) ≤ C ^ 2 * M := by
    have : 0 ≤ C * (4 - C) * M := mul_nonneg (mul_nonneg (by linarith) (by linarith)) hM.le
    linarith
  -- the linear inequality
  have h7 : 2 * (M + 1) * C ^ 2 * M - (M + 1) * ((C ^ 2 - 4) * u) ≤
      μ' * ((2 * M + 1) * C ^ 2 * M - μ * M * ((C ^ 2 - 4) * u)) := by
    refine le_of_mul_le_mul_left ?_ (mul_pos hC2 hM)
    have f1 := mul_le_mul_of_nonneg_left e0 (mul_nonneg (mul_pos hC2 hM).le (sub_nonneg.2 hx1))
    have f2 := mul_le_mul_of_nonneg_left e1 (mul_nonneg (mul_pos hC2 hM).le hx0)
    linarith
  have h8 : 2 * (M + 1) * C ^ 2 - (C ^ 2 - 4) * v ≤ μ' * ((2 * M + 1) * C ^ 2 - (C ^ 2 - 4) * b) := by
    refine le_of_mul_le_mul_left ?_ hM
    have f1 := mul_le_mul_of_nonneg_left h6 hq
    have f2 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left ih hq) (mul_nonneg hμ hM.le)
    linarith
  refine le_of_mul_le_mul_right ?_ h2
  rw [h1, ← h3]
  have h9 := mul_le_mul_of_nonneg_left h8 h4
  linarith

/-- The factor of the upper bound: `2`, `3/2`, and then `1 + 1/(2m - 3)`. -/
noncomputable def betMu (m : ℕ) : ℝ := if m ≤ 1 then 2 else if m ≤ 2 then 3 / 2 else 1 + 1 / (2 * (m : ℝ) - 3)

/-- `β_k ≤ κ_k μ_m` for `m ≥ 1` and `2 ≤ C ≤ 4`, by induction on `m`. -/
theorem bet_le_kap_mu {k : ℕ} {C : ℝ} (hC : 2 ≤ C) (hC4 : C ≤ 4) :
    ∀ m : ℕ, 1 ≤ m → k ≤ m → bet m k C ≤ kap m C k * betMu m := by
  have hC0 : 0 < C := by linarith
  have hk0 : (0 : ℝ) ≤ k := k.cast_nonneg
  intro m
  induction m with
  | zero => intro h; omega
  | succ m ih =>
    intro _ hk
    rcases hk.eq_or_lt with h | h
    · rw [h, kap_top, bet_top, zero_mul]
    have hkm : k ≤ m := by omega
    have hkm' : (k : ℝ) ≤ m := Nat.cast_le.2 hkm
    rcases Nat.eq_zero_or_pos m with h0 | h0
    · -- `m + 1 = 1`, `k = 0`:  `β = 1` and `κ = C/(C + 2)`
      subst h0
      obtain rfl : k = 0 := by omega
      have h1 := bet_succ_mul (le_refl 0) hC0
      rw [bet_top] at h1
      have h2 : bet (0 + 1) 0 C = 1 := by
        have h3 : C ^ 2 ≠ 0 := by positivity
        refine mul_right_cancel₀ h3 ?_
        push_cast at h1
        linarith
      rw [h2, Nat.cast_zero, kap_zero (by norm_num) hC0, betMu, ite_eq_left (by omega), div_mul_eq_mul_div, le_div_iff₀ (by linarith)]
      push_cast
      linarith
    · have hm0 : (0 : ℝ) < m := Nat.cast_pos.2 h0
      have step : ∀ {μ μ' : ℝ}, 0 ≤ μ' → 2 * ((m : ℝ) + 1) ≤ μ' * (2 * m + 1) →
          3 * ((m : ℝ) + 1) ≤ μ' * (4 * m + 2 - μ * m) → bet m k C ≤ kap m C k * μ →
          bet (m + 1) k C ≤ kap ((m + 1 : ℕ) : ℝ) C k * μ' := by
        intro μ μ' hμ e0 e1 h
        push_cast
        exact bet_upper_aux hm0 hC hC4 hμ e0 e1 h (bet_succ_mul hkm hC0) (bet_factor_pos hkm hC0)
          (kap_quad (by linarith) hC0 hk0 (by linarith)) (kap_nonneg hm0 hC0 hk0 hkm')
          (kap_nonneg (by linarith) hC0 hk0 (by linarith)) (bet_mul_kap_le hm0 hC hk0 hkm') (bet_kap_mono hm0 hC hk0 hkm')
      have h1 := ih h0 hkm
      rcases (by omega : m = 1 ∨ m = 2 ∨ 3 ≤ m) with h2 | h2 | h2
      · subst h2
        exact step (by norm_num [betMu]) (by norm_num [betMu]) (by norm_num [betMu]) h1
      · subst h2
        exact step (by norm_num [betMu]) (by norm_num [betMu]) (by norm_num [betMu]) h1
      · have hm3 : (3 : ℝ) ≤ m := by exact_mod_cast h2
        have h3 : 0 < 2 * (m : ℝ) - 3 := by linarith
        have h4 : 0 < 2 * (m : ℝ) - 1 := by linarith
        have e : betMu (m + 1) = 2 * m / (2 * (m : ℝ) - 1) := by
          rw [betMu, ite_eq_right (by omega), ite_eq_right (by omega)]
          push_cast
          have h5 : 2 * ((m : ℝ) + 1) - 3 ≠ 0 := by linarith
          have h6 := h4.ne'
          field_simp
          ring
        have e' : betMu m = (2 * m - 2) / (2 * (m : ℝ) - 3) := by
          rw [betMu, ite_eq_right (by omega), ite_eq_right (by omega)]
          have h6 := h3.ne'
          field_simp
          ring
        refine step ?_ ?_ ?_ h1
        · rw [e]; positivity
        · rw [e, div_mul_eq_mul_div, le_div_iff₀ h4]
          linarith
        · rw [e, e', div_mul_eq_mul_div, le_div_iff₀ h4]
          have h7 : 4 * (m : ℝ) + 2 - (2 * m - 2) / (2 * m - 3) * m = (6 * m ^ 2 - 6 * m - 6) / (2 * m - 3) := by
            rw [div_mul_eq_mul_div, eq_div_iff h3.ne', sub_mul, div_mul_cancel₀ _ h3.ne']
            ring
          rw [h7, ← mul_div_assoc, le_div_iff₀ h3]
          linarith

/-- **Comparison of `β_k` with `κ_k` for `2 ≤ C ≤ 4`.** -/
theorem bet_of_two_le {m k : ℕ} (hm : 2 ≤ m) (hk : k ≤ m) {C : ℝ} (hC : 2 ≤ C) (hC4 : C ≤ 4) :
    kap m C k ≤ bet m k C ∧ bet m k C ≤ kap m C k * (1 + 1 / (2 * (m : ℝ) - 3)) := by
  refine ⟨bet_ge_kap hk hC, (bet_le_kap_mu hC hC4 m (by omega) hk).trans ?_⟩
  refine mul_le_mul_of_nonneg_left ?_ (kap_nonneg (Nat.cast_pos.2 (by omega)) (by linarith) k.cast_nonneg (Nat.cast_le.2 hk))
  rcases (by omega : m = 2 ∨ 3 ≤ m) with h | h
  · subst h
    norm_num [betMu]
  · rw [betMu, ite_eq_right (by omega), ite_eq_right (by omega)]

end NR
