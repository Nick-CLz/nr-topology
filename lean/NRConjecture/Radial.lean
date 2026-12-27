module

public import NRConjecture.PowerSums

@[expose] public section

/-!
# The radial polynomials and the Fourier system

`G m k C` is the coefficient of `v^k` in `(C + v + 1/v)^m`.  If `∑_j (H + |z - x_j|^2)^m` is constant on
the unit circle, then `∑_j r_j^m G m k (C_j) u_j^k = 0` for `1 ≤ k ≤ m`, where `x_j = r_j u_j` and
`C_j = (H + 1 + r_j^2) / r_j`.
-/

open Finset ComplexConjugate

namespace NR

/-! ### Part A. The radial polynomials -/

/-- `G m k C` is the coefficient of `v^k` (`k ≥ 0`) in `(C + v + 1/v)^m`. -/
noncomputable def G : ℕ → ℕ → ℝ → ℝ
  | 0, 0, _ => 1
  | 0, _ + 1, _ => 0
  | m + 1, 0, C => C * G m 0 C + 2 * G m 1 C
  | m + 1, k + 1, C => C * G m (k + 1) C + G m k C + G m (k + 2) C

theorem G_zero_zero (C : ℝ) : G 0 0 C = 1 := rfl

theorem G_zero_succ (k : ℕ) (C : ℝ) : G 0 (k + 1) C = 0 := rfl

theorem G_succ_zero (m : ℕ) (C : ℝ) : G (m + 1) 0 C = C * G m 0 C + 2 * G m 1 C := rfl

theorem G_succ_succ (m k : ℕ) (C : ℝ) :
    G (m + 1) (k + 1) C = C * G m (k + 1) C + G m k C + G m (k + 2) C := rfl

/-- A1. -/
theorem G_nonneg {C : ℝ} (hC : 0 ≤ C) (m : ℕ) : ∀ k : ℕ, 0 ≤ G m k C := by
  induction m with
  | zero =>
    intro k
    cases k with
    | zero => rw [G_zero_zero]; exact zero_le_one
    | succ k => exact (G_zero_succ k C).ge
  | succ m ih =>
    intro k
    cases k with
    | zero =>
      rw [G_succ_zero]
      exact add_nonneg (mul_nonneg hC (ih 0)) (mul_nonneg zero_le_two (ih 1))
    | succ k =>
      rw [G_succ_succ]
      exact add_nonneg (add_nonneg (mul_nonneg hC (ih (k + 1))) (ih k)) (ih (k + 2))

/-- A2. -/
theorem G_pos {C : ℝ} (hC : 0 < C) (m : ℕ) : ∀ k : ℕ, k ≤ m → 0 < G m k C := by
  induction m with
  | zero =>
    intro k hk
    obtain rfl : k = 0 := by omega
    rw [G_zero_zero]; exact zero_lt_one
  | succ m ih =>
    intro k hk
    cases k with
    | zero =>
      rw [G_succ_zero]
      exact add_pos_of_pos_of_nonneg (mul_pos hC (ih 0 (Nat.zero_le m)))
        (mul_nonneg zero_le_two (G_nonneg hC.le m 1))
    | succ k =>
      rw [G_succ_succ]
      have h1 : 0 < G m k C := ih k (by omega)
      have h2 := mul_nonneg hC.le (G_nonneg hC.le m (k + 1))
      have h3 := G_nonneg hC.le m (k + 2)
      linarith

/-- A3. -/
theorem G_eq_zero (C : ℝ) (m : ℕ) : ∀ k : ℕ, m < k → G m k C = 0 := by
  induction m with
  | zero =>
    intro k hk
    cases k with
    | zero => omega
    | succ k => exact G_zero_succ k C
  | succ m ih =>
    intro k hk
    cases k with
    | zero => omega
    | succ k =>
      rw [G_succ_succ, ih (k + 1) (by omega), ih k (by omega), ih (k + 2) (by omega)]
      ring

/-- A4.  (Not needed in this file; the other part needs it.) -/
theorem G_self (C : ℝ) (m : ℕ) : G m m C = 1 := by
  induction m with
  | zero => exact G_zero_zero C
  | succ m ih =>
    rw [G_succ_succ, ih, G_eq_zero C m (m + 1) (by omega), G_eq_zero C m (m + 2) (by omega)]
    ring

/-- A5.  Scaling comparison. -/
theorem G_scale_le {r s c d : ℝ} (hs : 0 ≤ s) (hsr : s ≤ r) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (h : s * c ≤ r * d) (m : ℕ) : ∀ k : ℕ, s ^ m * G m k c ≤ r ^ m * G m k d := by
  have hr : 0 ≤ r := hs.trans hsr
  induction m with
  | zero =>
    intro k
    cases k with
    | zero => rw [G_zero_zero, G_zero_zero, pow_zero, pow_zero]
    | succ k => rw [G_zero_succ, G_zero_succ, pow_zero, pow_zero]
  | succ m ih =>
    intro k
    have nn : ∀ k, 0 ≤ s ^ m * G m k c := fun k =>
      mul_nonneg (pow_nonneg hs m) (G_nonneg hc m k)
    cases k with
    | zero =>
      have e1 : s ^ (m + 1) * G (m + 1) 0 c =
          s * c * (s ^ m * G m 0 c) + 2 * (s * (s ^ m * G m 1 c)) := by
        rw [G_succ_zero]; ring
      have e2 : r ^ (m + 1) * G (m + 1) 0 d =
          r * d * (r ^ m * G m 0 d) + 2 * (r * (r ^ m * G m 1 d)) := by
        rw [G_succ_zero]; ring
      have h1 := mul_le_mul h (ih 0) (nn 0) (mul_nonneg hr hd)
      have h2 := mul_le_mul hsr (ih 1) (nn 1) hr
      rw [e1, e2]; linarith
    | succ k =>
      have e1 : s ^ (m + 1) * G (m + 1) (k + 1) c = s * c * (s ^ m * G m (k + 1) c)
          + s * (s ^ m * G m k c) + s * (s ^ m * G m (k + 2) c) := by
        rw [G_succ_succ]; ring
      have e2 : r ^ (m + 1) * G (m + 1) (k + 1) d = r * d * (r ^ m * G m (k + 1) d)
          + r * (r ^ m * G m k d) + r * (r ^ m * G m (k + 2) d) := by
        rw [G_succ_succ]; ring
      have h1 := mul_le_mul h (ih (k + 1)) (nn (k + 1)) (mul_nonneg hr hd)
      have h2 := mul_le_mul hsr (ih k) (nn k) hr
      have h3 := mul_le_mul hsr (ih (k + 2)) (nn (k + 2)) hr
      rw [e1, e2]; linarith

/-- A6.  Strict scaling comparison for `k = 0` and exponent `m + 1`. -/
theorem G_scale_lt {r s c d : ℝ} (hs : 0 ≤ s) (hsr : s < r) (hc : 0 ≤ c) (hd : 0 < d)
    (h : s * c < r * d) (m : ℕ) :
    s ^ (m + 1) * G (m + 1) 0 c < r ^ (m + 1) * G (m + 1) 0 d := by
  have hr : 0 < r := hs.trans_lt hsr
  have hle := G_scale_le hs hsr.le hc hd.le h.le m
  have e1 : s ^ (m + 1) * G (m + 1) 0 c =
      s * c * (s ^ m * G m 0 c) + 2 * (s * (s ^ m * G m 1 c)) := by
    rw [G_succ_zero]; ring
  have e2 : r ^ (m + 1) * G (m + 1) 0 d =
      r * d * (r ^ m * G m 0 d) + 2 * (r * (r ^ m * G m 1 d)) := by
    rw [G_succ_zero]; ring
  have hpos : 0 < r ^ m * G m 0 d := mul_pos (pow_pos hr m) (G_pos hd m 0 (Nat.zero_le m))
  have h1 : s * c * (s ^ m * G m 0 c) ≤ s * c * (r ^ m * G m 0 d) :=
    mul_le_mul_of_nonneg_left (hle 0) (mul_nonneg hs hc)
  have h2 : s * c * (r ^ m * G m 0 d) < r * d * (r ^ m * G m 0 d) :=
    mul_lt_mul_of_pos_right h hpos
  have h3 := mul_le_mul hsr.le (hle 1)
    (mul_nonneg (pow_nonneg hs m) (G_nonneg hc m 1)) hr.le
  rw [e1, e2]; linarith

/-! ### Part B. From the circle to the Fourier system -/

/-- B1. -/
theorem laurent_step (v v' : ℂ) (h : v * v' = 1) (g : ℕ → ℂ) (N : ℕ) :
    (v + v') * (g 0 + ∑ k ∈ range N, g (k + 1) * (v ^ (k + 1) + v' ^ (k + 1))) =
      2 * g 1 + ∑ k ∈ range N, (g k + g (k + 2)) * (v ^ (k + 1) + v' ^ (k + 1))
        + g N * (v ^ (N + 1) + v' ^ (N + 1)) - g (N + 1) * (v ^ N + v' ^ N) := by
  induction N with
  | zero =>
    rw [Finset.sum_range_zero, Finset.sum_range_zero]
    ring
  | succ N ih =>
    rw [Finset.sum_range_succ, Finset.sum_range_succ]
    linear_combination ih + g (N + 1) * (v ^ N + v' ^ N) * h

/-- B2. -/
theorem pow_expand (v v' : ℂ) (h : v * v' = 1) (C : ℝ) (m : ℕ) : ∀ N : ℕ, m ≤ N →
    ((C : ℂ) + v + v') ^ m = (G m 0 C : ℂ) +
      ∑ k ∈ range N, (G m (k + 1) C : ℂ) * (v ^ (k + 1) + v' ^ (k + 1)) := by
  induction m with
  | zero =>
    intro N _
    have h0 : ∑ k ∈ range N, (G 0 (k + 1) C : ℂ) * (v ^ (k + 1) + v' ^ (k + 1)) = 0 :=
      Finset.sum_eq_zero fun k _ => by rw [G_zero_succ, Complex.ofReal_zero, zero_mul]
    rw [h0, G_zero_zero, pow_zero, Complex.ofReal_one, add_zero]
  | succ m ih =>
    intro N hN
    have h1 := laurent_step v v' h (fun k => (G m k C : ℂ)) N
    have h2 : G m N C = 0 := G_eq_zero C m N (by omega)
    have h3 : G m (N + 1) C = 0 := G_eq_zero C m (N + 1) (by omega)
    simp only [h2, h3, Complex.ofReal_zero, zero_mul, add_zero, sub_zero] at h1
    have h4 : ∑ k ∈ range N, (G (m + 1) (k + 1) C : ℂ) * (v ^ (k + 1) + v' ^ (k + 1)) =
        (C : ℂ) * ∑ k ∈ range N, (G m (k + 1) C : ℂ) * (v ^ (k + 1) + v' ^ (k + 1)) +
        ∑ k ∈ range N, ((G m k C : ℂ) + (G m (k + 2) C : ℂ)) *
          (v ^ (k + 1) + v' ^ (k + 1)) := by
      rw [Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [G_succ_succ]; push_cast; ring
    rw [pow_succ, ih N (by omega), h4, G_succ_zero]
    push_cast
    linear_combination h1

/-- unit vector in the direction of `x` (`0` for `x = 0`) -/
noncomputable def dir (x : ℂ) : ℂ := x / (‖x‖ : ℂ)

/-- the variable `C = (H + 1 + r^2) / r` of the radial polynomials, `r > 0` the modulus -/
noncomputable def cc (H r : ℝ) : ℝ := (H + 1 + r ^ 2) / r

/-- B3. -/
theorem mul_cc (H : ℝ) {r : ℝ} (hr : 0 < r) : r * cc H r = H + 1 + r ^ 2 := by
  unfold cc
  field_simp

/-- B3. -/
theorem norm_mul_dir (x : ℂ) : (‖x‖ : ℂ) * dir x = x := by
  rcases eq_or_ne x 0 with rfl | hx
  · simp [dir]
  · have h : (‖x‖ : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 (norm_ne_zero_iff.2 hx)
    unfold dir
    field_simp

/-- B3. -/
theorem dir_mul_conj {x : ℂ} (hx : x ≠ 0) : dir x * conj (dir x) = 1 := by
  have h : (‖x‖ : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 (norm_ne_zero_iff.2 hx)
  have h1 : x * conj x = (‖x‖ : ℂ) ^ 2 := by
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, Complex.ofReal_pow]
  unfold dir
  rw [map_div₀, Complex.conj_ofReal, div_mul_div_comm, h1, ← sq, div_self (pow_ne_zero 2 h)]

/-- B4.  `H + |z - x|^2 = |x| (C - z ū - z̄ u)` for `|z| = 1`, `x = |x| u ≠ 0`. -/
theorem point_identity (H : ℝ) {x z : ℂ} (hx : x ≠ 0) (hz : z * conj z = 1) :
    ((H + Complex.normSq (z - x) : ℝ) : ℂ) =
      (‖x‖ : ℂ) * ((cc H ‖x‖ : ℂ) + -(z * conj (dir x)) + -(conj z * dir x)) := by
  have hr : 0 < ‖x‖ := norm_pos_iff.2 hx
  have h1 : (‖x‖ : ℂ) * (cc H ‖x‖ : ℂ) = (H : ℂ) + 1 + (‖x‖ : ℂ) ^ 2 := by
    exact_mod_cast mul_cc H hr
  have h2 := norm_mul_dir x
  have h3 : (‖x‖ : ℂ) * conj (dir x) = conj x := by
    rw [← Complex.conj_ofReal, ← map_mul, h2]
  have h4 : x * conj x = (‖x‖ : ℂ) ^ 2 := by
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, Complex.ofReal_pow]
  rw [Complex.ofReal_add, ← Complex.mul_conj, map_sub]
  linear_combination hz + h4 - h1 + z * h3 + conj z * h2

/-- B5.  Contribution of one point, as a trigonometric polynomial on the unit circle. -/
theorem point_expand (m : ℕ) (H : ℝ) (x : ℂ) : ∃ c₀ : ℂ, ∀ z : ℂ, z * conj z = 1 →
    (((H + Complex.normSq (z - x)) ^ m : ℝ) : ℂ) = c₀ + ∑ k ∈ range m,
      ((‖x‖ ^ m * G m (k + 1) (cc H ‖x‖) : ℝ) : ℂ) * ((-1) ^ (k + 1) *
        (z ^ (k + 1) * conj (dir x) ^ (k + 1) + conj z ^ (k + 1) * dir x ^ (k + 1))) := by
  rcases eq_or_ne x 0 with rfl | hx
  · refine ⟨(((H + 1) ^ m : ℝ) : ℂ), fun z hz => ?_⟩
    have hz1 : Complex.normSq z = 1 := by
      rw [Complex.mul_conj] at hz
      exact_mod_cast hz
    rw [sub_zero, hz1, Finset.sum_eq_zero, add_zero]
    intro k hk
    have hm : m ≠ 0 := by
      rintro rfl
      simp at hk
    rw [norm_zero, zero_pow hm, zero_mul, Complex.ofReal_zero, zero_mul]
  · refine ⟨((‖x‖ ^ m * G m 0 (cc H ‖x‖) : ℝ) : ℂ), fun z hz => ?_⟩
    have hv : -(z * conj (dir x)) * -(conj z * dir x) = 1 := by
      linear_combination dir x * conj (dir x) * hz + dir_mul_conj hx
    rw [Complex.ofReal_pow, point_identity H hx hz, mul_pow, pow_expand _ _ hv _ m m le_rfl,
      mul_add, Finset.mul_sum]
    congr 1
    · push_cast; ring
    · refine Finset.sum_congr rfl fun k _ => ?_
      rw [neg_pow (z * conj (dir x)), neg_pow (conj z * dir x), mul_pow, mul_pow]
      push_cast; ring

/-- B6.  The unit circle is infinite. -/
theorem infinite_unit_circle : {z : ℂ | z * conj z = 1}.Infinite := by
  refine Set.infinite_of_injective_forall_mem
    (f := fun t : ℕ => (⟨1 / ((t : ℝ) + 1), Real.sqrt (1 - (1 / ((t : ℝ) + 1)) ^ 2)⟩ : ℂ)) ?_ ?_
  · intro a b hab
    have h1 : (1 : ℝ) / ((a : ℝ) + 1) = 1 / ((b : ℝ) + 1) := congrArg Complex.re hab
    have ha : (0 : ℝ) < (a : ℝ) + 1 := by positivity
    have hb : (0 : ℝ) < (b : ℝ) + 1 := by positivity
    rw [div_eq_div_iff ha.ne' hb.ne'] at h1
    have h2 : (a : ℝ) = b := by linarith
    exact_mod_cast h2
  · intro t
    have ht : (0 : ℝ) < (t : ℝ) + 1 := by positivity
    have h1 : 1 / ((t : ℝ) + 1) ≤ 1 := by
      rw [div_le_one ht]
      have : (0 : ℝ) ≤ t := Nat.cast_nonneg t
      linarith
    have h0 : 0 ≤ 1 / ((t : ℝ) + 1) := by positivity
    have h2 : 0 ≤ 1 - (1 / ((t : ℝ) + 1)) ^ 2 := by nlinarith
    show _ * _ = (1 : ℂ)
    rw [Complex.mul_conj, Complex.normSq_mk, Real.mul_self_sqrt h2]
    push_cast
    ring

open Polynomial in
/-- B7.  A trigonometric polynomial that is constant on the unit circle has no terms `z̄^k`,
`1 ≤ k ≤ m`. -/
theorem trig_coeff_eq_zero (m : ℕ) (a b : ℕ → ℂ) (c : ℂ)
    (h : ∀ z : ℂ, z * conj z = 1 →
      ∑ k ∈ range m, (a k * z ^ (k + 1) + b k * conj z ^ (k + 1)) = c) :
    ∀ k : ℕ, k < m → b k = 0 := by
  obtain ⟨p, hp⟩ : ∃ p : ℂ[X], p = ∑ k ∈ range m,
      (C (a k) * X ^ (m + (k + 1)) + C (b k) * X ^ (m - (k + 1))) - C c * X ^ m := ⟨_, rfl⟩
  have hroot : ∀ z : ℂ, z * conj z = 1 → p.eval z = 0 := by
    intro z hz
    have h1 : ∀ k ∈ range m, a k * z ^ (m + (k + 1)) + b k * z ^ (m - (k + 1)) =
        z ^ m * (a k * z ^ (k + 1) + b k * conj z ^ (k + 1)) := by
      intro k hk
      have hk' : k + 1 ≤ m := Finset.mem_range.1 hk
      have h2 : z ^ m = z ^ (m - (k + 1)) * z ^ (k + 1) := by rw [← pow_add, Nat.sub_add_cancel hk']
      have h3 : z ^ (k + 1) * conj z ^ (k + 1) = 1 := by rw [← mul_pow, hz, one_pow]
      rw [pow_add, h2]
      linear_combination (-(b k * z ^ (m - (k + 1)))) * h3
    rw [hp]
    simp only [eval_sub, eval_finsetSum, eval_add, eval_mul, eval_C, eval_pow, eval_X]
    rw [Finset.sum_congr rfl h1, ← Finset.mul_sum, h z hz]
    ring
  have hp0 : p = 0 :=
    eq_zero_of_infinite_isRoot p (infinite_unit_circle.mono fun z hz => hroot z hz)
  intro k hk
  have h1 : p.coeff (m - (k + 1)) = 0 := by rw [hp0, coeff_zero]
  rw [hp, coeff_sub, finsetSum_coeff, coeff_C_mul, coeff_X_pow, ite_eq_right (by omega), mul_zero,
    sub_zero, Finset.sum_eq_single k] at h1
  · rw [coeff_add, coeff_C_mul, coeff_C_mul, coeff_X_pow, coeff_X_pow, ite_eq_right (by omega),
      ite_eq_left rfl] at h1
    simpa using h1
  · intro l hl hlk
    have hl' : l < m := Finset.mem_range.1 hl
    rw [coeff_add, coeff_C_mul, coeff_C_mul, coeff_X_pow, coeff_X_pow, ite_eq_right (by omega),
      ite_eq_right (by omega)]
    ring
  · intro h2
    exact absurd (Finset.mem_range.2 hk) h2

/-- B8.  **Step (1).** The Fourier system. -/
theorem fourier_system {n m : ℕ} (hn : n = m + 1) (H : ℝ) (x : Fin n → ℂ)
    (hc : ConstOnCircle n H x) : ∀ k : ℕ, k < m →
      ∑ j, ((‖x j‖ ^ m * G m (k + 1) (cc H ‖x j‖) : ℝ) : ℂ) * dir (x j) ^ (k + 1) = 0 := by
  obtain ⟨c, hc⟩ := hc
  choose c₀ h₀ using fun j => point_expand m H (x j)
  have key := trig_coeff_eq_zero m
    (fun k => (-1) ^ (k + 1) *
      ∑ j, ((‖x j‖ ^ m * G m (k + 1) (cc H ‖x j‖) : ℝ) : ℂ) * conj (dir (x j)) ^ (k + 1))
    (fun k => (-1) ^ (k + 1) *
      ∑ j, ((‖x j‖ ^ m * G m (k + 1) (cc H ‖x j‖) : ℝ) : ℂ) * dir (x j) ^ (k + 1))
    ((c : ℂ) - ∑ j, c₀ j) ?_
  · intro k hk
    exact (mul_eq_zero.1 (key k hk)).resolve_left (pow_ne_zero _ (neg_ne_zero.2 one_ne_zero))
  · intro z hz
    have hz1 : Complex.normSq z = 1 := by
      rw [Complex.mul_conj] at hz
      exact_mod_cast hz
    have h1 : ((potential n H x z : ℝ) : ℂ) = c := by rw [hc z hz1]
    have hm : n - 1 = m := by omega
    rw [potential, Complex.ofReal_sum, hm,
      Finset.sum_congr rfl (fun j _ => h₀ j z hz), Finset.sum_add_distrib] at h1
    rw [← h1, add_sub_cancel_left, Finset.sum_comm]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Finset.mul_sum, Finset.mul_sum, Finset.sum_mul, Finset.sum_mul,
      ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun j _ => by ring

end NR
