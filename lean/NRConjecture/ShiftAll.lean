module

public import NRConjecture.KernelNeg
public import NRConjecture.Shift

@[expose] public section

/-!
# Theorems 1.4 and 1.5 of the paper for every `n`: the exact range of the shifts

For `H ≥ -1` and `r > 0` let `C(r) = (H + 1 + r²)/r > 0` (`cc H r`).  The Fourier system of a constant sum is
`∑_j r_j^{n-1} G (n-1) k (C(r_j)) u_j^k = 0`, `1 ≤ k ≤ n - 1`, where `x_j = r_j u_j` (`fourier_system`).  Because `r C(r)` is increasing and
`C(r)/r` is nonincreasing, `|log C(r) - log C(s)| ≤ |log r - log s|`.  Hence `kernel_pos` implies the hypothesis of the paired Fejér test
(`regular_of_pair_test`) for `n ≥ 9`; for `n ≤ 8` the result is contained in `constOnCircle_iff_of_le_ten`.  Together with the examples for `H < -1`
(`Negative.lean`) this gives the exact range `H ≥ -1` for every `n ≥ 3`.
-/

open Finset

namespace NR

/-! ### Hyperbolic cosines -/

/-- `cosh x ≤ cosh y` if `|x| ≤ |y|`. -/
theorem shiftall_cosh_le {x y : ℝ} (h : |x| ≤ |y|) : Real.cosh x ≤ Real.cosh y := by
  have h1 : 1 ≤ Real.exp |x| := Real.one_le_exp (abs_nonneg x)
  have h2 : Real.exp |x| ≤ Real.exp |y| := Real.exp_le_exp.2 h
  have h3 : (Real.exp |x|)⁻¹ - (Real.exp |y|)⁻¹ ≤ Real.exp |y| - Real.exp |x| := by
    have h4 : 1 ≤ Real.exp |x| * Real.exp |y| := one_le_mul_of_one_le_of_one_le h1 (h1.trans h2)
    have h5 : (Real.exp |x|)⁻¹ - (Real.exp |y|)⁻¹ =
        (Real.exp |y| - Real.exp |x|) / (Real.exp |x| * Real.exp |y|) := by field_simp
    rw [h5]
    exact div_le_self (sub_nonneg.2 h2) h4
  rw [← Real.cosh_abs x, ← Real.cosh_abs y, Real.cosh_eq, Real.cosh_eq, Real.exp_neg, Real.exp_neg]
  linarith

/-- `cosh x > 1` if `x ≠ 0`. -/
theorem shiftall_one_lt_cosh {x : ℝ} (hx : x ≠ 0) : 1 < Real.cosh x := by
  have h1 := Real.add_one_lt_exp hx
  have h2 := Real.add_one_lt_exp (neg_ne_zero.2 hx)
  rw [Real.cosh_eq]
  linarith

/-! ### The pair kernel -/

/-- `C(r) > 0` for `H ≥ -1` and `r > 0`. -/
theorem shiftall_cc_pos {H r : ℝ} (hH : -1 ≤ H) (hr : 0 < r) : 0 < cc H r := by
  have h := pow_pos hr 2
  exact div_pos (by linarith) hr

/-- `|log C(r) - log C(s)| ≤ |log r - log s|` for `H ≥ -1`. -/
theorem shiftall_abs_log_cc_le {H r s : ℝ} (hH : -1 ≤ H) (hr : 0 < r) (hs : 0 < s) :
    |Real.log (cc H r) - Real.log (cc H s)| ≤ |Real.log r - Real.log s| := by
  wlog h : s ≤ r generalizing r s
  · rw [abs_sub_comm, abs_sub_comm (Real.log r)]
    exact this hs hr (le_of_not_ge h)
  have hcr := shiftall_cc_pos hH hr
  have hcs := shiftall_cc_pos hH hs
  have h2 : s ^ 2 ≤ r ^ 2 := pow_le_pow_left₀ hs.le h 2
  -- `r C(r)` is increasing
  have h3 : Real.log (s * cc H s) ≤ Real.log (r * cc H r) := by
    refine Real.log_le_log (mul_pos hs hcs) ?_
    rw [mul_cc H hs, mul_cc H hr]
    linarith
  -- `C(r)/r` is nonincreasing
  have h4 : Real.log (s * cc H r) ≤ Real.log (r * cc H s) := by
    refine Real.log_le_log (mul_pos hs hcr) (le_of_mul_le_mul_left ?_ (mul_pos hr hs))
    have e1 : r * s * (s * cc H r) = s ^ 2 * (H + 1 + r ^ 2) := by rw [← mul_cc H hr]; ring
    have e2 : r * s * (r * cc H s) = r ^ 2 * (H + 1 + s ^ 2) := by rw [← mul_cc H hs]; ring
    rw [e1, e2]
    nlinarith
  rw [Real.log_mul hs.ne' hcs.ne', Real.log_mul hr.ne' hcr.ne'] at h3
  rw [Real.log_mul hs.ne' hcr.ne', Real.log_mul hr.ne' hcs.ne'] at h4
  rw [abs_of_nonneg (sub_nonneg.2 (Real.log_le_log hs h)), abs_le]
  constructor <;> linarith

/-- `kernel_pos` without an order of `C` and `D`, and with a larger constant term. -/
theorem shiftall_kernel_pos {m : ℕ} (hm : 8 ≤ m) {C D l : ℝ} (hC : 0 < C) (hD : 0 < D) (hl : l ≠ 0)
    (h : |Real.log C - Real.log D| ≤ |l|) (θ : ℝ) :
    0 < Real.cosh (m * l) + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) *
      Real.cosh (Real.log (G m k C) - Real.log (G m k D)) * Real.cos (k * θ) := by
  have hsymm : ∀ a b : ℝ, Real.cosh (a - b) = Real.cosh (b - a) := fun a b => by
    rw [← Real.cosh_neg, neg_sub]
  have hcosh : Real.cosh (m * (Real.log C - Real.log D)) ≤ Real.cosh (m * l) := by
    refine shiftall_cosh_le ?_
    rw [abs_mul, abs_mul]
    exact mul_le_mul_of_nonneg_left h (abs_nonneg _)
  rcases lt_trichotomy C D with hCD | hCD | hCD
  · have h1 := kernel_pos hm hC hCD θ
    rw [Real.log_div hD.ne' hC.ne', mul_sub, hsymm, ← mul_sub,
      Finset.sum_congr rfl fun k _ => by rw [hsymm (Real.log (G m k D))]] at h1
    linarith
  · -- the Fejér kernel
    have hm0 : (m : ℝ) ≠ 0 := Nat.cast_ne_zero.2 (by omega)
    have h1 := fejer_nonneg (n := m + 1) (by omega) θ
    have h2 := shiftall_one_lt_cosh (mul_ne_zero hm0 hl)
    simp only [fejer, Nat.add_sub_cancel, Nat.cast_add_one] at h1
    simp only [hCD, sub_self, Real.cosh_zero, mul_one]
    linarith
  · have h1 := kernel_pos hm hD hCD θ
    rw [Real.log_div hC.ne' hD.ne'] at h1
    linarith

/-- The hypothesis of the paired Fejér test for the functions `r^m G m k (C(r))`, `H ≥ -1`, `m ≥ 8`. -/
theorem shiftall_pairV_pos {m : ℕ} (hm : 8 ≤ m) {H : ℝ} (hH : -1 ≤ H) {r s : ℝ} (hr : 0 < r) (hs : 0 < s)
    (hrs : r ≠ s) (θ : ℝ) :
    0 < pairV (m + 1) (fun r => r ^ m) (fun k r => r ^ m * G m k (cc H r)) r s θ := by
  have hcr := shiftall_cc_pos hH hr
  have hcs := shiftall_cc_pos hH hs
  have hl : Real.log r - Real.log s ≠ 0 := sub_ne_zero.2 fun h => hrs (Real.log_injOn_pos hr hs h)
  refine (shiftall_kernel_pos hm hcr hcs hl (shiftall_abs_log_cc_le hH hr hs) θ).trans_eq ?_
  have h1 : Real.cosh (m * (Real.log r - Real.log s)) = (r ^ m / s ^ m + s ^ m / r ^ m) / 2 := by
    rw [Real.cosh_eq, ← mul_neg, neg_sub, mul_sub, mul_sub, Real.exp_sub, Real.exp_sub, Real.exp_natCast_mul,
      Real.exp_natCast_mul, Real.exp_log hr, Real.exp_log hs]
  rw [pairV, h1, Nat.add_sub_cancel]
  congr 2
  refine Finset.sum_congr rfl fun k hk => ?_
  have hk' := (Finset.mem_Icc.1 hk).2
  rw [mul_div_cancel_left₀ _ (pow_pos hr m).ne', mul_div_cancel_left₀ _ (pow_pos hs m).ne',
    Real.log_div (G_pos hcr m k hk').ne' (G_pos hcs m k hk').ne', Nat.cast_add_one]

/-! ### The theorems -/

/-- **Theorem 1.4 of the paper, the positive part, for every `n ≥ 2`**: for `H ≥ -1` the potential is constant on the unit circle exactly
for the regular `n`-gons with centre `0`.  The points are not assumed to be distinct. -/
theorem constOnCircle_iff_of_ge_neg_one {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : -1 ≤ H) {x : Fin n → ℂ} (hx : x ≠ 0) :
    ConstOnCircle n H x ↔ IsRegularPolygon x := by
  rcases le_or_gt n 8 with hn' | hn'
  · exact constOnCircle_iff_of_le_ten hn (by omega) hH hx
  refine ⟨fun hc => ?_, fun h => h.constOnCircle H⟩
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have hm : 8 ≤ m := by omega
  refine regular_of_pair_test (A := Set.Ioi 0) hn (fun r hr => hr) (fun r => r ^ m) (fun k r => r ^ m * G m k (cc H r))
    (fun r hr => pow_pos hr m)
    (fun k _ hk r hr => mul_pos (pow_pos hr m) (G_pos (shiftall_cc_pos hH hr) m k (by omega)))
    (fun k _ _ => by rw [zero_pow (by omega), zero_mul])
    (fun r hr s hs hrs θ => shiftall_pairV_pos hm hH hr hs hrs θ) hx
    (fun j => (eq_or_ne (x j) 0).imp_right norm_pos_iff.2) fun k hk1 hk2 => ?_
  obtain ⟨l, rfl⟩ : ∃ l, k = l + 1 := ⟨k - 1, by omega⟩
  exact fourier_system rfl H x hc l (by omega)

/-- **Theorem 1.4 of the paper for every `n ≥ 3`: the exact range of the shifts.**  The potential is constant on the unit circle exactly
for the regular `n`-gons if and only if `H ≥ -1`. -/
theorem shift_range {n : ℕ} (hn : 3 ≤ n) {H : ℝ} :
    (∀ x : Fin n → ℂ, x ≠ 0 → (ConstOnCircle n H x ↔ IsRegularPolygon x)) ↔ -1 ≤ H :=
  ⟨shift_ge_of_forall hn, fun hH _ hx => constOnCircle_iff_of_ge_neg_one (by omega) hH hx⟩

/-- **Theorem 1.5 of the paper, the count and the last sentence, for every `n ≥ 3`.**  There are exactly `(n-1)!` solutions of every norm
`ρ > 0` modulo rotation if and only if `H ≥ -1`. -/
theorem shift_card_iff {n : ℕ} (hn : 3 ≤ n) (H : ℝ) :
    (∀ ρ : ℝ, 0 < ρ → Nat.card (Quotient (rotSetoid n H ρ)) = (n - 1).factorial) ↔ -1 ≤ H :=
  ⟨shift_ge_of_card hn, fun hH _ hρ =>
    shift_card_of_forall (by omega) (fun _ hx => constOnCircle_iff_of_ge_neg_one (by omega) hH hx) hρ⟩

end NR
