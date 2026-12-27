module

public import NRConjecture.Reduction

@[expose] public section

/-!
# The finite part of Proposition 8.5(i): a polynomial lower bound of the kernel

`KernelPos n v` (see `Reduction.lean`) is reduced to finitely many polynomial inequalities in `c = cos θ`:
the hyperbolic cosines are replaced by Taylor polynomials with an exact comparison of the tails (`cosh_tail`),
and the negative parts of the numbers `T k = cos kθ` by polynomial majorants (`Maj`).
-/

open Finset ComplexConjugate

namespace NR.Finite

/-! ### Fejer kernels -/

theorem re_pow_mul_conj_pow {η : ℂ} (hη : Complex.normSq η = 1) {j N : ℕ} (hj : j ≤ N) :
    (η ^ j * conj (η ^ N)).re = (η ^ (N - j)).re := by
  have h1 : η ^ N = η ^ (N - j) * η ^ j := by rw [← pow_add, Nat.sub_add_cancel hj]
  have h2 : η ^ j * conj (η ^ j) = 1 := by
    rw [Complex.mul_conj, map_pow, hη, one_pow, Complex.ofReal_one]
  have h3 : η ^ j * conj (η ^ N) = conj (η ^ (N - j)) := by
    rw [h1, map_mul]
    linear_combination conj (η ^ (N - j)) * h2
  rw [h3, Complex.conj_re]

theorem fejer_eq {η : ℂ} (hη : Complex.normSq η = 1) (N : ℕ) :
    Complex.normSq (∑ j ∈ range N, η ^ j) = N + 2 * ∑ k ∈ Ico 1 N, ((N : ℝ) - k) * (η ^ k).re := by
  induction N with
  | zero => simp
  | succ N ih =>
    have h1 : ((∑ j ∈ range N, η ^ j) * conj (η ^ N)).re = ∑ k ∈ Ico 1 (N + 1), (η ^ k).re := by
      rw [sum_mul, Complex.re_sum]
      refine sum_nbij' (fun j => N - j) (fun k => N - k) ?_ ?_ ?_ ?_ ?_
      · intro j hj; simp only [mem_range, mem_Ico] at *; omega
      · intro k hk; simp only [mem_range, mem_Ico] at *; omega
      · intro j hj; simp only [mem_range] at *; omega
      · intro k hk; simp only [mem_Ico] at *; omega
      · intro j hj; exact re_pow_mul_conj_pow hη (mem_range.1 hj).le
    rw [sum_range_succ, Complex.normSq_add, ih, h1, map_pow, hη, one_pow]
    rcases Nat.eq_zero_or_pos N with h0 | h0
    · subst h0; simp
    · have h2 : ∑ k ∈ Ico 1 (N + 1), (((N + 1 : ℕ) : ℝ) - k) * (η ^ k).re =
          ∑ k ∈ Ico 1 N, ((N : ℝ) - k) * (η ^ k).re + ∑ k ∈ Ico 1 (N + 1), (η ^ k).re := by
        rw [sum_Ico_succ_top h0, sum_Ico_succ_top h0, ← add_assoc, ← sum_add_distrib]
        congr 1
        · refine sum_congr rfl fun k _ => ?_
          push_cast; ring
        · push_cast; ring
      rw [h2]
      push_cast
      ring

theorem fejer_nonneg {η : ℂ} (hη : Complex.normSq η = 1) (N : ℕ) :
    0 ≤ (N : ℝ) + 2 * ∑ k ∈ Ico 1 N, ((N : ℝ) - k) * (η ^ k).re := by
  rw [← fejer_eq hη]; exact Complex.normSq_nonneg _

/-! ### Tails of the cosh series -/

theorem cosh_tail {m v : ℝ} (τ : ℝ) (hv : 0 ≤ v) (hvm : v ≤ m) (I : ℕ) :
    m ^ (2 * I) * (Real.cosh (v * τ) - ∑ i ∈ range I, (v * τ) ^ (2 * i) / ((2 * i).factorial : ℝ)) ≤
      v ^ (2 * I) * (Real.cosh (m * τ) - ∑ i ∈ range I, (m * τ) ^ (2 * i) / ((2 * i).factorial : ℝ)) := by
  have hs : ∀ y : ℝ, HasSum (fun i : ℕ => y ^ (2 * (i + I)) / ((2 * (i + I)).factorial : ℝ))
      (Real.cosh y - ∑ i ∈ range I, y ^ (2 * i) / ((2 * i).factorial : ℝ)) := fun y =>
    (hasSum_nat_add_iff' (f := fun i : ℕ => y ^ (2 * i) / ((2 * i).factorial : ℝ)) I).2 (Real.hasSum_cosh y)
  refine hasSum_le (fun i => ?_) ((hs (v * τ)).mul_left (m ^ (2 * I))) ((hs (m * τ)).mul_left (v ^ (2 * I)))
  have h1 : (v * τ) ^ (2 * (i + I)) = v ^ (2 * I) * (v ^ (2 * i) * τ ^ (2 * (i + I))) := by ring
  have h2 : (m * τ) ^ (2 * (i + I)) = m ^ (2 * I) * (m ^ (2 * i) * τ ^ (2 * (i + I))) := by ring
  rw [h1, h2]
  have h3 : v ^ (2 * i) ≤ m ^ (2 * i) := pow_le_pow_left₀ hv hvm _
  have h4 : 0 ≤ τ ^ (2 * (i + I)) := (even_two_mul (i + I)).pow_nonneg τ
  have h5 : (0 : ℝ) < ((2 * (i + I)).factorial : ℝ) := by positivity
  have h6 : 0 ≤ v ^ (2 * I) * m ^ (2 * I) := mul_nonneg (pow_nonneg hv _) (pow_nonneg (hv.trans hvm) _)
  rw [← mul_div_assoc, ← mul_div_assoc]
  apply div_le_div_of_nonneg_right _ h5.le
  have h7 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right h3 h4) h6
  linarith

theorem cosh_ge (y : ℝ) (I : ℕ) :
    ∑ i ∈ range I, y ^ (2 * i) / ((2 * i).factorial : ℝ) ≤ Real.cosh y :=
  sum_le_hasSum (range I) (fun i _ => div_nonneg ((even_two_mul i).pow_nonneg y) (Nat.cast_nonneg _))
    (Real.hasSum_cosh y)

theorem sum_range_split (I : ℕ) (hI : 2 ≤ I) (y : ℝ) :
    ∑ i ∈ range I, y ^ (2 * i) / ((2 * i).factorial : ℝ) =
      1 + y ^ 2 / 2 + ∑ i ∈ Ico 2 I, y ^ (2 * i) / ((2 * i).factorial : ℝ) := by
  rw [range_eq_Ico, ← sum_Ico_consecutive _ (Nat.zero_le 2) hI]
  congr 1
  simp [sum_range_succ, Nat.factorial]

/-! ### The kernel and its polynomial lower bound -/

/-- weighted sum `∑_{k=1}^{n-1} (1 - k/n) a_k` -/
noncomputable def S (n : ℕ) (a : ℕ → ℝ) : ℝ := ∑ k ∈ Ico 1 n, (1 - (k : ℝ) / n) * a k

/-- The number `P_i = m^(2i) - 2 ∑ c_k v_k^(2i) N_k`, `m = n - 1`. -/
noncomputable def P (n : ℕ) (v N : ℕ → ℝ) (i : ℕ) : ℝ :=
  ((n : ℝ) - 1) ^ (2 * i) - 2 * S n fun k => v k ^ (2 * i) * N k

theorem kernel_reduce {n : ℕ} (hn : 2 ≤ n) {v : ℕ → ℝ} (hv0 : ∀ k ∈ Ico 1 n, 0 ≤ v k)
    (hvm : ∀ k ∈ Ico 1 n, v k ≤ (n : ℝ) - 1) {τ : ℝ} {T N M : ℕ → ℝ}
    (hN0 : ∀ k ∈ Ico 1 n, 0 ≤ N k) (hN1 : ∀ k ∈ Ico 1 n, -T k ≤ N k)
    (hM : ∀ k ∈ Ico 1 n, 2 + v k ^ 2 * τ ^ 2 ≤ M k ∧ M k ≤ 2 * Real.cosh (v k * τ))
    {I : ℕ} (hI : 2 ≤ I) (hP : 0 ≤ P n v N I) :
    (1 + 2 * S n T) + τ ^ 2 / 2 * (((n : ℝ) - 1) ^ 2 + 2 * S n fun k => v k ^ 2 * T k)
      + ∑ i ∈ Ico 2 (I + 1), τ ^ (2 * i) / ((2 * i).factorial : ℝ) * P n v N i
      ≤ Real.cosh (((n : ℝ) - 1) * τ) + S n fun k => M k * T k := by
  have hn1 : (2 : ℝ) ≤ n := by exact_mod_cast hn
  have hm : (0 : ℝ) < (n : ℝ) - 1 := by linarith
  set m : ℝ := (n : ℝ) - 1 with hmdef
  obtain ⟨G, hG⟩ : ∃ G : ℝ, G = Real.cosh (m * τ) -
    ∑ i ∈ range I, (m * τ) ^ (2 * i) / ((2 * i).factorial : ℝ) := ⟨_, rfl⟩
  have hG1 : m ^ (2 * I) * (τ ^ (2 * I) / ((2 * I).factorial : ℝ)) ≤ G := by
    have h1 := cosh_ge (m * τ) (I + 1)
    rw [sum_range_succ, mul_pow] at h1
    rw [hG, ← mul_div_assoc]
    linarith
  have hm8 : 0 < m ^ (2 * I) := pow_pos hm _
  have hc : ∀ k ∈ Ico 1 n, 0 ≤ 1 - (k : ℝ) / n := by
    intro k hk
    have h1 : (k : ℝ) ≤ n := by exact_mod_cast (mem_Ico.1 hk).2.le
    rw [sub_nonneg, div_le_one (by linarith)]
    exact h1
  -- termwise bound
  have hterm : ∀ k ∈ Ico 1 n, (1 - (k : ℝ) / n) *
      (2 * T k + τ ^ 2 * (v k ^ 2 * T k) - 2 * ((∑ i ∈ Ico 2 I, τ ^ (2 * i) / ((2 * i).factorial : ℝ) *
        (v k ^ (2 * i) * N k)) + G / m ^ (2 * I) * (v k ^ (2 * I) * N k))) ≤
      (1 - (k : ℝ) / n) * (M k * T k) := by
    intro k hk
    apply mul_le_mul_of_nonneg_left _ (hc k hk)
    obtain ⟨h1, h2⟩ := hM k hk
    have h3 := cosh_tail τ (hv0 k hk) (hvm k hk) I
    rw [← hG] at h3
    have h4 : Real.cosh (v k * τ) - ∑ i ∈ range I, (v k * τ) ^ (2 * i) / ((2 * i).factorial : ℝ)
        ≤ v k ^ (2 * I) * (G / m ^ (2 * I)) := by
      rw [← mul_div_assoc, le_div_iff₀ hm8]
      linarith
    rw [sum_range_split I hI] at h4
    have h5 : 0 ≤ (M k - 2 - v k ^ 2 * τ ^ 2) * (N k + T k) :=
      mul_nonneg (by linarith) (by linarith [hN1 k hk])
    have h6 : 0 ≤ (2 * (1 + (v k * τ) ^ 2 / 2 + ∑ i ∈ Ico 2 I, (v k * τ) ^ (2 * i) / ((2 * i).factorial : ℝ)
        + v k ^ (2 * I) * (G / m ^ (2 * I))) - M k) * N k :=
      mul_nonneg (by linarith) (hN0 k hk)
    have h7 : (∑ i ∈ Ico 2 I, τ ^ (2 * i) / ((2 * i).factorial : ℝ) * (v k ^ (2 * i) * N k)) =
        (∑ i ∈ Ico 2 I, (v k * τ) ^ (2 * i) / ((2 * i).factorial : ℝ)) * N k := by
      rw [sum_mul]
      refine sum_congr rfl fun i _ => ?_
      rw [mul_pow]; ring
    rw [h7]
    nlinarith [h5, h6]
  have hsum := sum_le_sum hterm
  have e : ∑ k ∈ Ico 1 n, (1 - (k : ℝ) / n) *
      (2 * T k + τ ^ 2 * (v k ^ 2 * T k) - 2 * ((∑ i ∈ Ico 2 I, τ ^ (2 * i) / ((2 * i).factorial : ℝ) *
        (v k ^ (2 * i) * N k)) + G / m ^ (2 * I) * (v k ^ (2 * I) * N k))) =
      2 * S n T + τ ^ 2 * (S n fun k => v k ^ 2 * T k)
      - 2 * ((∑ i ∈ Ico 2 I, τ ^ (2 * i) / ((2 * i).factorial : ℝ) * S n fun k => v k ^ (2 * i) * N k)
        + G / m ^ (2 * I) * S n fun k => v k ^ (2 * I) * N k) := by
    have e1 : (∑ i ∈ Ico 2 I, τ ^ (2 * i) / ((2 * i).factorial : ℝ) * S n fun k => v k ^ (2 * i) * N k) =
        ∑ k ∈ Ico 1 n, (1 - (k : ℝ) / n) * ∑ i ∈ Ico 2 I, τ ^ (2 * i) / ((2 * i).factorial : ℝ) *
          (v k ^ (2 * i) * N k) := by
      unfold S
      simp only [mul_sum]
      rw [sum_comm]
      refine sum_congr rfl fun k _ => sum_congr rfl fun i _ => ?_
      ring
    rw [e1]
    unfold S
    simp only [mul_sum (Ico 1 n), ← sum_add_distrib, ← sum_sub_distrib]
    refine sum_congr rfl fun k _ => ?_
    ring
  rw [e] at hsum
  have h7 : τ ^ (2 * I) / ((2 * I).factorial : ℝ) * P n v N I ≤ G / m ^ (2 * I) * P n v N I := by
    apply mul_le_mul_of_nonneg_right _ hP
    rw [le_div_iff₀ hm8]
    linarith
  have h8 : G / m ^ (2 * I) * P n v N I =
      G - 2 * (G / m ^ (2 * I) * S n fun k => v k ^ (2 * I) * N k) := by
    unfold P
    rw [← hmdef]
    field_simp
  have h9 : Real.cosh (m * τ) = 1 + (m * τ) ^ 2 / 2
      + ∑ i ∈ Ico 2 I, (m * τ) ^ (2 * i) / ((2 * i).factorial : ℝ) + G := by
    rw [hG, sum_range_split I hI]; ring
  have h10 : ∑ i ∈ Ico 2 I, τ ^ (2 * i) / ((2 * i).factorial : ℝ) * P n v N i =
      ∑ i ∈ Ico 2 I, (m * τ) ^ (2 * i) / ((2 * i).factorial : ℝ)
      - 2 * ∑ i ∈ Ico 2 I, τ ^ (2 * i) / ((2 * i).factorial : ℝ) * S n fun k => v k ^ (2 * i) * N k := by
    rw [mul_sum, ← sum_sub_distrib]
    refine sum_congr rfl fun i _ => ?_
    unfold P
    rw [← hmdef, mul_pow]; ring
  rw [sum_Ico_succ_top hI, h9, h10]
  rw [h8] at h7
  have h11 : (S n fun k => M k * T k) = ∑ k ∈ Ico 1 n, (1 - (k : ℝ) / n) * (M k * T k) := rfl
  rw [h11]
  nlinarith [h7, hsum]

/-! ### Reduction to Chebyshev sequences -/

theorem cheb_rec {η : ℂ} (hη : Complex.normSq η = 1) (k : ℕ) :
    (η ^ (k + 2)).re = 2 * (η ^ 1).re * (η ^ (k + 1)).re - (η ^ k).re := by
  have h1 : η ^ 2 = 2 * (η.re : ℂ) * η - 1 := by
    have h2 : η * conj η = 1 := by rw [Complex.mul_conj, hη, Complex.ofReal_one]
    have h3 : η + conj η = 2 * (η.re : ℂ) := by rw [Complex.add_conj]; push_cast; ring
    linear_combination η * h3 - h2
  have h4 : η ^ (k + 2) = ((2 * η.re : ℝ) : ℂ) * η ^ (k + 1) - η ^ k := by
    push_cast
    rw [pow_add, h1]
    ring
  rw [h4, Complex.sub_re, Complex.re_ofReal_mul, pow_one]

theorem abs_re_pow_le {η : ℂ} (hη : Complex.normSq η = 1) (k : ℕ) : |(η ^ k).re| ≤ 1 := by
  have h1 : Complex.normSq (η ^ k) = 1 := by rw [map_pow, hη, one_pow]
  rw [Complex.normSq_apply] at h1
  rw [abs_le]
  constructor <;> nlinarith [mul_self_nonneg (η ^ k).im]

theorem S_smul (n : ℕ) (b : ℝ) (a : ℕ → ℝ) : (S n fun k => b * a k) = b * S n a := by
  unfold S
  rw [mul_sum]
  exact sum_congr rfl fun k _ => by ring

/-- `F_n = 1 + 2 ∑ (1 - k/n) T_k ≥ 0` from the Fejer inequality. -/
theorem fejer_S {n : ℕ} (hn : 1 ≤ n) {T : ℕ → ℝ}
    (h : 0 ≤ (n : ℝ) + 2 * ∑ k ∈ Ico 1 n, ((n : ℝ) - k) * T k) : 0 ≤ 1 + 2 * S n T := by
  have hn0 : (0 : ℝ) < n := by exact_mod_cast hn
  have h2 : (n : ℝ) + 2 * ∑ k ∈ Ico 1 n, ((n : ℝ) - k) * T k = n * (1 + 2 * S n T) := by
    unfold S
    rw [mul_add, mul_one, mul_left_comm, mul_sum (Ico 1 n) _ (n : ℝ)]
    congr 2
    refine sum_congr rfl fun k _ => ?_
    field_simp
  rw [h2] at h
  exact nonneg_of_mul_nonneg_right h hn0

/-- `N` is an admissible majorant of the negative part of `t`. -/
def Maj (t N : ℝ) : Prop := 0 ≤ N ∧ -t ≤ N

/-- **Reduction to Chebyshev sequences.**  It suffices to find, for every sequence `T k = cos kθ`,
a truncation order `I` and majorants `N k` with `P_I ≥ 0` and a positive polynomial. -/
theorem kernelPos_of {n : ℕ} (hn : 2 ≤ n) {v : ℕ → ℝ} (hv0 : ∀ k ∈ Ico 1 n, 0 ≤ v k)
    (hvm : ∀ k ∈ Ico 1 n, v k ≤ (n : ℝ) - 1)
    (h : ∀ T : ℕ → ℝ, T 0 = 1 → (∀ k, T (k + 2) = 2 * T 1 * T (k + 1) - T k) → (∀ k, |T k| ≤ 1) →
      (∀ N : ℕ, 0 ≤ (N : ℝ) + 2 * ∑ k ∈ Ico 1 N, ((N : ℝ) - k) * T k) →
      ∃ (I : ℕ) (N : ℕ → ℝ), 2 ≤ I ∧ (∀ k ∈ Ico 1 n, Maj (T k) (N k)) ∧ 0 ≤ P n v N I ∧
        ∀ x : ℝ, 0 < x → 0 < x / 2 * (((n : ℝ) - 1) ^ 2 + 2 * S n fun k => v k ^ 2 * T k)
          + ∑ i ∈ Ico 2 (I + 1), x ^ i / ((2 * i).factorial : ℝ) * P n v N i) :
    KernelPos n v := by
  intro τ η M hτ hη hM
  have hfe : ∀ N : ℕ, 0 ≤ (N : ℝ) + 2 * ∑ k ∈ Ico 1 N, ((N : ℝ) - k) * (η ^ k).re := fejer_nonneg hη
  obtain ⟨I, N, hI, hN, hP, hpos⟩ :=
    h (fun k => (η ^ k).re) (by simp) (cheb_rec hη) (abs_re_pow_le hη) hfe
  have hred := kernel_reduce (T := fun k => (η ^ k).re) (N := N) hn hv0 hvm (fun k hk => (hN k hk).1)
    (fun k hk => (hN k hk).2) hM hI hP
  have hF := fejer_S (by omega) (hfe n)
  have h1 := hpos (τ ^ 2) (by positivity)
  simp only [← pow_mul] at h1
  exact lt_of_lt_of_le (by linarith) hred

/-- Order 3: a cubic without constant term is positive if it is above a double tangent at `ξ`. -/
theorem cubic_pos {A1 A2 A3 ξ : ℝ} (h3 : 0 ≤ A3) (h2 : 0 ≤ A2 + 2 * ξ * A3) (h1 : 0 < A1 - ξ ^ 2 * A3)
    (x : ℝ) (hx : 0 < x) : 0 < x * A1 + x ^ 2 * A2 + x ^ 3 * A3 := by
  have e : x * A1 + x ^ 2 * A2 + x ^ 3 * A3 =
      x * ((x - ξ) ^ 2 * A3 + (A2 + 2 * ξ * A3) * x + (A1 - ξ ^ 2 * A3)) := by ring
  rw [e]
  have h5 := mul_nonneg (sq_nonneg (x - ξ)) h3
  have h6 := mul_nonneg h2 hx.le
  exact mul_pos hx (by linarith)

/-- Order 4. -/
theorem quartic_pos {A1 A2 A3 A4 ξ : ℝ} (h4 : 0 ≤ A4)
    (h3 : 0 ≤ A3 + 2 * ξ * A4) (h2 : 0 ≤ A2 + 2 * ξ * A3 + 3 * ξ ^ 2 * A4)
    (h1 : 0 < A1 - ξ ^ 2 * A3 - 2 * ξ ^ 3 * A4) (x : ℝ) (hx : 0 < x) :
    0 < x * A1 + x ^ 2 * A2 + x ^ 3 * A3 + x ^ 4 * A4 := by
  have e : x * A1 + x ^ 2 * A2 + x ^ 3 * A3 + x ^ 4 * A4 =
      x * ((x - ξ) ^ 2 * (A4 * x + (A3 + 2 * ξ * A4)) + (A2 + 2 * ξ * A3 + 3 * ξ ^ 2 * A4) * x
        + (A1 - ξ ^ 2 * A3 - 2 * ξ ^ 3 * A4)) := by ring
  rw [e]
  have h5 : 0 ≤ (x - ξ) ^ 2 * (A4 * x + (A3 + 2 * ξ * A4)) :=
    mul_nonneg (sq_nonneg _) (add_nonneg (mul_nonneg h4 hx.le) h3)
  have h6 := mul_nonneg h2 hx.le
  exact mul_pos hx (by linarith)

/-- Order 6. -/
theorem sextic_pos {A1 A2 A3 A4 A5 A6 ξ : ℝ} (h6 : 0 ≤ A6) (h5 : 0 ≤ A5 + 2 * ξ * A6)
    (h4 : 0 ≤ A4 + 2 * ξ * A5 + 3 * ξ ^ 2 * A6)
    (h3 : 0 ≤ A3 + 2 * ξ * A4 + 3 * ξ ^ 2 * A5 + 4 * ξ ^ 3 * A6)
    (h2 : 0 ≤ A2 + 2 * ξ * A3 + 3 * ξ ^ 2 * A4 + 4 * ξ ^ 3 * A5 + 5 * ξ ^ 4 * A6)
    (h1 : 0 < A1 - ξ ^ 2 * A3 - 2 * ξ ^ 3 * A4 - 3 * ξ ^ 4 * A5 - 4 * ξ ^ 5 * A6) (x : ℝ) (hx : 0 < x) :
    0 < x * A1 + x ^ 2 * A2 + x ^ 3 * A3 + x ^ 4 * A4 + x ^ 5 * A5 + x ^ 6 * A6 := by
  have e : x * A1 + x ^ 2 * A2 + x ^ 3 * A3 + x ^ 4 * A4 + x ^ 5 * A5 + x ^ 6 * A6 =
      x * ((x - ξ) ^ 2 * (A6 * x ^ 3 + (A5 + 2 * ξ * A6) * x ^ 2 + (A4 + 2 * ξ * A5 + 3 * ξ ^ 2 * A6) * x
          + (A3 + 2 * ξ * A4 + 3 * ξ ^ 2 * A5 + 4 * ξ ^ 3 * A6))
        + (A2 + 2 * ξ * A3 + 3 * ξ ^ 2 * A4 + 4 * ξ ^ 3 * A5 + 5 * ξ ^ 4 * A6) * x
        + (A1 - ξ ^ 2 * A3 - 2 * ξ ^ 3 * A4 - 3 * ξ ^ 4 * A5 - 4 * ξ ^ 5 * A6)) := by ring
  rw [e]
  have k1 := mul_nonneg h6 (pow_nonneg hx.le 3)
  have k2 := mul_nonneg h5 (pow_nonneg hx.le 2)
  have k3 := mul_nonneg h4 hx.le
  have k4 := mul_nonneg (sq_nonneg (x - ξ)) (add_nonneg (add_nonneg (add_nonneg k1 k2) k3) h3)
  have k5 := mul_nonneg h2 hx.le
  exact mul_pos hx (by linarith)

/-- Explicit Chebyshev polynomials: `T k = cos kθ`, `c = cos θ`. -/
structure Cheb (T : ℕ → ℝ) (c : ℝ) : Prop where
  h1 : T 1 = c
  h2 : T 2 = 2 * c ^ 2 - 1
  h3 : T 3 = 4 * c ^ 3 - 3 * c
  h4 : T 4 = 8 * c ^ 4 - 8 * c ^ 2 + 1
  h5 : T 5 = 16 * c ^ 5 - 20 * c ^ 3 + 5 * c
  h6 : T 6 = 32 * c ^ 6 - 48 * c ^ 4 + 18 * c ^ 2 - 1
  h7 : T 7 = 64 * c ^ 7 - 112 * c ^ 5 + 56 * c ^ 3 - 7 * c
  h8 : T 8 = 128 * c ^ 8 - 256 * c ^ 6 + 160 * c ^ 4 - 32 * c ^ 2 + 1
  h9 : T 9 = 256 * c ^ 9 - 576 * c ^ 7 + 432 * c ^ 5 - 120 * c ^ 3 + 9 * c
  bd : ∀ k, -1 ≤ T k ∧ T k ≤ 1

theorem cheb_of {T : ℕ → ℝ} (h0 : T 0 = 1) (hrec : ∀ k, T (k + 2) = 2 * T 1 * T (k + 1) - T k)
    (hT : ∀ k, |T k| ≤ 1) : Cheb T (T 1) := by
  have h2 : T 2 = 2 * T 1 ^ 2 - 1 := by rw [hrec 0, h0]; ring
  have h3 : T 3 = 4 * T 1 ^ 3 - 3 * T 1 := by rw [hrec 1, h2]; ring
  have h4 : T 4 = 8 * T 1 ^ 4 - 8 * T 1 ^ 2 + 1 := by rw [hrec 2, h3, h2]; ring
  have h5 : T 5 = 16 * T 1 ^ 5 - 20 * T 1 ^ 3 + 5 * T 1 := by rw [hrec 3, h4, h3]; ring
  have h6 : T 6 = 32 * T 1 ^ 6 - 48 * T 1 ^ 4 + 18 * T 1 ^ 2 - 1 := by rw [hrec 4, h5, h4]; ring
  have h7 : T 7 = 64 * T 1 ^ 7 - 112 * T 1 ^ 5 + 56 * T 1 ^ 3 - 7 * T 1 := by rw [hrec 5, h6, h5]; ring
  have h8 : T 8 = 128 * T 1 ^ 8 - 256 * T 1 ^ 6 + 160 * T 1 ^ 4 - 32 * T 1 ^ 2 + 1 := by
    rw [hrec 6, h7, h6]; ring
  have h9 : T 9 = 256 * T 1 ^ 9 - 576 * T 1 ^ 7 + 432 * T 1 ^ 5 - 120 * T 1 ^ 3 + 9 * T 1 := by
    rw [hrec 7, h8, h7]; ring
  exact ⟨rfl, h2, h3, h4, h5, h6, h7, h8, h9, fun k => abs_le.1 (hT k)⟩

theorem maj_L {t : ℝ} (h : -1 ≤ t ∧ t ≤ 1) : Maj t ((1 - t) / 2) := by
  constructor <;> linarith [h.1, h.2]
theorem maj_Q (t : ℝ) : Maj t (((1 - t) / 2) ^ 2) := by
  constructor <;> nlinarith [sq_nonneg (1 + t), sq_nonneg (1 - t)]
theorem maj_M {t : ℝ} (h : t ≤ 0) : Maj t (-t) := by
  constructor <;> linarith
theorem maj_Z {t : ℝ} (h : 0 ≤ t) : Maj t 0 := by
  constructor <;> linarith

theorem nonneg_of_eq {a b : ℝ} (hb : 0 ≤ b) (h : a = b) : 0 ≤ a := by rw [h]; exact hb
theorem pos_of_eq {a b : ℝ} (hb : 0 < b) (h : a = b) : 0 < a := by rw [h]; exact hb

/-- polynomial of order 4 positive on `x > 0`, last coefficient nonnegative -/
def Ord4 (A1 A2 A3 A4 : ℝ) : Prop :=
  0 ≤ A4 ∧ ∀ x : ℝ, 0 < x → 0 < x * A1 + x ^ 2 * A2 + x ^ 3 * A3 + x ^ 4 * A4

/-- polynomial of order 6 positive on `x > 0`, last coefficient nonnegative -/
def Ord6 (A1 A2 A3 A4 A5 A6 : ℝ) : Prop :=
  0 ≤ A6 ∧ ∀ x : ℝ, 0 < x → 0 < x * A1 + x ^ 2 * A2 + x ^ 3 * A3 + x ^ 4 * A4 + x ^ 5 * A5 + x ^ 6 * A6

theorem ord4_of {A1 A2 A3 A4 : ℝ} (ξ : ℝ) (h4 : 0 ≤ A4) (h3 : 0 ≤ A3 + 2 * ξ * A4)
    (h2 : 0 ≤ A2 + 2 * ξ * A3 + 3 * ξ ^ 2 * A4) (h1 : 0 < A1 - ξ ^ 2 * A3 - 2 * ξ ^ 3 * A4) :
    Ord4 A1 A2 A3 A4 := ⟨h4, quartic_pos h4 h3 h2 h1⟩

theorem ord6_of {A1 A2 A3 A4 A5 A6 : ℝ} (ξ : ℝ) (h6 : 0 ≤ A6) (h5 : 0 ≤ A5 + 2 * ξ * A6)
    (h4 : 0 ≤ A4 + 2 * ξ * A5 + 3 * ξ ^ 2 * A6)
    (h3 : 0 ≤ A3 + 2 * ξ * A4 + 3 * ξ ^ 2 * A5 + 4 * ξ ^ 3 * A6)
    (h2 : 0 ≤ A2 + 2 * ξ * A3 + 3 * ξ ^ 2 * A4 + 4 * ξ ^ 3 * A5 + 5 * ξ ^ 4 * A6)
    (h1 : 0 < A1 - ξ ^ 2 * A3 - 2 * ξ ^ 3 * A4 - 3 * ξ ^ 4 * A5 - 4 * ξ ^ 5 * A6) :
    Ord6 A1 A2 A3 A4 A5 A6 := ⟨h6, sextic_pos h6 h5 h4 h3 h2 h1⟩

end NR.Finite
