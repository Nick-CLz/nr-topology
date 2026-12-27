import NRConjecture.Cosine
import NRConjecture.KernelNeg
import NRConjecture.System
open Finset Filter Topology

-- Theorem 1.2 with the derivatives given as functions D j : no reference to iteratedDeriv
theorem T12_aux {m : ℕ} (φ : ℝ → ℝ) (D : ℕ → ℝ → ℝ)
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

theorem T12_diff {m : ℕ} (φ : ℝ → ℝ) (D : ℕ → ℝ → ℝ)
    (h0 : ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), D 0 y = φ y)
    (hD : ∀ j < m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), HasDerivAt (D j) (D (j + 1) y) y) :
    ∀ j < m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), DifferentiableAt ℝ (iteratedDeriv j φ) y := by
  intro j hj y hy
  have h1 : iteratedDeriv j φ =ᶠ[𝓝 y] D j := by
    filter_upwards [isOpen_Ioo.mem_nhds hy] with z hz using T12_aux φ D h0 hD j hj.le z hz
  exact h1.differentiableAt_iff.2 (hD j hj y hy).differentiableAt

theorem T12 {m : ℕ} (hm : 1 ≤ m) (φ : ℝ → ℝ) (D : ℕ → ℝ → ℝ) (hφ : ContinuousOn φ (Set.Icc 0 ((m : ℝ) ^ 2)))
    (h0 : ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), D 0 y = φ y)
    (hD : ∀ j < m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), HasDerivAt (D j) (D (j + 1) y) y)
    (hs : ∀ j ≤ m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), 0 ≤ (-1) ^ j * D j y) (θ : ℝ) :
    0 ≤ φ 0 + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * φ ((k : ℝ) ^ 2) * Real.cos (k * θ) := by
  refine NR.cosine_sum_nonneg hm hφ (T12_diff φ D h0 hD) (fun j hj y hy => ?_) θ
  rw [T12_aux φ D h0 hD j hj y hy]
  exact hs j hj y hy

theorem T12_strict {m : ℕ} (hm : 1 ≤ m) (φ : ℝ → ℝ) (D : ℕ → ℝ → ℝ) (hφ : ContinuousOn φ (Set.Icc 0 ((m : ℝ) ^ 2)))
    (h0 : ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), D 0 y = φ y)
    (hD : ∀ j < m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), HasDerivAt (D j) (D (j + 1) y) y)
    (hs : ∀ j ≤ m, ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), 0 ≤ (-1) ^ j * D j y)
    (hpos : ∀ y ∈ Set.Ioo (0 : ℝ) ((m : ℝ) ^ 2), 0 < (-1) ^ m * D m y) (θ : ℝ) :
    0 < φ 0 + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * φ ((k : ℝ) ^ 2) * Real.cos (k * θ) := by
  refine NR.cosine_sum_pos hm hφ (T12_diff φ D h0 hD) (fun j hj y hy => ?_) (fun y hy => ?_) θ
  · rw [T12_aux φ D h0 hD j hj y hy]; exact hs j hj y hy
  · rw [T12_aux φ D h0 hD m le_rfl y hy]; exact hpos y hy

-- the coefficients G m k C : explicit formula of the paper (Lemma 7.6)
theorem G_explicit {m k : ℕ} (hk : k ≤ m) (C : ℝ) : NR.G m k C = ∑ l ∈ range ((m - k) / 2 + 1),
    (m.factorial : ℝ) / ((l.factorial : ℝ) * ((l + k).factorial : ℝ) * ((m - 2 * l - k).factorial : ℝ)) * C ^ (m - 2 * l - k) := by
  have h := NR.coef_pow_mul_G (r := 1) one_ne_zero C m k
  simp only [one_pow, one_mul, div_one] at h
  rw [h, NR.coef_eq_sum' hk]
  simp

-- bet m k C is C g'(C)/g(C)
theorem bet_eq (m k : ℕ) (C : ℝ) : NR.bet m k C = C * deriv (fun s => NR.G m k s) C / NR.G m k C := by
  rw [NR.bet, (NR.hasDerivAt_G m k C).deriv]

-- kap m C x is the function κ(C;x) of the paper, for C > 0
theorem kap_eq {m C x : ℝ} (hC : 0 < C) :
    NR.kap m C x = (m ^ 2 - x ^ 2) / (m + √(x ^ 2 + 4 / C ^ 2 * (m ^ 2 - x ^ 2))) := by
  have h1 : NR.zz m C x = C * √(x ^ 2 + 4 / C ^ 2 * (m ^ 2 - x ^ 2)) := by
    rw [NR.zz, show 4 * (m ^ 2 - x ^ 2) + C ^ 2 * x ^ 2 = C ^ 2 * (x ^ 2 + 4 / C ^ 2 * (m ^ 2 - x ^ 2)) by field_simp; ring,
      Real.sqrt_mul (sq_nonneg C), Real.sqrt_sq hC.le]
  rw [NR.kap, h1, mul_comm m C, ← mul_add, mul_div_mul_left _ _ hC.ne']

-- Lemma 9.3 in the notation of the paper
example {m k : ℕ} (hm : 4 ≤ m) (hk : k ≤ m) {C : ℝ} (hC : 0 < C) (hC2 : C ≤ 2) (he : Even (m - k)) :
    |C * deriv (fun s => NR.G m k s) C / NR.G m k C -
      ((m : ℝ) ^ 2 - (k : ℝ) ^ 2) / (m + √((k : ℝ) ^ 2 + 4 / C ^ 2 * ((m : ℝ) ^ 2 - (k : ℝ) ^ 2)))| ≤ 1 / 3 := by
  rw [← bet_eq, ← kap_eq hC, abs_le]
  have h := NR.bet_even_of_le_two hm hk he hC hC2
  constructor <;> linarith [h.1, h.2]
#print axioms T12
#print axioms T12_strict
#print axioms G_explicit
#print axioms kap_eq
