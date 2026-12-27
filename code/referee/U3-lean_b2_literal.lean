import NRConjecture
open NR Finset Filter Topology

namespace U3

theorem enorm2_eq {n : ℕ} (x : Fin n → ℂ) : enorm2 x = ‖(WithLp.toLp 2 x : EuclideanSpace ℂ (Fin n))‖ := by
  rw [EuclideanSpace.norm_eq, enorm2]
  simp [Complex.normSq_eq_norm_sq]

/-- The set `R_n` of labelled regular `n`-gons in `ℂ^n` with the Euclidean metric. -/
def Rn (n : ℕ) : Set (EuclideanSpace ℂ (Fin n)) := {y | IsRegularPolygon y.ofLp}

/-- Theorem 1.3(ii) for `H ≥ -1` (Theorem 1.5(i)) with the distance from the set `R_n`. -/
theorem stab_dist {n : ℕ} (hn : 2 ≤ n) : ∃ C : ℝ, ∀ H : ℝ, -1 ≤ H → ∀ x : EuclideanSpace ℂ (Fin n), x ≠ 0 →
    Metric.infDist x (Rn n) ≤ C * ‖x‖ * √(∑ k ∈ Icc 1 (n - 1),
      ‖E n H k x.ofLp‖ ^ 2 / (‖x‖ ^ (2 * k) * (1 + H + ‖x‖ ^ 2) ^ (2 * (n - 1 - k)))) := by
  obtain ⟨C, -, h⟩ := stability_of_ge_neg_one hn
  refine ⟨C, fun H hH x hx => ?_⟩
  have hx' : x.ofLp ≠ 0 := fun h0 => hx (by ext j; simpa using congrFun h0 j)
  obtain ⟨y, hy, hle⟩ := h H hH x.ofLp hx'
  have e1 : enorm2 x.ofLp = ‖x‖ := enorm2_eq _
  have e2 : (enorm2 fun j => x.ofLp j - y j) = dist x (WithLp.toLp 2 y : EuclideanSpace ℂ (Fin n)) := by
    rw [enorm2_eq, dist_eq_norm]; rfl
  rw [e1, e2] at hle
  simp only [Complex.normSq_eq_norm_sq] at hle
  exact (Metric.infDist_le_dist_of_mem (show (WithLp.toLp 2 y : EuclideanSpace ℂ (Fin n)) ∈ Rn n from hy)).trans hle

/-- Theorem 1.6(i), literal form: nondecreasing functions `g_k : [0, ∞) → [0, ∞)` that are positive on `(0, ∞)`. -/
theorem thm16i {n : ℕ} (hn : 2 ≤ n) (hn4 : n ≤ 4) {g : ℕ → ℝ → ℝ}
    (hpos : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ y, 0 < y → 0 < g k y)
    (hmono : ∀ k, 1 ≤ k → k ≤ n - 1 → MonotoneOn (g k) (Set.Ici 0)) {x : Fin n → ℂ} (hx : x ≠ 0) :
    (∀ k, 1 ≤ k → k ≤ n - 1 → ∑ j, x j ^ k * ((g k (‖x j‖ ^ 2) : ℝ) : ℂ) = 0) ↔ IsRegularPolygon x := by
  rw [← regular_of_monotone hn hn4 hpos (fun k h1 h2 => (hmono k h1 h2).mono Set.Ioi_subset_Ici_self) hx]
  simp only [sys, Complex.normSq_eq_norm_sq]

/-- Theorem 1.6(ii), literal form; the polynomial functions are nonnegative and nondecreasing on `[0, ∞)`. -/
theorem thm16ii {n : ℕ} (hn : 5 ≤ n) : ∃ (g : ℕ → Polynomial ℝ) (x : Fin n → ℂ),
    (∀ k, 1 ≤ k → k ≤ n - 1 → (∀ i, 0 ≤ (g k).coeff i) ∧ 0 < (g k).eval 0) ∧ Function.Injective x ∧ ¬IsRegularPolygon x ∧
    ∀ k, 1 ≤ k → k ≤ n - 1 → ∑ j, x j ^ k * (((g k).eval (‖x j‖ ^ 2) : ℝ) : ℂ) = 0 := by
  obtain ⟨g, x, h1, h2, h3, h4⟩ := exists_irregular_zero hn
  refine ⟨g, x, fun k hk hk' => ⟨(h1 k hk hk').1, ?_⟩, h2, h3, fun k hk hk' => ?_⟩
  · rw [← Polynomial.coeff_zero_eq_eval_zero]; exact (h1 k hk hk').2
  · have h := h4 k hk hk'
    simpa only [sys, Complex.normSq_eq_norm_sq] using h

/-- Theorem 1.1 in the notation of the paper: `x_1, …, x_n`, `z` on the unit circle, the modulus instead of `normSq`. -/
theorem thm11 {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : 0 ≤ H) {x : Fin n → ℂ} (hx : x ≠ 0) :
    (∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c) ↔
      ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
        x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I) := by
  rw [← isRegularPolygon_iff_exists (by omega) x, ← constOnCircle_iff hn hH hx]
  have e : ∀ z : ℂ, ‖z‖ = 1 ↔ Complex.normSq z = 1 := fun z => by
    rw [Complex.normSq_eq_norm_sq]
    exact ⟨fun h => by rw [h, one_pow], fun h => by nlinarith [norm_nonneg z]⟩
  simp only [ConstOnCircle, potential, Complex.normSq_eq_norm_sq, e]

/-- Theorem 1.1, second statement, with the modulus. -/
theorem thm11b {n : ℕ} (hn : 2 ≤ n) {p : ℝ} (hp : (n : ℝ) - 1 < p) {H : ℝ} (hH : 0 ≤ H) {x : Fin n → ℂ} (hx : x ≠ 0) :
    ¬∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ p = c := by
  have h := not_const_of_real_exponent hn hp hH hx
  have e : ∀ z : ℂ, ‖z‖ = 1 ↔ Complex.normSq z = 1 := fun z => by
    rw [Complex.normSq_eq_norm_sq]
    exact ⟨fun h => by rw [h, one_pow], fun h => by nlinarith [norm_nonneg z]⟩
  simpa only [potentialR, Complex.normSq_eq_norm_sq, e] using h

/-- Theorem 7.4: `fourierR` is `2π` times the Fourier coefficient of order `k` in the sense of Mathlib. -/
theorem fourierR_eq {n : ℕ} (p H : ℝ) (x : Fin n → ℂ) (k : ℕ) :
    fourierR n p H x k = ∫ t in (0:ℝ)..(2 * Real.pi),
      Complex.exp (-(k * t) * Complex.I) * ((∑ j, (H + ‖Complex.exp (t * Complex.I) - x j‖ ^ 2) ^ p : ℝ) : ℂ) := by
  unfold fourierR potentialR
  simp only [Complex.normSq_eq_norm_sq, mul_comm]

/-- Theorem 9.1 for `n ≥ 9` with the coefficients `c_k = 1 - k/n`. -/
theorem thm91 {n : ℕ} (hn : 9 ≤ n) {C₁ C₂ : ℝ} (h2 : 0 < C₂) (h1 : C₂ < C₁) (θ : ℝ) :
    0 < Real.cosh (((n - 1 : ℕ) : ℝ) * Real.log (C₁ / C₂)) + 2 * ∑ k ∈ Icc 1 (n - 1), (1 - (k : ℝ) / n) *
      Real.cosh (Real.log (AsStated.g (n - 1) k C₁ / AsStated.g (n - 1) k C₂)) * Real.cos (k * θ) := by
  have h := AsStated.theorem_9_1 (m := n - 1) (by omega) h2 h1 θ
  have e : ((n - 1 : ℕ) : ℝ) + 1 = n := by rw [← Nat.cast_add_one, Nat.sub_add_cancel (by omega)]
  rwa [e] at h

/-- Lemma 9.9: the zeros on the unit sphere. -/
theorem lem99 {n : ℕ} (hn : 3 ≤ n) {β s : ℝ} (hβ : β ∈ Set.Icc (0:ℝ) 1) (hs : s ∈ Set.Icc (0:ℝ) 1) :
    {a : EuclideanSpace ℂ (Fin n) | ‖a‖ = 1 ∧ ∀ k, 1 ≤ k → k ≤ n - 1 → AsStated.Psi β s k a.ofLp = 0} =
      {a | ‖a‖ = 1 ∧ IsRegularPolygon a.ofLp} := by
  ext a
  refine and_congr_right fun ha => ?_
  refine AsStated.lemma_9_9_zeros (by omega) hβ.1 hβ.2 hs.1 hs.2 fun h0 => ?_
  have : a = 0 := by ext j; simpa using congrFun h0 j
  rw [this, norm_zero] at ha
  exact zero_ne_one ha

end U3
#print axioms U3.stab_dist
#print axioms U3.thm16i
#print axioms U3.thm16ii
#print axioms U3.thm11
#print axioms U3.thm11b
#print axioms U3.fourierR_eq
#print axioms U3.thm91
#print axioms U3.lem99
