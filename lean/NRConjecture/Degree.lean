module

public import NRConjecture.KernelSmall
public import NRConjecture.KernelNine
public import NRConjecture.KernelTen

@[expose] public section

/-!
# Systems with polynomials of bounded degree, `n ≤ 10` (Proposition 8.5(i) of the paper)
-/

open Finset ComplexConjugate

namespace NR

/-- For `2 ≤ n ≤ 10` there are speeds `v_k ≥ n - 1 - k` with a positive kernel. -/
theorem exists_kernelPos {n : ℕ} (hn : 2 ≤ n) (hn' : n ≤ 10) :
    ∃ v : ℕ → ℝ, (∀ k ∈ Ico 1 n, (n : ℝ) - 1 - k ≤ v k) ∧ KernelPos n v := by
  have hs : ∀ m : ℕ, ∀ k ∈ Ico 1 m, (m : ℝ) - 1 - k ≤ Finite.vs m k := by
    intro m k _
    unfold Finite.vs
    linarith
  interval_cases n
  · exact ⟨_, hs 2, Finite.kernelPos_two⟩
  · exact ⟨_, hs 3, Finite.kernelPos_three⟩
  · exact ⟨_, hs 4, Finite.kernelPos_four⟩
  · exact ⟨_, hs 5, Finite.kernelPos_five⟩
  · exact ⟨_, hs 6, Finite.kernelPos_six⟩
  · exact ⟨_, hs 7, Finite.kernelPos_seven⟩
  · exact ⟨_, hs 8, Finite.kernelPos_eight⟩
  · refine ⟨_, fun k hk => ?_, Finite.kernelPos_nine⟩
    obtain ⟨k1, k2⟩ := mem_Ico.1 hk
    interval_cases k <;> norm_num [Finite.v9]
  · refine ⟨_, fun k hk => ?_, Finite.kernelPos_ten⟩
    obtain ⟨k1, k2⟩ := mem_Ico.1 hk
    interval_cases k <;> norm_num [Finite.v10]

/-- Regular `n`-gons are zeros of every system `∑_j x_j^k g_k(|x_j|^2)`, `1 ≤ k ≤ n - 1`. -/
theorem sys_eq_zero_of_isRegularPolygon {n : ℕ} (g : ℕ → ℝ → ℝ) {x : Fin n → ℂ} (hx : IsRegularPolygon x) {k : ℕ}
    (hk : 1 ≤ k) (hkn : k ≤ n - 1) : sys g k x = 0 := by
  have hn : 0 < n := by omega
  obtain ⟨-, a, ha, hxa⟩ := id hx
  obtain ⟨i0⟩ : Nonempty (Fin n) := ⟨⟨0, hn⟩⟩
  have h1 : ∀ j, Complex.normSq (x j) = Complex.normSq (x i0) := by
    intro j
    have h2 : Complex.normSq (x j) ^ n = Complex.normSq (x i0) ^ n := by
      rw [← map_pow, ← map_pow, hxa, hxa]
    exact (pow_left_inj₀ (Complex.normSq_nonneg _) (Complex.normSq_nonneg _) hn.ne').1 h2
  have h3 : sys g k x = (∑ j, x j ^ k) * ((g k (Complex.normSq (x i0)) : ℝ) : ℂ) := by
    unfold sys
    rw [Finset.sum_mul]
    exact Finset.sum_congr rfl fun j _ => by rw [h1 j]
  rw [h3, hx.psum_eq_zero (by omega) (by omega), zero_mul]

/-- **Proposition 8.5(i)** in the general form that is proved in the paper: `2 ≤ n ≤ 10`, the `g_k` are nonzero
polynomials with nonnegative coefficients and `deg g_k ≤ n - 1 - k`.  Then the zeros `x ≠ 0` of the system
`∑_j x_j^k g_k(|x_j|^2) = 0`, `1 ≤ k ≤ n - 1`, are exactly the regular `n`-gons. -/
theorem regular_of_bounded_degree {n : ℕ} (hn : 2 ≤ n) (hn' : n ≤ 10) (g : ℕ → Polynomial ℝ)
    (h0 : ∀ k, 1 ≤ k → k ≤ n - 1 → g k ≠ 0) (hc : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ i, 0 ≤ (g k).coeff i)
    (hdeg : ∀ k, 1 ≤ k → k ≤ n - 1 → (g k).natDegree ≤ n - 1 - k) {x : Fin n → ℂ} (hx : x ≠ 0) :
    (∀ k, 1 ≤ k → k ≤ n - 1 → sys (fun k y => (g k).eval y) k x = 0) ↔ IsRegularPolygon x := by
  constructor
  · intro h
    obtain ⟨v, hv, hK⟩ := exists_kernelPos hn hn'
    exact regular_of_kernelPos hn hv hK g h0 hc hdeg hx h
  · intro h k hk1 hk2
    exact sys_eq_zero_of_isRegularPolygon _ h hk1 hk2

/-- **Theorem 1.4 of the paper for `n ≤ 10`, the positive part**: for `H ≥ -1` the potential is constant on the unit
circle exactly for the regular `n`-gons. -/
theorem constOnCircle_iff_of_le_ten {n : ℕ} (hn : 2 ≤ n) (hn' : n ≤ 10) {H : ℝ} (hH : -1 ≤ H) {x : Fin n → ℂ}
    (hx : x ≠ 0) : ConstOnCircle n H x ↔ IsRegularPolygon x := by
  refine ⟨fun h => ?_, fun h => h.constOnCircle H⟩
  have hE := (constOnCircle_iff_E n H x).1 h
  have hex : ∀ k, k ≤ n - 1 → ∃ p : Polynomial ℝ, (∀ i, 0 ≤ p.coeff i) ∧ p ≠ 0 ∧ p.natDegree ≤ n - 1 - k ∧
      ∀ y, p.eval y = Gk n H k y := fun k hk => exists_polynomial_Gk hH hk
  choose! p hpc hp0 hpd hpe using hex
  refine (regular_of_bounded_degree hn hn' p (fun k _ hk => hp0 k hk) (fun k _ hk => hpc k hk)
    (fun k _ hk => hpd k hk) hx).1 fun k hk1 hk2 => ?_
  rw [← hE k hk1 hk2]
  unfold E sys
  exact Finset.sum_congr rfl fun j _ => by simp only [hpe k hk2]

end NR
