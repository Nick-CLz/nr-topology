module

public import NRConjecture.PowerSums

@[expose] public section

/-!
# The case `n = 3` (with shift `H ≥ 0`)

Fourier conditions for `n = 3`:  `U := ∑ (H+1+|x_j|²) x_j = 0`,  `V := ∑ x_j² = 0`.
Eliminating `x_3` gives a positive-definite real binary quadratic relation
`α x_1² + 2β x_1 x_2 + γ x_2² = 0`, which forces `α|x_1|² = γ|x_2|²` and then `|x_1| = |x_2|`.
Equal moduli turn `U = 0` into `∑ x_j = 0`, and Lemma L1 finishes.
All polynomial certificates were pre-checked in `code/lean_certificates.py`.
-/

open Finset

namespace NR

/-- A real positive-definite binary quadratic form vanishing at complex `(u, v) = (a+bi, c+di)`
forces `α |u|² = γ |v|²`. `hR`, `hI` are the real and imaginary parts of
`α u² + 2β u v + γ v² = 0`. -/
theorem quad_key {α β γ a b c d : ℝ} (hα : 0 < α) (hγ : 0 < γ) (hd : β ^ 2 < α * γ)
    (hR : α * (a ^ 2 - b ^ 2) + 2 * β * (a * c - b * d) + γ * (c ^ 2 - d ^ 2) = 0)
    (hI : 2 * α * a * b + 2 * β * (a * d + b * c) + 2 * γ * c * d = 0) :
    α * (a ^ 2 + b ^ 2) = γ * (c ^ 2 + d ^ 2) := by
  have h1 : (α * (a ^ 2 + b ^ 2) - γ * (c ^ 2 + d ^ 2)) * (b * c - a * d) = 0 := by
    linear_combination (a * c - b * d) * hI - (a * d + b * c) * hR
  rcases mul_eq_zero.1 h1 with h | h
  · linarith
  · -- `u`, `v` are real-collinear: then both vanish
    have h2 : α * (a ^ 2 + b ^ 2) ^ 2 + 2 * β * (a ^ 2 + b ^ 2) * (a * c + b * d)
        + γ * (a * c + b * d) ^ 2 = 0 := by
      linear_combination (a ^ 2 - b ^ 2) * hR + 2 * a * b * hI + γ * (b * c - a * d) * h
    have h3 : α * (a * c + b * d) ^ 2 + 2 * β * (a * c + b * d) * (c ^ 2 + d ^ 2)
        + γ * (c ^ 2 + d ^ 2) ^ 2 = 0 := by
      linear_combination (c ^ 2 - d ^ 2) * hR + 2 * c * d * hI + α * (b * c - a * d) * h
    have hρ : a * c + b * d = 0 := by
      have e : (α * γ - β ^ 2) * (a * c + b * d) ^ 2 =
          α * (α * (a ^ 2 + b ^ 2) ^ 2 + 2 * β * (a ^ 2 + b ^ 2) * (a * c + b * d)
            + γ * (a * c + b * d) ^ 2) - (α * (a ^ 2 + b ^ 2) + β * (a * c + b * d)) ^ 2 := by
        ring
      rw [h2, mul_zero, zero_sub] at e
      have hpos : 0 < α * γ - β ^ 2 := by linarith
      have h5 : (α * γ - β ^ 2) * (a * c + b * d) ^ 2 ≤ 0 := by
        rw [e]; exact neg_nonpos.2 (sq_nonneg _)
      have h6 : (a * c + b * d) ^ 2 ≤ 0 := by
        by_contra hc
        push Not at hc
        have := mul_pos hpos hc
        linarith
      exact pow_eq_zero_iff (two_ne_zero) |>.1 (le_antisymm h6 (sq_nonneg _))
    rw [hρ] at h2 h3
    have ht : a ^ 2 + b ^ 2 = 0 := by
      have h7 : α * (a ^ 2 + b ^ 2) ^ 2 = 0 := by linarith
      rcases mul_eq_zero.1 h7 with h8 | h8
      · exact absurd h8 hα.ne'
      · exact pow_eq_zero_iff (two_ne_zero) |>.1 h8
    have hs : c ^ 2 + d ^ 2 = 0 := by
      have h7 : γ * (c ^ 2 + d ^ 2) ^ 2 = 0 := by linarith
      rcases mul_eq_zero.1 h7 with h8 | h8
      · exact absurd h8 hγ.ne'
      · exact pow_eq_zero_iff (two_ne_zero) |>.1 h8
    rw [ht, hs, mul_zero, mul_zero]

/-- From the `n = 3` Fourier conditions (in real coordinates, `h = H + 1 > 0`): `|x_1| = |x_2|`. -/
theorem pair_modulus_eq {h a1 b1 a2 b2 a3 b3 : ℝ} (hh : 0 < h)
    (hUr : (h + (a1 ^ 2 + b1 ^ 2)) * a1 + (h + (a2 ^ 2 + b2 ^ 2)) * a2
      + (h + (a3 ^ 2 + b3 ^ 2)) * a3 = 0)
    (hUi : (h + (a1 ^ 2 + b1 ^ 2)) * b1 + (h + (a2 ^ 2 + b2 ^ 2)) * b2
      + (h + (a3 ^ 2 + b3 ^ 2)) * b3 = 0)
    (hVr : (a1 ^ 2 - b1 ^ 2) + (a2 ^ 2 - b2 ^ 2) + (a3 ^ 2 - b3 ^ 2) = 0)
    (hVi : a1 * b1 + a2 * b2 + a3 * b3 = 0) :
    a1 ^ 2 + b1 ^ 2 = a2 ^ 2 + b2 ^ 2 := by
  obtain ⟨w1, hw1⟩ : ∃ w1 : ℝ, w1 = h + (a1 ^ 2 + b1 ^ 2) := ⟨_, rfl⟩
  obtain ⟨w2, hw2⟩ : ∃ w2 : ℝ, w2 = h + (a2 ^ 2 + b2 ^ 2) := ⟨_, rfl⟩
  obtain ⟨w3, hw3⟩ : ∃ w3 : ℝ, w3 = h + (a3 ^ 2 + b3 ^ 2) := ⟨_, rfl⟩
  have hw1p : 0 < w1 := by rw [hw1]; positivity
  have hw2p : 0 < w2 := by rw [hw2]; positivity
  have hw3p : 0 < w3 := by rw [hw3]; positivity
  rw [← hw1, ← hw2, ← hw3] at hUr hUi
  have hα : 0 < w3 ^ 2 + w1 ^ 2 := by positivity
  have hγ : 0 < w3 ^ 2 + w2 ^ 2 := by positivity
  have hd : (w1 * w2) ^ 2 < (w3 ^ 2 + w1 ^ 2) * (w3 ^ 2 + w2 ^ 2) := by
    have e : (w3 ^ 2 + w1 ^ 2) * (w3 ^ 2 + w2 ^ 2) - (w1 * w2) ^ 2 =
        w3 ^ 2 * (w3 ^ 2 + w1 ^ 2 + w2 ^ 2) := by ring
    have : 0 < w3 ^ 2 * (w3 ^ 2 + w1 ^ 2 + w2 ^ 2) := by positivity
    linarith
  have hR : (w3 ^ 2 + w1 ^ 2) * (a1 ^ 2 - b1 ^ 2) + 2 * (w1 * w2) * (a1 * a2 - b1 * b2)
      + (w3 ^ 2 + w2 ^ 2) * (a2 ^ 2 - b2 ^ 2) = 0 := by
    linear_combination w3 ^ 2 * hVr + (w1 * a1 + w2 * a2 - w3 * a3) * hUr
      - (w1 * b1 + w2 * b2 - w3 * b3) * hUi
  have hI : 2 * (w3 ^ 2 + w1 ^ 2) * a1 * b1 + 2 * (w1 * w2) * (a1 * b2 + b1 * a2)
      + 2 * (w3 ^ 2 + w2 ^ 2) * a2 * b2 = 0 := by
    linear_combination 2 * w3 ^ 2 * hVi + 2 * (w1 * b1 + w2 * b2) * hUr - 2 * w3 * a3 * hUi
  have key := quad_key hα hγ hd hR hI
  rw [hw1, hw2] at key
  have hfac : ((a1 ^ 2 + b1 ^ 2) - (a2 ^ 2 + b2 ^ 2)) *
      (w3 ^ 2 + h ^ 2 + 2 * h * ((a1 ^ 2 + b1 ^ 2) + (a2 ^ 2 + b2 ^ 2)) + (a1 ^ 2 + b1 ^ 2) ^ 2
        + (a1 ^ 2 + b1 ^ 2) * (a2 ^ 2 + b2 ^ 2) + (a2 ^ 2 + b2 ^ 2) ^ 2) = 0 := by
    linear_combination key
  rcases mul_eq_zero.1 hfac with h0 | h0
  · linarith
  · exfalso
    have : 0 < w3 ^ 2 + h ^ 2 + 2 * h * ((a1 ^ 2 + b1 ^ 2) + (a2 ^ 2 + b2 ^ 2))
        + (a1 ^ 2 + b1 ^ 2) ^ 2 + (a1 ^ 2 + b1 ^ 2) * (a2 ^ 2 + b2 ^ 2)
        + (a2 ^ 2 + b2 ^ 2) ^ 2 := by positivity
    linarith

/-- The potential for `n = 3` in real coordinates. -/
theorem potential_three (H : ℝ) (x : Fin 3 → ℂ) (z : ℂ) :
    potential 3 H x z =
      (H + ((z.re - (x 0).re) ^ 2 + (z.im - (x 0).im) ^ 2)) ^ 2
      + (H + ((z.re - (x 1).re) ^ 2 + (z.im - (x 1).im) ^ 2)) ^ 2
      + (H + ((z.re - (x 2).re) ^ 2 + (z.im - (x 2).im) ^ 2)) ^ 2 := by
  simp only [potential, Fin.sum_univ_three, Complex.normSq_apply, Complex.sub_re, Complex.sub_im]
  ring

/-- **The shifted Nikolov–Rafailov conjecture for `n = 3`, every `H ≥ 0`.** -/
theorem shiftedConjecture_three : ShiftedConjecture 3 := by
  intro H hH x hinj hc
  obtain ⟨c, hc⟩ := hc
  have e1 := hc 1 (by simp)
  have e2 := hc (-1) (by simp)
  have e3 := hc Complex.I (by simp)
  have e4 := hc (-Complex.I) (by simp)
  have e5 := hc ⟨3 / 5, 4 / 5⟩ (by rw [Complex.normSq_mk]; norm_num)
  rw [potential_three] at e1 e2 e3 e4 e5
  simp only [Complex.one_re, Complex.one_im, Complex.neg_re, Complex.neg_im, Complex.I_re,
    Complex.I_im] at e1 e2 e3 e4 e5
  obtain ⟨a1, ha1⟩ : ∃ a : ℝ, a = (x 0).re := ⟨_, rfl⟩
  obtain ⟨b1, hb1⟩ : ∃ a : ℝ, a = (x 0).im := ⟨_, rfl⟩
  obtain ⟨a2, ha2⟩ : ∃ a : ℝ, a = (x 1).re := ⟨_, rfl⟩
  obtain ⟨b2, hb2⟩ : ∃ a : ℝ, a = (x 1).im := ⟨_, rfl⟩
  obtain ⟨a3, ha3⟩ : ∃ a : ℝ, a = (x 2).re := ⟨_, rfl⟩
  obtain ⟨b3, hb3⟩ : ∃ a : ℝ, a = (x 2).im := ⟨_, rfl⟩
  rw [← ha1, ← hb1, ← ha2, ← hb2, ← ha3, ← hb3] at e1 e2 e3 e4 e5
  have hh : 0 < H + 1 := by linarith
  have hUr : (H + 1 + (a1 ^ 2 + b1 ^ 2)) * a1 + (H + 1 + (a2 ^ 2 + b2 ^ 2)) * a2
      + (H + 1 + (a3 ^ 2 + b3 ^ 2)) * a3 = 0 := by
    linear_combination (e2 - e1) / 8
  have hUi : (H + 1 + (a1 ^ 2 + b1 ^ 2)) * b1 + (H + 1 + (a2 ^ 2 + b2 ^ 2)) * b2
      + (H + 1 + (a3 ^ 2 + b3 ^ 2)) * b3 = 0 := by
    linear_combination (e4 - e3) / 8
  have hVr : (a1 ^ 2 - b1 ^ 2) + (a2 ^ 2 - b2 ^ 2) + (a3 ^ 2 - b3 ^ 2) = 0 := by
    linear_combination (e1 + e2 - e3 - e4) / 8
  have hVi : a1 * b1 + a2 * b2 + a3 * b3 = 0 := by
    linear_combination (25 / 96 : ℝ) * e5 - (9 / 96 : ℝ) * e1 - (16 / 96 : ℝ) * e3
      + (1 / 4 : ℝ) * hUr + (1 / 6 : ℝ) * hUi
  have t12 : a1 ^ 2 + b1 ^ 2 = a2 ^ 2 + b2 ^ 2 := pair_modulus_eq hh hUr hUi hVr hVi
  have t13 : a1 ^ 2 + b1 ^ 2 = a3 ^ 2 + b3 ^ 2 :=
    pair_modulus_eq (a2 := a3) (b2 := b3) (a3 := a2) (b3 := b2) hh
      (by linarith) (by linarith) (by linarith) (by linarith)
  have hw : 0 < H + 1 + (a1 ^ 2 + b1 ^ 2) := by positivity
  have hA : a1 + a2 + a3 = 0 := by
    have e : (H + 1 + (a1 ^ 2 + b1 ^ 2)) * (a1 + a2 + a3) = 0 := by
      linear_combination hUr + a2 * t12 + a3 * t13
    exact (mul_eq_zero.1 e).resolve_left hw.ne'
  have hB : b1 + b2 + b3 = 0 := by
    have e : (H + 1 + (a1 ^ 2 + b1 ^ 2)) * (b1 + b2 + b3) = 0 := by
      linear_combination hUi + b2 * t12 + b3 * t13
    exact (mul_eq_zero.1 e).resolve_left hw.ne'
  apply isRegularPolygon_of_psum_eq_zero (by norm_num) x hinj
  intro k hk0 hk3
  interval_cases k
  · rw [Fin.sum_univ_three]
    apply Complex.ext
    · simp only [pow_one, Complex.add_re, Complex.zero_re, ← ha1, ← ha2, ← ha3]; exact hA
    · simp only [pow_one, Complex.add_im, Complex.zero_im, ← hb1, ← hb2, ← hb3]; exact hB
  · rw [Fin.sum_univ_three]
    apply Complex.ext
    · simp only [pow_two, Complex.add_re, Complex.mul_re, Complex.zero_re,
        ← ha1, ← ha2, ← ha3, ← hb1, ← hb2, ← hb3]
      linarith
    · simp only [pow_two, Complex.add_im, Complex.mul_im, Complex.zero_im,
        ← ha1, ← ha2, ← ha3, ← hb1, ← hb2, ← hb3]
      linarith

/-- **The Nikolov–Rafailov conjecture for `n = 3`.** -/
theorem conjecture_three : Conjecture 3 := shiftedConjecture_three.conjecture

end NR
