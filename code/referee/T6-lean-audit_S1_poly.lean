import NRConjecture.Main
import NRConjecture.Circle
import NRConjecture.Count
import NRConjecture.System
open Complex

-- the square is a regular polygon
theorem square_regular : NR.IsRegularPolygon (![1, I, -1, -I] : Fin 4 → ℂ) := by
  refine ⟨?_, 1, one_ne_zero, ?_⟩
  · intro i j h
    fin_cases i <;> fin_cases j <;> simp_all [Complex.ext_iff] <;> norm_num at h
  · intro j
    have h4 : (I : ℂ) ^ 4 = 1 := I_pow_four
    fin_cases j
    · simp
    · simp
    · simp [show ((-1 : ℂ)) ^ 4 = 1 by norm_num]
    · exact (Even.neg_pow (by decide) I).trans h4

-- the rhombus with the vertices 2, i, -2, -i is not
theorem rhombus_not_regular : ¬ NR.IsRegularPolygon (![2, I, -2, -I] : Fin 4 → ℂ) := by
  rintro ⟨-, a, -, h⟩
  have h0 := h 0
  have h1 := h 1
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one] at h0 h1
  rw [I_pow_four] at h1
  rw [← h1] at h0
  norm_num at h0

-- a rectangle that is not a square: all vertices on the circle of radius 5
theorem rectangle_not_regular : ¬ NR.IsRegularPolygon (![3 + 4 * I, -3 + 4 * I, -3 - 4 * I, 3 - 4 * I] : Fin 4 → ℂ) := by
  rintro ⟨-, a, -, h⟩
  have h0 := h 0
  have h1 := h 1
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one] at h0 h1
  rw [← h1] at h0
  have := congrArg Complex.im h0
  norm_num [pow_succ, Complex.ext_iff] at this

-- repeated points are not a regular polygon, and neither is the zero vector
example : ¬ NR.IsRegularPolygon (![1, 1, -1, -1] : Fin 4 → ℂ) := by
  rintro ⟨h, -⟩
  have : (0 : Fin 4) = 1 := h (by simp)
  exact absurd this (by decide)
example {n : ℕ} (hn : 2 ≤ n) : ¬ NR.IsRegularPolygon (fun _ : Fin n => (0 : ℂ)) := by
  rintro ⟨-, a, ha, h⟩
  exact ha (by rw [← h ⟨0, by omega⟩, zero_pow (by omega)])

-- a translated square is not regular (the centre has to be 0)
example : ¬ NR.IsRegularPolygon (![2, 1 + I, 0, 1 - I] : Fin 4 → ℂ) := by
  rintro ⟨-, a, ha, h⟩
  have h2 := h 2
  apply ha
  rw [← h2]
  simp

-- n = 2: antipodal points
example (x : Fin 2 → ℂ) : NR.IsRegularPolygon x ↔ x 0 ≠ 0 ∧ x 1 = -x 0 := by
  constructor
  · rintro ⟨hi, a, ha, h⟩
    have h0 := h 0; have h1 := h 1
    refine ⟨fun h' => ha (by rw [← h0, h']; simp), ?_⟩
    have h2 : (x 1 - x 0) * (x 1 + x 0) = 0 := by ring_nf; rw [h0, h1]; ring
    rcases mul_eq_zero.1 h2 with h3 | h3
    · exact absurd (hi (sub_eq_zero.1 h3)) (by decide)
    · exact eq_neg_of_add_eq_zero_left h3
  · rintro ⟨h0, h1⟩
    refine ⟨?_, x 0 ^ 2, pow_ne_zero 2 h0, ?_⟩
    · intro i j h
      fin_cases i <;> fin_cases j <;> simp_all [self_eq_neg, neg_eq_self]
    · intro j; fin_cases j <;> simp [h1]

-- values of the potential: for the square 80 at z = 1 and at z = (3+4i)/5
example : NR.potential 4 0 ![1, I, -1, -I] 1 = 80 := by
  norm_num [NR.potential, Fin.sum_univ_four, Complex.normSq_apply]
example : NR.potential 4 0 ![1, I, -1, -I] (3 / 5 + 4 / 5 * I) = 80 := by
  norm_num [NR.potential, Fin.sum_univ_four, Complex.normSq_apply]
-- the rhombus: 746 at z = 1 and 314 at z = i, so the sum is not constant (checked directly)
example : NR.potential 4 0 ![2, I, -2, -I] 1 = 746 := by
  norm_num [NR.potential, Fin.sum_univ_four, Complex.normSq_apply]
example : NR.potential 4 0 ![2, I, -2, -I] I = 314 := by
  norm_num [NR.potential, Fin.sum_univ_four, Complex.normSq_apply]
example : ¬ NR.ConstOnCircle 4 0 ![2, I, -2, -I] := by
  rintro ⟨c, h⟩
  have h1 := h 1 (by simp)
  have h2 := h I (by simp)
  norm_num [NR.potential, Fin.sum_univ_four, Complex.normSq_apply] at h1 h2
  linarith
-- agrees with the theorem
example : ¬ NR.ConstOnCircle 4 0 ![2, I, -2, -I] := fun h =>
  rhombus_not_regular ((NR.constOnCircle_iff (by norm_num) le_rfl (fun h => by simpa using congrFun h 1)).1 h)
example : NR.ConstOnCircle 4 0 ![1, I, -1, -I] :=
  (NR.constOnCircle_iff (by norm_num) le_rfl (fun h => by simpa using congrFun h 1)).2 square_regular

-- the functions E_k for n = 3 : E_1 = 2 ∑ (H + 1 + |x_j|²) x_j, E_2 = ∑ x_j²
example (H : ℝ) (x : Fin 3 → ℂ) : NR.E 3 H 1 x = ∑ j, 2 * ((H + 1 + Complex.normSq (x j) : ℝ) : ℂ) * x j := by
  simp only [NR.E, NR.sys, NR.Gk, NR.coef]
  refine Finset.sum_congr rfl fun j _ => ?_
  push_cast; ring
example (H : ℝ) (x : Fin 3 → ℂ) : NR.E 3 H 2 x = ∑ j, x j ^ 2 := by
  simp only [NR.E, NR.sys, NR.Gk, NR.coef]
  refine Finset.sum_congr rfl fun j _ => ?_
  push_cast; ring
