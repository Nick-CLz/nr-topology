/-
Prints, for each main theorem, the axioms on which its proof depends.  Run (in this folder, after `lake build`):
  lake env lean Axioms.lean
Every line should end with [propext, Classical.choice, Quot.sound], the three standard axioms of Lean.
A gap (`sorry`) would appear as `sorryAx`.
-/
import NRConjecture
#print axioms NR.constOnCircle_iff
#print axioms NR.nikolov_rafailov
#print axioms NR.nikolov_rafailov_shifted
#print axioms NR.const_on_circle_iff
#print axioms NR.nikolov_rafailov_circle
#print axioms NR.not_const_of_exponent_ge
#print axioms NR.exponent_isRegularPolygon_iff
#print axioms NR.cosine_sum_nonneg
#print axioms NR.cosine_sum_pos
#print axioms NR.cosine_sum_eq_exp
#print axioms NR.potential_expansion
#print axioms NR.constOnCircle_iff_E
#print axioms NR.sys_rotate
#print axioms NR.nondegenerate
#print axioms NR.nondegenerate_E
#print axioms NR.isRegularPolygon_iff_exists
#print axioms NR.card_solutions
#print axioms NR.stability
#print axioms NR.exists_negative_shift
#print axioms NR.exists_irregular_of_lt_neg_one
#print axioms NR.shift_exists_irregular
#print axioms NR.shift_infinite_of_even
#print axioms NR.shift_ge_of_forall
#print axioms NR.shift_ge_of_card
#print axioms NR.shift_range_of_le_ten
#print axioms NR.shift_card_iff_of_le_ten
#print axioms NR.regular_of_monotone
#print axioms NR.exists_irregular_zero
#print axioms NR.regular_of_pair_test
#print axioms NR.regular_of_refined_pair_test
#print axioms NR.chord
#print axioms NR.regular_of_bounded_degree
#print axioms NR.exists_irregular_zero_of_bounded_degree
#print axioms NR.constOnCircle_iff_of_le_ten
