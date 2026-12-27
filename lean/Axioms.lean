/-
Prints, for each main theorem, the axioms on which its proof depends.  Run (in this folder, after `lake build`):
  lake env lean Axioms.lean
Every line should end with [propext, Classical.choice, Quot.sound], the three standard axioms of Lean.
A gap (`sorry`) would appear as `sorryAx`.
-/
import NRConjecture

-- Theorem 1.1 (constancy on the unit circle, on other circles, real exponents), Theorem 7.4
#print axioms NR.constOnCircle_iff
#print axioms NR.nikolov_rafailov
#print axioms NR.nikolov_rafailov_shifted
#print axioms NR.const_on_circle_iff
#print axioms NR.nikolov_rafailov_circle
#print axioms NR.not_const_of_exponent_ge
#print axioms NR.exponent_isRegularPolygon_iff
#print axioms NR.not_const_of_real_exponent
#print axioms NR.realExponent_iff
#print axioms NR.isRegularPolygon_iff_exists

-- Theorem 1.2
#print axioms NR.cosine_sum_nonneg
#print axioms NR.cosine_sum_pos
#print axioms NR.cosine_sum_eq_exp

-- Theorem 1.3
#print axioms NR.potential_expansion
#print axioms NR.constOnCircle_iff_E
#print axioms NR.sys_rotate
#print axioms NR.nondegenerate
#print axioms NR.nondegenerate_E
#print axioms NR.card_solutions
#print axioms NR.stability
#print axioms NR.exists_negative_shift

-- Theorems 1.4 and 1.5
#print axioms NR.shift_range
#print axioms NR.shift_card_iff
#print axioms NR.constOnCircle_iff_of_ge_neg_one
#print axioms NR.stability_of_ge_neg_one
#print axioms NR.exists_irregular_of_lt_neg_one
#print axioms NR.shift_exists_irregular
#print axioms NR.shift_infinite_of_even
#print axioms NR.shift_ge_of_forall
#print axioms NR.shift_ge_of_card

-- Theorem 1.6 and Proposition 8.5
#print axioms NR.regular_of_monotone
#print axioms NR.exists_irregular_zero
#print axioms NR.regular_of_bounded_degree
#print axioms NR.exists_irregular_zero_of_bounded_degree
#print axioms NR.constOnCircle_iff_of_le_ten
#print axioms NR.shift_range_of_le_ten
#print axioms NR.shift_card_iff_of_le_ten

-- Proposition 3.1, Lemmas 8.6 and 8.7
#print axioms NR.regular_of_pair_test
#print axioms NR.regular_of_refined_pair_test
#print axioms NR.chord

-- Sections 7.1 and 9 in the form in which they are used
#print axioms NR.kernel_sum_nonneg
#print axioms NR.cone_logDeriv
#print axioms NR.rexp_cone
#print axioms NR.rexp_kernel
#print axioms NR.bet_sub_kap_le
#print axioms NR.bet_of_two_le
#print axioms NR.kneg_abs_le
#print axioms NR.fsum_prod_nonneg
#print axioms NR.kernel_pos
#print axioms NR.stabneg_regular_of_zero

-- The same results, and Theorem 7.1, in the literal form of the paper (`AsStated.lean`)
#print axioms NR.AsStated.theorem_1_2
#print axioms NR.AsStated.theorem_1_2_strict
#print axioms NR.AsStated.theorem_7_1
#print axioms NR.AsStated.K_iff
#print axioms NR.AsStated.cone_iff
#print axioms NR.AsStated.lemma_7_5_i_const
#print axioms NR.AsStated.lemma_7_5_i_cone
#print axioms NR.AsStated.lemma_7_5_i_closed
#print axioms NR.AsStated.lemma_7_5_i_restrict
#print axioms NR.AsStated.lemma_7_5_ii
#print axioms NR.AsStated.lemma_7_5_iii
#print axioms NR.AsStated.lemma_7_5_iv
#print axioms NR.AsStated.g_coefficient
#print axioms NR.AsStated.lemma_7_6_ode
#print axioms NR.AsStated.lemma_7_6_recursion
#print axioms NR.AsStated.lemma_7_6_top
#print axioms NR.AsStated.lemma_7_6_cone
#print axioms NR.AsStated.remark_7_7
#print axioms NR.AsStated.theorem_9_1
#print axioms NR.AsStated.lemma_9_3
#print axioms NR.AsStated.corollary_9_4
#print axioms NR.AsStated.proposition_9_7
#print axioms NR.AsStated.lemma_9_9_zeros
#print axioms NR.AsStated.lemma_9_9_kernel

-- the same results once more, stated with the notions of Mathlib only (file `Literal`)
#print axioms NR.Literal.theorem_1_1
#print axioms NR.Literal.theorem_1_1_real_exponent
#print axioms NR.Literal.theorem_1_2
#print axioms NR.Literal.theorem_1_2_strict
#print axioms NR.Literal.theorem_1_3_i_section
#print axioms NR.Literal.theorem_1_3_i_zeros
#print axioms NR.Literal.theorem_1_5_i_number
#print axioms NR.Literal.theorem_1_5_i_nondegenerate
#print axioms NR.Literal.theorem_1_5_i_index
#print axioms NR.Literal.theorem_1_5_i_stability
#print axioms NR.Literal.theorem_1_3_iii
#print axioms NR.Literal.theorem_1_4
#print axioms NR.Literal.theorem_1_5_ii
#print axioms NR.Literal.theorem_1_5_last
#print axioms NR.Literal.theorem_1_6_i
#print axioms NR.Literal.theorem_1_6_ii
#print axioms NR.Literal.proposition_4_1
#print axioms NR.Literal.proposition_8_5_i
#print axioms NR.Literal.proposition_8_5_ii
#print axioms NR.Literal.lemma_2_1_positive
#print axioms NR.Literal.lemma_2_3
#print axioms NR.Literal.theorem_7_4
