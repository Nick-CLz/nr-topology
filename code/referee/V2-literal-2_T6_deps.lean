import NRConjecture

/-! V2, test 6: the project definitions on which the statements of the listed theorems depend (recursively through definitions) -/

open Lean Meta Elab Command

def modOf (env : Environment) (n : Name) : Name :=
  match env.getModuleIdxFor? n with
  | some i => env.header.moduleNames[i.toNat]!
  | none => `thisFile

partial def visit (env : Environment) (n : Name) (seen : NameSet) : NameSet := Id.run do
  if seen.contains n then return seen
  if !(`NRConjecture).isPrefixOf (modOf env n) then return seen
  let some ci := env.find? n | return seen
  let mut s := seen.insert n
  for c in ci.type.getUsedConstants do s := visit env c s
  -- the values of definitions (not of theorems) belong to the meaning of a statement
  match ci with
  | .defnInfo d => for c in d.value.getUsedConstants do s := visit env c s
  | .opaqueInfo d => for c in d.value.getUsedConstants do s := visit env c s
  | _ => pure ()
  return s

elab "#deps " n:ident : command => do
  let env ← getEnv
  let some ci := env.find? n.getId | throwError "unknown {n.getId}"
  let mut s : NameSet := {}
  for c in ci.type.getUsedConstants do s := visit env c s
  let l := (s.toList.filter fun c => match env.find? c with | some (.thmInfo _) => false | _ => true).map
    fun c => s!"{c}[{(modOf env c).getString!}]"
  logInfo m!"DEPS {n.getId}: {String.intercalate ", " l}"

#deps NR.constOnCircle_iff
#deps NR.nikolov_rafailov
#deps NR.nikolov_rafailov_shifted
#deps NR.const_on_circle_iff
#deps NR.nikolov_rafailov_circle
#deps NR.not_const_of_exponent_ge
#deps NR.exponent_isRegularPolygon_iff
#deps NR.not_const_of_real_exponent
#deps NR.realExponent_iff
#deps NR.isRegularPolygon_iff_exists
#deps NR.cosine_sum_nonneg
#deps NR.cosine_sum_pos
#deps NR.cosine_sum_eq_exp
#deps NR.potential_expansion
#deps NR.constOnCircle_iff_E
#deps NR.sys_rotate
#deps NR.nondegenerate
#deps NR.nondegenerate_E
#deps NR.card_solutions
#deps NR.stability
#deps NR.exists_negative_shift
#deps NR.shift_range
#deps NR.shift_card_iff
#deps NR.constOnCircle_iff_of_ge_neg_one
#deps NR.stability_of_ge_neg_one
#deps NR.exists_irregular_of_lt_neg_one
#deps NR.shift_exists_irregular
#deps NR.shift_infinite_of_even
#deps NR.shift_ge_of_forall
#deps NR.shift_ge_of_card
#deps NR.regular_of_monotone
#deps NR.exists_irregular_zero
#deps NR.regular_of_bounded_degree
#deps NR.exists_irregular_zero_of_bounded_degree
#deps NR.constOnCircle_iff_of_le_ten
#deps NR.shift_range_of_le_ten
#deps NR.shift_card_iff_of_le_ten
#deps NR.regular_of_pair_test
#deps NR.regular_of_refined_pair_test
#deps NR.chord
#deps NR.kernel_sum_nonneg
#deps NR.cone_logDeriv
#deps NR.rexp_cone
#deps NR.rexp_kernel
#deps NR.bet_sub_kap_le
#deps NR.bet_of_two_le
#deps NR.kneg_abs_le
#deps NR.fsum_prod_nonneg
#deps NR.kernel_pos
#deps NR.stabneg_regular_of_zero
#deps NR.AsStated.theorem_1_2
#deps NR.AsStated.theorem_1_2_strict
#deps NR.AsStated.theorem_7_1
#deps NR.AsStated.K_iff
#deps NR.AsStated.cone_iff
#deps NR.AsStated.lemma_7_5_i_const
#deps NR.AsStated.lemma_7_5_i_cone
#deps NR.AsStated.lemma_7_5_i_closed
#deps NR.AsStated.lemma_7_5_i_restrict
#deps NR.AsStated.lemma_7_5_ii
#deps NR.AsStated.lemma_7_5_iii
#deps NR.AsStated.lemma_7_5_iv
#deps NR.AsStated.g_coefficient
#deps NR.AsStated.lemma_7_6_ode
#deps NR.AsStated.lemma_7_6_recursion
#deps NR.AsStated.lemma_7_6_top
#deps NR.AsStated.lemma_7_6_cone
#deps NR.AsStated.remark_7_7
#deps NR.AsStated.theorem_9_1
#deps NR.AsStated.lemma_9_3
#deps NR.AsStated.corollary_9_4
#deps NR.AsStated.proposition_9_7
#deps NR.AsStated.lemma_9_9_zeros
#deps NR.AsStated.lemma_9_9_kernel
#deps NR.Literal.theorem_1_1
#deps NR.Literal.theorem_1_1_real_exponent
#deps NR.Literal.theorem_1_2
#deps NR.Literal.theorem_1_2_strict
#deps NR.Literal.theorem_1_5_i_number
#deps NR.Literal.theorem_1_5_i_nondegenerate
#deps NR.Literal.theorem_1_5_i_stability
#deps NR.Literal.theorem_1_3_iii
#deps NR.Literal.theorem_1_4
#deps NR.Literal.theorem_1_5_ii
#deps NR.Literal.theorem_1_5_last
#deps NR.Literal.theorem_1_6_i
#deps NR.Literal.theorem_1_6_ii
#deps NR.Literal.proposition_4_1
#deps NR.Literal.proposition_8_5_i
#deps NR.Literal.proposition_8_5_ii
#deps NR.Literal.lemma_2_1_positive
#deps NR.Literal.lemma_2_3
#deps NR.Literal.theorem_7_4
