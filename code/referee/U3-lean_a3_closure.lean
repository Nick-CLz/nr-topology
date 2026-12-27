import NRConjecture
open Lean Elab Command

/-- definitions (not theorems) in the namespace NR on which the constants in `todo` depend; statements of theorems only -/
partial def nrClosure (env : Environment) : List Name → NameSet → NameSet
  | [], seen => seen
  | c :: todo, seen =>
    if seen.contains c || c.getRoot != `NR then nrClosure env todo seen
    else match env.find? c with
      | none => nrClosure env todo (seen.insert c)
      | some ci =>
        let e1 := ci.type.getUsedConstants.toList
        let e2 := match ci with
          | .defnInfo d => d.value.getUsedConstants.toList
          | .opaqueInfo d => d.value.getUsedConstants.toList
          | .inductInfo i => i.ctors
          | .ctorInfo i => [i.induct]
          | .recInfo i => i.all
          | _ => []
        nrClosure env (e1 ++ e2 ++ todo) (seen.insert c)

def showClosure (env : Environment) (thms : List Name) : List Name :=
  let start := thms.flatMap fun t => match env.find? t with
    | some ci => ci.type.getUsedConstants.toList
    | none => [`MISSING ++ t]
  let s := nrClosure env start {}
  (s.toList.filter fun n => !n.isInternalDetail && !(n.toString.splitOn "match_").length > 1).mergeSort (fun a b => a.toString ≤ b.toString)

def kindOf (env : Environment) (n : Name) : String := match env.find? n with
  | some (.defnInfo _) => "def" | some (.thmInfo _) => "thm" | some (.inductInfo _) => "ind" | some (.ctorInfo _) => "ctor"
  | some (.opaqueInfo _) => "opaque" | some (.axiomInfo _) => "AXIOM" | some (.recInfo _) => "rec" | some (.quotInfo _) => "quot" | none => "NONE"

def groups : List (String × List Name) := [
  ("T1.1 table first row", [`NR.constOnCircle_iff, `NR.nikolov_rafailov, `NR.nikolov_rafailov_shifted, `NR.const_on_circle_iff, `NR.nikolov_rafailov_circle]),
  ("T1.1 second", [`NR.not_const_of_real_exponent]),
  ("T1.1 second, integers", [`NR.not_const_of_exponent_ge]),
  ("T1.2", [`NR.cosine_sum_nonneg, `NR.cosine_sum_pos, `NR.cosine_sum_eq_exp, `NR.AsStated.theorem_1_2, `NR.AsStated.theorem_1_2_strict]),
  ("T1.3", [`NR.potential_expansion, `NR.constOnCircle_iff_E, `NR.sys_rotate, `NR.nondegenerate, `NR.nondegenerate_E, `NR.card_solutions, `NR.stability, `NR.exists_negative_shift]),
  ("T1.4", [`NR.shift_range, `NR.constOnCircle_iff_of_ge_neg_one, `NR.shift_ge_of_forall, `NR.exists_irregular_of_lt_neg_one]),
  ("T1.5", [`NR.shift_card_iff, `NR.shift_ge_of_card, `NR.stability_of_ge_neg_one, `NR.shift_exists_irregular, `NR.shift_infinite_of_even]),
  ("T1.6", [`NR.regular_of_monotone, `NR.exists_irregular_zero]),
  ("P3.1, L8.6", [`NR.regular_of_pair_test, `NR.regular_of_refined_pair_test]),
  ("T7.4", [`NR.realExponent_iff]),
  ("T7.4 integers", [`NR.exponent_isRegularPolygon_iff]),
  ("L8.7", [`NR.chord]),
  ("P8.5", [`NR.regular_of_bounded_degree, `NR.exists_irregular_zero_of_bounded_degree]),
  ("AsStated T7.1", [`NR.AsStated.theorem_7_1]),
  ("AsStated L7.5 without cone_iff", [`NR.AsStated.lemma_7_5_i_const, `NR.AsStated.lemma_7_5_i_cone, `NR.AsStated.lemma_7_5_i_closed, `NR.AsStated.lemma_7_5_i_restrict, `NR.AsStated.lemma_7_5_ii, `NR.AsStated.lemma_7_5_iii, `NR.AsStated.lemma_7_5_iv]),
  ("AsStated.cone_iff", [`NR.AsStated.cone_iff]),
  ("AsStated.K_iff", [`NR.AsStated.K_iff]),
  ("AsStated L7.6", [`NR.AsStated.g_coefficient, `NR.AsStated.lemma_7_6_ode, `NR.AsStated.lemma_7_6_recursion, `NR.AsStated.lemma_7_6_top, `NR.AsStated.lemma_7_6_cone]),
  ("AsStated R7.7", [`NR.AsStated.remark_7_7]),
  ("AsStated Section 9", [`NR.AsStated.theorem_9_1, `NR.AsStated.lemma_9_3, `NR.AsStated.corollary_9_4, `NR.AsStated.proposition_9_7, `NR.AsStated.lemma_9_9_zeros, `NR.AsStated.lemma_9_9_kernel]),
  ("other cone_logDeriv", [`NR.cone_logDeriv]), ("other rexp_cone", [`NR.rexp_cone]), ("other rexp_kernel", [`NR.rexp_kernel]), ("other kernel_sum_nonneg", [`NR.kernel_sum_nonneg]),
  ("other bet", [`NR.bet_sub_kap_le, `NR.bet_of_two_le]), ("other kneg_abs_le", [`NR.kneg_abs_le]), ("other fsum_prod_nonneg", [`NR.fsum_prod_nonneg]),
  ("other kernel_pos", [`NR.kernel_pos]), ("other stabneg_regular_of_zero", [`NR.stabneg_regular_of_zero]),
  ("other le_ten", [`NR.constOnCircle_iff_of_le_ten, `NR.shift_range_of_le_ten, `NR.shift_card_iff_of_le_ten]),
  ("isRegularPolygon_iff_exists", [`NR.isRegularPolygon_iff_exists])]

run_cmd do
  let env ← getEnv
  for (t, l) in groups do
    logInfo m!"{t}: {(showClosure env l).map fun n => (n, kindOf env n)}"
  let intro18 := (groups.take 13).flatMap (·.2)
  let u := showClosure env intro18
  logInfo m!"UNION (first 13 groups) {u.length}: {u}"
  let noInt := ((groups.take 13).filter fun g => g.1 != "T1.1 second, integers" && g.1 != "T7.4 integers").flatMap (·.2)
  let u2 := showClosure env noInt
  logInfo m!"UNION without the integer versions {u2.length}: {u2}"
  let all := groups.flatMap (·.2)
  let u3 := showClosure env all
  logInfo m!"UNION all {all.length} theorems, {u3.length}: {u3}"
  -- are there axioms, opaque constants or unsafe/partial definitions in the namespace NR?
  let mut bad : List Name := []
  let mut nthm : Nat := 0
  let mut ndef : Nat := 0
  for (n, ci) in env.constants.toList do
    if n.getRoot == `NR then
      match ci with
      | .axiomInfo _ => bad := n :: bad
      | .opaqueInfo _ => bad := n :: bad
      | .thmInfo _ => nthm := nthm + 1
      | .defnInfo d => ndef := ndef + 1; if d.safety != .safe then bad := n :: bad
      | _ => pure ()
  logInfo m!"axioms/opaque/unsafe in NR: {bad}; theorems {nthm}, definitions {ndef}"
