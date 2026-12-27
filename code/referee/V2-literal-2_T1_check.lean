import NRConjecture.Literal

/-! V2, test 1: statements as elaborated, axioms, and constants of the project that occur in the statements -/

open Lean Meta Elab Command

/-- all constants that occur in `e` -/
def constsOf (e : Expr) : NameSet := e.foldConsts {} fun n s => s.insert n

/-- the module of a declaration -/
def modOf (env : Environment) (n : Name) : Name :=
  match env.getModuleIdxFor? n with
  | some i => env.header.moduleNames[i.toNat]!
  | none => `thisFile

elab "#project_consts " n:ident : command => do
  let env ← getEnv
  let some ci := env.find? n.getId | throwError "unknown {n.getId}"
  let cs := (constsOf ci.type).toList
  let own := cs.filter fun c => (`NRConjecture).isPrefixOf (modOf env c)
  let mods := (cs.map (modOf env)).eraseDups.filter fun m => ¬ (`Mathlib).isPrefixOf m ∧ ¬ (`Init).isPrefixOf m
  logInfo m!"{n.getId}: {cs.length} constants in the statement, of the project: {own}; modules outside Mathlib and Init: {mods}"

#project_consts NR.Literal.theorem_1_1
#project_consts NR.Literal.theorem_1_1_real_exponent
#project_consts NR.Literal.theorem_1_2
#project_consts NR.Literal.theorem_1_2_strict
#project_consts NR.Literal.theorem_1_5_i_number
#project_consts NR.Literal.theorem_1_5_i_nondegenerate
#project_consts NR.Literal.theorem_1_5_i_stability
#project_consts NR.Literal.theorem_1_3_iii
#project_consts NR.Literal.theorem_1_4
#project_consts NR.Literal.theorem_1_5_ii
#project_consts NR.Literal.theorem_1_5_last
#project_consts NR.Literal.theorem_1_6_i
#project_consts NR.Literal.theorem_1_6_ii
#project_consts NR.Literal.proposition_4_1
#project_consts NR.Literal.proposition_8_5_i
#project_consts NR.Literal.proposition_8_5_ii
#project_consts NR.Literal.lemma_2_1_positive
#project_consts NR.Literal.lemma_2_3
#project_consts NR.Literal.theorem_7_4
-- the auxiliary theorems of the same file
#project_consts NR.Literal.const_iff
#project_consts NR.Literal.enorm2_eq
#project_consts NR.Literal.mk_eq_iff
#project_consts NR.Literal.card_iff
#project_consts NR.Literal.E_eq_integral
#project_consts NR.Literal.nodeProd_eq_choose
#project_consts NR.Literal.integral_sub_cos
#project_consts NR.Literal.two_le_cc
#project_consts NR.Literal.f0_eq

#print axioms NR.Literal.theorem_1_6_i
#print axioms NR.Literal.theorem_1_6_ii
#print axioms NR.Literal.proposition_4_1
#print axioms NR.Literal.proposition_8_5_i
#print axioms NR.Literal.proposition_8_5_ii
#print axioms NR.Literal.lemma_2_1_positive
#print axioms NR.Literal.lemma_2_3
#print axioms NR.Literal.theorem_7_4

set_option pp.coercions.types true
set_option pp.numericTypes true
set_option pp.funBinderTypes true
#check @NR.Literal.theorem_1_6_i
#check @NR.Literal.theorem_1_6_ii
#check @NR.Literal.proposition_4_1
#check @NR.Literal.proposition_8_5_i
#check @NR.Literal.proposition_8_5_ii
#check @NR.Literal.lemma_2_1_positive
#check @NR.Literal.lemma_2_3
#check @NR.Literal.theorem_7_4
