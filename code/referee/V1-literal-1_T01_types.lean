import NRConjecture.Literal
import Lean

/-! Test 1: the elaborated types, the axioms, and a mechanical check that the statements use no constant of the project. -/

open Lean Meta Elab Command

def myThms : List Name :=
  [``NR.Literal.theorem_1_1, ``NR.Literal.theorem_1_1_real_exponent, ``NR.Literal.theorem_1_2, ``NR.Literal.theorem_1_2_strict,
   ``NR.Literal.theorem_1_5_i_number, ``NR.Literal.theorem_1_5_i_nondegenerate, ``NR.Literal.theorem_1_5_i_stability,
   ``NR.Literal.theorem_1_3_iii, ``NR.Literal.theorem_1_4, ``NR.Literal.theorem_1_5_ii, ``NR.Literal.theorem_1_5_last]

/-- module in which a constant is declared -/
def modOf (env : Environment) (c : Name) : Name :=
  match env.getModuleIdxFor? c with
  | some i => env.header.moduleNames[i.toNat]!
  | none => `thisFile

run_cmd do
  let env ← getEnv
  for t in myThms do
    let some ci := env.find? t | throwError "missing {t}"
    let cs := ci.type.getUsedConstants
    let bad := cs.filter fun c => (`NRConjecture).isPrefixOf (modOf env c)
    logInfo m!"{t}: {cs.size} constants in the type; constants declared in NRConjecture.*: {bad}"

-- (which auxiliary theorems of the file mention constants of the project: see T08_complements.lean)

#print axioms NR.Literal.theorem_1_1
#print axioms NR.Literal.theorem_1_1_real_exponent
#print axioms NR.Literal.theorem_1_2
#print axioms NR.Literal.theorem_1_2_strict
#print axioms NR.Literal.theorem_1_5_i_number
#print axioms NR.Literal.theorem_1_5_i_nondegenerate
#print axioms NR.Literal.theorem_1_5_i_stability
#print axioms NR.Literal.theorem_1_3_iii
#print axioms NR.Literal.theorem_1_4
#print axioms NR.Literal.theorem_1_5_ii
#print axioms NR.Literal.theorem_1_5_last

set_option pp.parens true
set_option pp.coercions.types true
set_option pp.numericTypes true
set_option linter.all false
#check @NR.Literal.theorem_1_1
#check @NR.Literal.theorem_1_1_real_exponent
#check @NR.Literal.theorem_1_2
#check @NR.Literal.theorem_1_2_strict
#check @NR.Literal.theorem_1_5_i_number
#check @NR.Literal.theorem_1_5_i_nondegenerate
#check @NR.Literal.theorem_1_5_i_stability
#check @NR.Literal.theorem_1_3_iii
#check @NR.Literal.theorem_1_4
#check @NR.Literal.theorem_1_5_ii
#check @NR.Literal.theorem_1_5_last
