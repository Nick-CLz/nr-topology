import NRConjecture.Main
import NRConjecture.N3
import NRConjecture.Circle
import NRConjecture.Cosine
import NRConjecture.Exponent
import NRConjecture.Nondegenerate
import NRConjecture.Count
import NRConjecture.Stability
import NRConjecture.Negative
import NRConjecture.Limits
import NRConjecture.SmallN
import NRConjecture.Examples
import NRConjecture.Degree
import NRConjecture.Shift
import NRConjecture.KernelNeg
import NRConjecture.ShiftAll
import NRConjecture.StabilityNeg
import NRConjecture.RealExponent
open Lean

partial def nrClosure (env : Environment) (todo : List Name) (seen : NameSet) : NameSet :=
  match todo with
  | [] => seen
  | n :: rest =>
    if seen.contains n then nrClosure env rest seen else
    let isNR := match env.getModuleIdxFor? n with
      | none => false
      | some i => (`NRConjecture).isPrefixOf (env.header.moduleNames[i.toNat]!)
    if !isNR then nrClosure env rest seen else
    match env.find? n with
    | some (.defnInfo d) =>
      nrClosure env (d.type.getUsedConstants.toList ++ d.value.getUsedConstants.toList ++ rest) (seen.insert n)
    | some (.inductInfo d) => nrClosure env (d.type.getUsedConstants.toList ++ d.ctors ++ rest) (seen.insert n)
    | some (.ctorInfo d) => nrClosure env (d.type.getUsedConstants.toList ++ rest) (seen.insert n)
    | _ => nrClosure env rest seen

def groups : List (String × List Name) := [
 ("(a) 1.1 first", [`NR.constOnCircle_iff]),
 ("(a) 1.1 second", [`NR.not_const_of_real_exponent]),
 ("(a) 1.2", [`NR.cosine_sum_nonneg, `NR.cosine_sum_pos, `NR.cosine_sum_eq_exp]),
 ("(a) 3.1", [`NR.regular_of_pair_test]),
 ("(a) 7.4", [`NR.realExponent_iff]),
 ("(b) 1.3, 1.5", [`NR.card_solutions, `NR.constOnCircle_iff_E, `NR.nondegenerate_E, `NR.stability, `NR.exists_negative_shift,
    `NR.shift_exists_irregular, `NR.shift_infinite_of_even, `NR.shift_card_iff, `NR.stability_of_ge_neg_one, `NR.potential_expansion]),
 ("(c) 1.4", [`NR.shift_range]),
 ("(c) 9.1", [`NR.kernel_pos]),
 ("(d) 1.6", [`NR.regular_of_monotone, `NR.exists_irregular_zero]),
 ("(d) 8.6", [`NR.regular_of_refined_pair_test]),
 ("(d) 8.7", [`NR.chord]),
 ("(d) 8.5", [`NR.regular_of_bounded_degree, `NR.exists_irregular_zero_of_bounded_degree]),
 ("9.3, 9.7", [`NR.bet_odd_of_le_two, `NR.bet_even_of_le_two, `NR.bet_of_two_le, `NR.fsum_prod_nonneg])]

run_cmd do
  let env ← getEnv
  let mut all : NameSet := {}
  for (g, ns) in groups do
    let mut todo : List Name := []
    for n in ns do
      match env.find? n with
      | some c => todo := c.type.getUsedConstants.toList ++ todo
      | none => logError m!"missing {n}"
    let s := nrClosure env todo {}
    all := s.toList.foldl (fun a n => a.insert n) all
    logInfo m!"{g}: {s.toList}"
  let mut lines : Nat := 0
  let mut out : Array (Name × Name × Nat × Nat) := #[]
  for n in all.toList do
    if let some r ← findDeclarationRanges? n then
      let m := env.header.moduleNames[(env.getModuleIdxFor? n).get!.toNat]!
      out := out.push (n, m, r.range.pos.line, r.range.endPos.line)
      lines := lines + (r.range.endPos.line + 1 - r.range.pos.line)
  logInfo m!"all: {out}\ntotal lines (with doc strings) {lines}"
