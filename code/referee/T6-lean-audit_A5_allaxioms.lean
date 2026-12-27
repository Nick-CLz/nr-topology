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
import Lean
open Lean

-- the union of the axioms used by ALL constants that are declared in the modules NRConjecture.* (own traversal, not #print axioms)
run_cmd Elab.Command.liftCoreM do
  let env ← getEnv
  let mut cnt : Nat := 0
  let mut mods : NameSet := {}
  let mut todo : Array Name := #[]
  for (n, _) in env.constants.toList do
    if let some i := env.getModuleIdxFor? n then
      let mn := env.header.moduleNames[i.toNat]!
      if (`NRConjecture).isPrefixOf mn then
        cnt := cnt + 1
        mods := mods.insert mn
        todo := todo.push n
  let mut seen : NameSet := {}
  let mut axs : Array Name := #[]
  let mut missing : Array Name := #[]
  let mut novalue : Array Name := #[]
  let mut total : Nat := 0
  while h : todo.size > 0 do
    let n := todo[todo.size - 1]
    todo := todo.pop
    if seen.contains n then continue
    seen := seen.insert n
    total := total + 1
    match env.find? n with
    | none => missing := missing.push n
    | some c =>
      if c.isAxiom then axs := axs.push n
      let mut used := c.type.getUsedConstants
      match c with
      | .thmInfo v => used := used ++ v.value.getUsedConstants
      | .defnInfo v => used := used ++ v.value.getUsedConstants
      | .opaqueInfo v => used := used ++ v.value.getUsedConstants
      | .inductInfo v => used := used ++ v.ctors.toArray
      | _ => pure ()
      for u in used do
        unless seen.contains u do todo := todo.push u
  logInfo m!"constants of the project: {cnt}, modules: {mods.size}, constants visited: {total}, missing: {missing}, axioms used by any of them: {axs}"
