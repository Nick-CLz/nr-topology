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
-- all axioms, opaque, unsafe or partial constants that come from the modules NRConjecture.*, and all axioms of the environment
run_cmd do
  let env ← getEnv
  let mut nr : Nat := 0
  let mut thms : Nat := 0
  let mut defs : Array Name := #[]
  let mut bad : Array (Name × String) := #[]
  let mut axs : Array Name := #[]
  let mut insts : Array Name := #[]
  for (n, c) in env.constants.toList do
    if c.isAxiom then axs := axs.push n
    match env.getModuleIdxFor? n with
    | none => pure ()
    | some i =>
      let m := env.header.moduleNames[i.toNat]!
      if (`NRConjecture).isPrefixOf m then
        nr := nr + 1
        match c with
        | .axiomInfo _ => bad := bad.push (n, "axiom")
        | .opaqueInfo _ => bad := bad.push (n, "opaque")
        | .thmInfo _ => thms := thms + 1
        | .defnInfo d => do
            if d.safety != .safe then bad := bad.push (n, "unsafe or partial")
            unless n.isInternalDetail do defs := defs.push n
        | _ => pure ()
        if (Lean.Compiler.getImplementedBy? env n).isSome then bad := bad.push (n, "implemented_by")
        if isExtern env n then bad := bad.push (n, "extern")
        if (← Elab.Command.liftCoreM (Meta.isInstance n)) then insts := insts.push n
  logInfo m!"constants from NRConjecture.*: {nr}, theorems: {thms}"
  logInfo m!"suspicious: {bad}"
  logInfo m!"instances: {insts}"
  logInfo m!"axioms in the whole environment: {axs}"
  logInfo m!"definitions: {defs.qsort (fun a b => a.toString < b.toString)}"
