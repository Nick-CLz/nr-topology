import NRConjecture
open Lean

/-- definitions of the project (no theorems, no auxiliary names) in the statement of `n`, transitively through definitions -/
partial def projDeps (env : Environment) (e : Expr) (seen : Std.HashSet Name) : Std.HashSet Name := Id.run do
  let mut s := seen
  for c in e.getUsedConstants do
    if s.contains c then continue
    match env.find? c with
    | some (.defnInfo d) =>
      if (env.getModuleIdxFor? c).any (fun i => (env.header.moduleNames[i.toNat]!).getRoot == `NRConjecture) then
        s := s.insert c
        s := projDeps env d.type s
        s := projDeps env d.value s
    | some (.inductInfo d) =>
      if (env.getModuleIdxFor? c).any (fun i => (env.header.moduleNames[i.toNat]!).getRoot == `NRConjecture) then
        s := s.insert c
        s := projDeps env d.type s
    | some (.opaqueInfo _) =>
      if (env.getModuleIdxFor? c).any (fun i => (env.header.moduleNames[i.toNat]!).getRoot == `NRConjecture) then s := s.insert c
    | _ => continue
  return s

def namesList : IO (List Name) := do
  let t ← IO.FS.readFile "lean/scratch/names.txt"
  return (t.splitOn "\n").filterMap fun l => let l := l.trimAscii.toString; if l.isEmpty then none else some l.toName

run_cmd do
  let env ← getEnv
  for n in (← namesList) do
    match env.find? n with
    | none => logInfo m!"MISSING {n}"
    | some c =>
      let s := (projDeps env c.type {}).toList.map toString |>.mergeSort (fun a b => decide (a ≤ b))
      IO.println s!"{n} :: {" ".intercalate s}"
