import Lean.Replay
import JointProfiles

open Lean
open OMA.S_mo_378236 in
example : ∀ (n : ℕ), 0 < n → ∀ (a b : Fin n → ℕ),
    (profileOfSize a → profileOfSize b → cycleTotal a + cycleTotal b = n + 1 →
      jointCount a b * (∏ i : Fin n, (a i).factorial * (b i).factorial) =
        n * (cycleTotal a - 1).factorial * (cycleTotal b - 1).factorial) ∧
    (¬ (profileOfSize a ∧ profileOfSize b ∧ cycleTotal a + cycleTotal b = n + 1) →
      jointCount a b = 0) := OMA.solution

#print axioms OMA.solution
#check @OMA.solution

run_cmd do
  let env ← getEnv
  let ker := env.checked.get
  let roots := #[``OMA.solution]
  let standard := [``propext, ``Classical.choice, ``Quot.sound]
  let mut pending : Array Name := roots
  let mut decls : Std.HashMap Name ConstantInfo := {}
  let mut ax : Std.HashSet Name := {}
  let mut opaques : Nat := 0
  let mut project : Nat := 0
  while !pending.isEmpty do
    let name := pending.back!
    pending := pending.pop
    if decls.contains name then continue
    if name == `OMA.S_mo_378236.main then throwError "dependency on unproved source theorem"
    let some ci := ker.find? name | throwError "absent declaration {name}"
    if ci.name != name then throwError "bad name {name}"
    if ci.isUnsafe || ci.isPartial then throwError "unsafe/partial {name}"
    if let some idx := env.getModuleIdxFor? name then
      if (`JointProfiles).isPrefixOf env.header.moduleNames[idx.toNat]! || (`OMACheck).isPrefixOf env.header.moduleNames[idx.toNat]! then
        project := project + 1
    if let .axiomInfo _ := ci then
      unless standard.contains name do
        throwError "extra axiom {name}"
      ax := ax.insert name
    if let .opaqueInfo _ := ci then
      if (ci.value? (allowOpaque := true)).isNone then throwError "missing opaque body {name}"
      opaques := opaques + 1
    decls := decls.insert name ci
    -- getUsedConstantsAsSet visits the type and the body, including opaque bodies.
    for dep in ci.getUsedConstantsAsSet do
      if !decls.contains dep then pending := pending.push dep
    -- Also carry complete mutual inductive blocks and recursor reduction rules.
    if let .inductInfo val := ci then
      pending := pending ++ val.all.toArray
    if let .ctorInfo val := ci then
      pending := pending.push val.induct
    if let .recInfo val := ci then
      for rule in val.rules do
        pending := pending.push rule.ctor ++ rule.rhs.getUsedConstants
  unless ax.size == standard.length do
    throwError "expected all three standard axioms, found {ax.toArray}"
  logInfo m!"Dependency set {decls.size}, project {project}, axioms {ax.toArray}, opaques {opaques}"
  let fresh ← mkEmptyEnvironment 0
  let checked ← fresh.replay decls
  let replayed := checked.checked.get
  for (name, original) in decls do
    let some current := replayed.find? name | throwError "not replayed {name}"
    if current.type != original.type || current.levelParams != original.levelParams ||
        current.value? (allowOpaque := true) != original.value? (allowOpaque := true) then
      throwError "changed dependency {name}"
  for root in roots do
    let some (.thmInfo r) := replayed.find? root | throwError "not replayed {root}"
    let some (.thmInfo t) := ker.find? root | throwError "not a theorem {root}"
    if r.type != t.type || r.value != t.value || r.levelParams != t.levelParams then
      throwError "changed theorem {root}"
  logInfo m!"Kernel replay at trust level 0 succeeded for {decls.size} declarations."
  logInfo m!"Theorem types, universe parameters and proof bodies agree for {roots}"
