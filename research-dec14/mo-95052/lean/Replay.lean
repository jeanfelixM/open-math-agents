import Lean.Replay
import Chord

open Lean

#print axioms ChordCheck.negative_of_mass
#check @ChordCheck.negative_of_mass
#print axioms ChordCheck.positive_of_mass
#check @ChordCheck.positive_of_mass
#print axioms ChordCheck.common_step
#check @ChordCheck.common_step
#print axioms ChordCheck.sum_pairs
#check @ChordCheck.sum_pairs
#print axioms ChordCheck.weight_change
#check @ChordCheck.weight_change
#print axioms ChordCheck.mass_change
#check @ChordCheck.mass_change
#print axioms ChordCheck.arc_sum
#check @ChordCheck.arc_sum
#print axioms ChordCheck.hit_sq
#check @ChordCheck.hit_sq
#print axioms ChordCheck.projection_bound
#check @ChordCheck.projection_bound
#print axioms ChordCheck.hit_formula
#check @ChordCheck.hit_formula
#print axioms ChordCheck.hit_measurable
#check @ChordCheck.hit_measurable
#print axioms ChordCheck.hit_pos
#check @ChordCheck.hit_pos
#print axioms ChordCheck.hit_finite
#check @ChordCheck.hit_finite
#print axioms ChordCheck.eval_law
#check @ChordCheck.eval_law
#print axioms ChordCheck.eval_indep
#check @ChordCheck.eval_indep
#print axioms ChordCheck.negative_of_survival
#check @ChordCheck.negative_of_survival
#print axioms ChordCheck.bounded_moments
#check @ChordCheck.bounded_moments

run_cmd do
  let env ← getEnv
  let ker := env.checked.get
  let roots := #[``ChordCheck.negative_of_mass, ``ChordCheck.positive_of_mass, ``ChordCheck.common_step, ``ChordCheck.sum_pairs, ``ChordCheck.weight_change, ``ChordCheck.mass_change, ``ChordCheck.arc_sum, ``ChordCheck.hit_sq, ``ChordCheck.projection_bound, ``ChordCheck.hit_formula, ``ChordCheck.hit_measurable, ``ChordCheck.hit_pos, ``ChordCheck.hit_finite, ``ChordCheck.eval_law, ``ChordCheck.eval_indep, ``ChordCheck.negative_of_survival, ``ChordCheck.bounded_moments]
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
    if name == `OMA.S_mo_95052.main then throwError "dependency on unproved source theorem"
    let some ci := ker.find? name | throwError "absent declaration {name}"
    if ci.name != name then throwError "bad name {name}"
    if ci.isUnsafe || ci.isPartial then throwError "unsafe/partial {name}"
    if let some idx := env.getModuleIdxFor? name then
      if (`Chord).isPrefixOf env.header.moduleNames[idx.toNat]! || (`Question).isPrefixOf env.header.moduleNames[idx.toNat]! then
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
