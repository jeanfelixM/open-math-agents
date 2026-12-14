import Lean.Replay
import RibbonGeometry

open Lean
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.Covered.restrict
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.Between.symm
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.active_iff_mem
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.skew_convex
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.cellAt_near_le
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.active_between_near
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.active_between
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.active_between_span
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.cell_has_label
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.content_occupied_iff
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.label_between_near
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.label_between_span
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.step_exists
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.birth_side
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.death_side
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.lower_injective
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.upper_injective
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.birth_before
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.death_after
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.death_birth_same
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.middle
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.single_run_middle
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.northeast_of_bruhat
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.southwest_of_bruhat
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.balanced_same
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.feasible_gap_iff
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.feasible_covered
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.nested_feasible
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.feasible_lower_ideal_lists
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.feasible_lower_ideal
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.ribbon_product_zero
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.Run.of_active
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.Run.endpoints
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.Run.labels
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.Run.indices
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.Run.middle_exists
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.Run.preserves_lists
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.Run.preserves
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.upperPrefixCount_rev_split
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.bruhat_of_left_rev
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.bruhat_left_rev_iff
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.immanant_zero_of_lower_ideal
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.immanant_zero_of_infeasible
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.immanant_zero_of_infeasible_lists
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.schurPositive_of_infeasible
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.run_exists
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.Run.unique
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.RunBalanced.balanced
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.Balanced.runBalanced
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.feasible_lower_ideal_runs
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.schurPositive_of_infeasible_runs
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.bruhat_one
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.feasible_iff_identity
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.dimension_add_ends
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.dimension_formula
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.dimensions_equal
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.single_run_sort
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.SortedOutside.comparisons
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.SortedOutside.central
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.SortedOutside.expanded_order
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.SortedOutside.feasible_iff
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.SortedOutside.central_dimension
#check @OMA.S_arxiv_2605_12880.RibbonGeometry.Run.sort_all

run_cmd do
  let env ← getEnv
  let ker := env.checked.get
  let roots := #[
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.Covered.restrict,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.Between.symm,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.active_iff_mem,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.skew_convex,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.cellAt_near_le,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.active_between_near,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.active_between,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.active_between_span,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.cell_has_label,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.content_occupied_iff,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.label_between_near,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.label_between_span,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.step_exists,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.birth_side,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.death_side,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.lower_injective,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.upper_injective,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.birth_before,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.death_after,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.death_birth_same,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.middle,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.single_run_middle,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.northeast_of_bruhat,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.southwest_of_bruhat,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.balanced_same,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.feasible_gap_iff,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.feasible_covered,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.nested_feasible,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.feasible_lower_ideal_lists,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.feasible_lower_ideal,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.ribbon_product_zero,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.Run.of_active,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.Run.endpoints,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.Run.labels,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.Run.indices,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.Run.middle_exists,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.Run.preserves_lists,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.Run.preserves,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.upperPrefixCount_rev_split,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.bruhat_of_left_rev,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.bruhat_left_rev_iff,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.immanant_zero_of_lower_ideal,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.immanant_zero_of_infeasible,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.immanant_zero_of_infeasible_lists,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.schurPositive_of_infeasible,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.run_exists,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.Run.unique,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.RunBalanced.balanced,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.Balanced.runBalanced,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.feasible_lower_ideal_runs,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.schurPositive_of_infeasible_runs,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.bruhat_one,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.feasible_iff_identity,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.dimension_add_ends,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.dimension_formula,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.dimensions_equal,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.single_run_sort,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.SortedOutside.comparisons,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.SortedOutside.central,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.SortedOutside.expanded_order,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.SortedOutside.feasible_iff,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.SortedOutside.central_dimension,
    ``OMA.S_arxiv_2605_12880.RibbonGeometry.Run.sort_all]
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
    if name == `OMA.S_arxiv_2605_12880.main then throwError "dependency on unproved source theorem"
    let some ci := ker.find? name | throwError "absent declaration {name}"
    if ci.name != name then throwError "bad name {name}"
    if ci.isUnsafe || ci.isPartial then throwError "unsafe/partial {name}"
    if let some idx := env.getModuleIdxFor? name then
      if (`RibbonGeometry).isPrefixOf env.header.moduleNames[idx.toNat]! || (`OMACheck).isPrefixOf env.header.moduleNames[idx.toNat]! then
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
