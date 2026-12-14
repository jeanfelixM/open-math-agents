import Lean.Replay
import Extensions

open Lean MeanderSchur OMA.S_mo_479341

example : ∀ n : ℕ, SchurPositive (∑ u : Matching n, ∑ v : Matching n, meander n u v) :=
  MeanderSchur.entry_sum

example : ∀ n : ℕ, SchurPositive (meander n).det :=
  MeanderSchur.meander_determinant

example (n : ℕ) {I : Type} [Fintype I] [DecidableEq I] (u : I → Matching n) :
    SchurPositive ((meander n).submatrix u u).det := MeanderSchur.meander_principal n u

example (n : ℕ) {I : Type} [Fintype I] [DecidableEq I] (a : I → Matching n → ℚ) :
    SchurPositive (Matrix.det (Matrix.of fun i j =>
      ∑ u, ∑ v, MvPolynomial.C (a i u * a j v) * meander n u v)) :=
  MeanderSchur.meander_compression n a

example : ∀ f g : OMA.S_mo_479341.Sym, SchurPositive f → SchurPositive g →
    SchurPositive (f*g) := fun _ _ hf hg => MeanderSchur.product_positive hf hg

example (n m : ℕ) (a : Fin m → Matching n → ℚ) (p : Nat.Partition (Fintype.card (Fin m))) :
    SchurPositive (∑ σ : Equiv.Perm (Fin m), MvPolynomial.C (charQ p σ) *
      ∏ i, ∑ u, ∑ v, MvPolynomial.C (a (σ i) u * a i v) * meander n u v) :=
  MeanderSchur.meander_immanant n m a p

#print axioms MeanderSchur.product_positive
#print axioms MeanderSchur.meander_immanant
#check @MeanderSchur.product_positive
#check @MeanderSchur.meander_immanant
#check @MeanderSchur.entry_sum
#check @MeanderSchur.weighted
#check @MeanderSchur.arch_decomposition
#check @MeanderSchur.cycleSym_eq
#check @MeanderSchur.gram_kernel
#check @MeanderSchur.square_expansion
#check @MeanderSchur.square_positive
#check @MeanderSchur.compress_det
#check @MeanderSchur.meander_compression
#check @MeanderSchur.meander_principal
#check @MeanderSchur.meander_determinant
#print axioms MeanderSchur.entry_sum
#print axioms MeanderSchur.meander_compression
#print axioms MeanderSchur.meander_determinant

run_cmd do
  let env ← getEnv
  let ker := env.checked.get
  let roots := #[``MeanderSchur.entry_sum,
    ``MeanderSchur.weighted,
    ``MeanderSchur.arch_decomposition,
    ``MeanderSchur.cycleSym_eq,
    ``MeanderSchur.gram_kernel,
    ``MeanderSchur.square_expansion,
    ``MeanderSchur.square_positive,
    ``MeanderSchur.compress_det,
    ``MeanderSchur.meander_compression,
    ``MeanderSchur.meander_principal,
    ``MeanderSchur.meander_determinant,
    ``MeanderSchur.product_positive,
    ``MeanderSchur.schur_mul,
    ``MeanderSchur.meander_immanant,
    ``MeanderSchur.compress_imm,
    ``MeanderSchur.schur_as_square]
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
    if name == `OMA.S_mo_479341.main then throwError "dependency on unproved source theorem"
    let some ci := ker.find? name | throwError "absent declaration {name}"
    if ci.name != name then throwError "bad name {name}"
    if ci.isUnsafe || ci.isPartial then throwError "unsafe/partial {name}"
    if let some idx := env.getModuleIdxFor? name then
      if (`Extensions).isPrefixOf env.header.moduleNames[idx.toNat]! || (`MeanderSchur).isPrefixOf env.header.moduleNames[idx.toNat]! || (`ClassicalTheory).isPrefixOf env.header.moduleNames[idx.toNat]! then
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

