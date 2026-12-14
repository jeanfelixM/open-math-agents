import Mathlib

/-!
# Joint cycle profiles by deleting a fixed point

MathOverflow 378236, posed by combinatorix_curious.
The formula is classical, see Bédard and Goupil (1992), Theorem 3.1,
and Goulden and Jackson (1992), Theorem 2.2.
Here we count all choices of the long cycle at once, remove a leaf,
then use conjugation to recover the section at the prescribed cycle.

This proof was developed independently with Codex.
The statement and definition credit goes to the Left to Solve contributors,
in particular @romechenko for statements/mo-378236.lean.
-/

namespace OMA.S_mo_378236

open Equiv

noncomputable def cyclesOfLength {n : ℕ} (g : Perm (Fin n)) (d : ℕ) : ℕ :=
  if d = 1 then n - g.support.card else g.cycleType.count d

def profileOfSize {n : ℕ} (a : Fin n → ℕ) : Prop :=
  (∑ i : Fin n, (i.val + 1) * a i) = n

def cycleTotal {n : ℕ} (a : Fin n → ℕ) : ℕ :=
  ∑ i : Fin n, a i

noncomputable def jointCount {n : ℕ} (a b : Fin n → ℕ) : ℕ :=
  Nat.card {g : Perm (Fin n) //
    (∀ i : Fin n, cyclesOfLength g (i.val + 1) = a i) ∧
    (∀ i : Fin n, cyclesOfLength ((finRotate n)⁻¹ * g) (i.val + 1) = b i) ∧
    cycleTotal a + cycleTotal b = n + 1}

end OMA.S_mo_378236

namespace JointCycles
open Equiv
variable {α : Type} [Fintype α] [DecidableEq α]

/-- Size of the cycle through `x`, counting a fixed point as a singleton. -/
noncomputable def len (g : Perm α) (x : α) : ℕ :=
  (Finset.univ.filter (g.SameCycle x)).card

theorem len_pos (g : Perm α) (x : α) : 0 < len g x :=
  Finset.card_pos.mpr ⟨x, Finset.mem_filter.mpr ⟨Finset.mem_univ _, .rfl⟩⟩

private theorem len_fixed {g : Perm α} {x : α} (hx : g x = x) : len g x = 1 := by
  have he : Finset.univ.filter (g.SameCycle x) = {x} := by
    ext y
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_singleton]
    exact ⟨fun h => (h.eq_of_left hx).symm, fun h => h.symm.sameCycle _⟩
  rw [len, he, Finset.card_singleton]

private theorem len_moved {g : Perm α} {x : α} (hx : x ∈ g.support) :
    len g x = (g.cycleOf x).support.card := by
  unfold len
  apply congrArg Finset.card
  ext y
  simp [Perm.mem_support_cycleOf_iff' (Perm.mem_support.mp hx)]

theorem len_count (g : Perm α) (d : ℕ) :
    (∑ x : α, if len g x = d then 1 else 0 : ℕ) = d * g.partition.parts.count d := by
  rw [← Finset.sum_add_sum_compl g.support, Perm.parts_partition, Multiset.count_add, Nat.mul_add]
  congr 1
  · have hm : ∀ x ∈ g.support, g.cycleOf x ∈ g.cycleFactorsFinset :=
      fun _ => Perm.cycleOf_mem_cycleFactorsFinset_iff.mpr
    rw [← Finset.sum_fiberwise_of_maps_to hm, Perm.cycleType_def, Multiset.count_map]
    change _ = d * (g.cycleFactorsFinset.filter (fun c => d = c.support.card)).card
    rw [Finset.card_filter, Finset.mul_sum]
    refine Finset.sum_congr rfl fun c hc => ?_
    have hf : g.support.filter (fun x => g.cycleOf x = c) = c.support := by
      ext x
      rw [Finset.mem_filter, eq_comm (a := g.cycleOf x),
        g.eq_cycleOf_of_mem_cycleFactorsFinset_iff c hc]
      exact and_iff_right_of_imp (fun h => Perm.mem_cycleFactorsFinset_support_le hc h)
    rw [hf, Finset.sum_const_nat (m := if c.support.card = d then 1 else 0)]
    · by_cases h : d = c.support.card
      · simp [h]
      · simp [h, Ne.symm h]
    · intro x hx
      rw [len_moved (Perm.mem_cycleFactorsFinset_support_le hc hx), ← Perm.cycle_is_cycleOf hx hc]
  · rw [Multiset.count_replicate, Finset.sum_const_nat (m := if 1 = d then 1 else 0),
        Finset.card_compl]
    · by_cases h : 1 = d
      · subst d
        simp
      · simp [h]
    · intro x hx
      rw [len_fixed (Perm.notMem_support.mp (Finset.mem_compl.mp hx))]

theorem len_mem (g : Perm α) (x : α) : len g x ∈ g.partition.parts := by
  have hp : 0 < len g x * g.partition.parts.count (len g x) := by
    rw [← len_count, ← Finset.card_filter]
    exact Finset.card_pos.mpr ⟨x, Finset.mem_filter.mpr ⟨Finset.mem_univ _, rfl⟩⟩
  exact Multiset.count_pos.mp (Nat.pos_of_mul_pos_left hp)

theorem prof_none (g : Perm α) :
    (Perm.partition g.optionCongr).parts = 1 ::ₘ g.partition.parts := by
  have he : (g.optionCongr : Perm (Option α)) = g.extendDomain (optionIsSomeEquiv α).symm := by
    ext (_ | y) <;> rfl
  have h := g.sum_cycleType_le
  rw [he, Perm.parts_partition, Perm.parts_partition, ← Perm.sum_cycleType, ← Perm.sum_cycleType,
    Perm.cycleType_extendDomain, Fintype.card_option,
    show Fintype.card α + 1 - g.cycleType.sum = Fintype.card α - g.cycleType.sum + 1 by omega,
    Multiset.replicate_succ, Multiset.add_cons]

omit [DecidableEq α] in
private theorem map_cycle {β : Type} {g : Perm α} {k : Perm β} (p : α → β)
    (hp : ∀ a, k.SameCycle (p a) (p (g a))) {a b : α} (h : g.SameCycle a b) :
    k.SameCycle (p a) (p b) := by
  obtain ⟨n, rfl⟩ := h.exists_nat_pow_eq
  clear h
  induction n with
  | zero => exact .rfl
  | succ n ih =>
    rw [pow_succ', Perm.mul_apply]
    exact ih.trans (hp _)

private theorem len_insert (g : Perm α) (x : α) (a : Option α) :
    len (swap none (some x) * g.optionCongr) a =
      (if g.SameCycle (a.getD x) x then 1 else 0) + len g (a.getD x) := by
  let k : Perm (Option α) := swap none (some x) * g.optionCongr
  have hn : k none = some x := by simp [k]
  have he (b : α) : k (some b) = if g b = x then none else some (g b) := by
    simp [k, swap_apply_def]
  have hu : ∀ b, k.SameCycle (some b) (some (g b)) := by
    intro b
    have hh := (Perm.SameCycle.refl k (some b)).apply_right
    rw [he] at hh
    by_cases h : g b = x
    · rw [if_pos h] at hh
      rw [h, ← hn]
      exact hh.apply_right
    · rwa [if_neg h] at hh
  have hd : ∀ b : Option α, g.SameCycle (b.getD x) ((k b).getD x) := by
    rintro (_ | b)
    · rw [hn]
      exact .rfl
    · have hp : (k (some b)).getD x = g b := by
        rw [he]
        split
        · exact Eq.symm (by assumption)
        · rfl
      rw [hp]
      exact Perm.SameCycle.rfl.apply_right
  have hs : ∀ b : Option α, k.SameCycle b (some (b.getD x)) := by
    rintro (_ | b)
    · rw [Option.getD_none, ← hn]
      exact Perm.SameCycle.rfl.apply_right
    · exact .rfl
  have iff_cycle (b : Option α) : k.SameCycle a b ↔ g.SameCycle (a.getD x) (b.getD x) :=
    ⟨map_cycle (fun z : Option α => z.getD x) hd, fun h =>
      (hs a).trans ((map_cycle some hu h).trans (hs b).symm)⟩
  change len k a = _
  simp only [len, Finset.card_filter, Fintype.sum_option, iff_cycle, Option.getD_none,
    Option.getD_some]

private theorem len_same {g : Perm α} {x y : α} (h : g.SameCycle x y) :
    len g x = len g y := by
  unfold len
  apply congrArg Finset.card
  exact Finset.filter_congr fun _ _ => ⟨h.symm.trans, h.trans⟩

private theorem weighted_cons (s : Multiset ℕ) (d n : ℕ) :
    d * (n ::ₘ s).count d = n * (if n = d then 1 else 0) + d * s.count d := by
  rw [Multiset.count_cons, Nat.mul_add, add_comm]
  by_cases h : d = n
  · simp [h]
  · simp [h, Ne.symm h]

theorem prof_insert (g : Perm α) (x : α) :
    (Equiv.swap none (some x) * g.optionCongr : Perm (Option α)).partition.parts =
      (len g x + 1) ::ₘ (g.partition.parts.erase (len g x)) := by
  let k : Perm (Option α) := swap none (some x) * g.optionCongr
  let s := Finset.univ.filter (g.SameCycle x)
  let r := g.partition.parts.erase (len g x)
  have he : g.partition.parts = len g x ::ₘ r := (Multiset.cons_erase (len_mem g x)).symm
  have hs : s.card = len g x := rfl
  have hn : len k none = len g x + 1 := by
    simp [k, len_insert, Perm.SameCycle.rfl, add_comm]
  apply Multiset.ext.mpr
  intro d
  by_cases h : d = 0
  · subst d
    have hz : ∀ (m : ℕ) (_ : m ∈ r), 0 < m := fun m hm =>
      g.partition.parts_pos (Multiset.mem_of_mem_erase hm)
    rw [Multiset.count_eq_zero.mpr (fun hm => Nat.lt_irrefl 0 (k.partition.parts_pos hm)),
      Multiset.count_cons_of_ne (Nat.succ_ne_zero _).symm,
      Multiset.count_eq_zero.mpr (fun hm => Nat.lt_irrefl 0 (hz _ hm))]
  apply Nat.mul_left_cancel (Nat.pos_of_ne_zero h)
  have hr := len_count g d
  rw [he, weighted_cons, ← Finset.sum_add_sum_compl s, Finset.sum_const_nat
    (m := if len g x = d then 1 else 0) (s := s)
    (fun y hy => by rw [← len_same (Finset.mem_filter.mp hy).2]), hs] at hr
  have hr' := Nat.add_left_cancel hr
  change d * k.partition.parts.count d = d * ((len g x + 1) ::ₘ r).count d
  rw [← len_count, weighted_cons, ← hr', Fintype.sum_option, hn,
    ← Finset.sum_add_sum_compl s, Finset.sum_const_nat (s := s)
    (m := if len g x + 1 = d then 1 else 0) (fun y hy => by
      have hy' := (Finset.mem_filter.mp hy).2
      simp only [k, len_insert, Option.getD_some, if_pos hy'.symm, ← len_same hy', add_comm]),
    hs, Nat.add_mul, one_mul, ← add_assoc, add_comm _ (_ * _)]
  congr 1
  refine Finset.sum_congr rfl fun y hy => ?_
  have hxy : ¬ g.SameCycle y x := fun hyx =>
    Finset.mem_compl.mp hy (Finset.mem_filter.mpr ⟨Finset.mem_univ _, hyx.symm⟩)
  simp [k, len_insert, hxy]

end JointCycles

/-!
Joint cycle profiles.  A leaf is a fixed point in either of two permutations.
Using all long cycles at once removes a marked position from the recursion.
-/

open Equiv Finset

namespace JointCycles
noncomputable section

variable {α β : Type} [Fintype α] [DecidableEq α] [Fintype β] [DecidableEq β]

theorem profile_transport (e : α ≃ β) (g : Perm α) :
    (e.permCongr g).partition.parts = g.partition.parts := by
  let f : α ≃ {b : β // True} := e.trans (Equiv.subtypeUnivEquiv (fun _ : β => True.intro)).symm
  have he : e.permCongr g = g.extendDomain f := by
    ext x
    rw [Equiv.permCongr_apply, Perm.extendDomain_apply_subtype _ _ (show True from trivial)]
    rfl
  rw [Perm.parts_partition, Perm.parts_partition, ← Perm.sum_cycleType, ← Perm.sum_cycleType,
    he, Perm.cycleType_extendDomain, Fintype.card_congr e]

theorem profile_conj (u g : Perm α) :
    (u * g * u⁻¹).partition.parts = g.partition.parts := by
  rw [Perm.parts_partition, Perm.parts_partition, ← Perm.sum_cycleType, ← Perm.sum_cycleType,
    Perm.cycleType_conj]

theorem profile_inv (g : Perm α) : g⁻¹.partition.parts = g.partition.parts := by
  rw [Perm.parts_partition, Perm.parts_partition, ← Perm.sum_cycleType, ← Perm.sum_cycleType,
    Perm.cycleType_inv]

theorem profile_ones (g : Perm α) :
    g.partition.parts.count 1 = Fintype.card α - g.support.card := by
  have ht : 1 ∉ g.cycleType := fun h => (by have := Perm.two_le_of_mem_cycleType h; omega)
  rw [Perm.parts_partition, Multiset.count_add, Multiset.count_replicate_self,
    Multiset.count_eq_zero_of_notMem ht, zero_add]

theorem fixed_mass (g : Perm α) :
    (∑ x : α, if g x = x then 1 else 0 : ℕ) = g.partition.parts.count 1 := by
  rw [profile_ones, ← Perm.sum_cycleType, ← Perm.card_fixedPoints]
  change _ = Fintype.card {x : α // g x = x}
  rw [Fintype.card_subtype, Finset.card_filter]

def score (A B : Multiset ℕ) (g h : Perm α) : ℕ :=
  if g.partition.parts = A ∧ h.partition.parts = B ∧
    (h * g⁻¹).partition.parts = {Fintype.card α} then 1 else 0

def tally (α : Type) [Fintype α] [DecidableEq α] (A B : Multiset ℕ) : ℕ :=
  ∑ g : Perm α, ∑ h : Perm α, score A B g h

theorem tally_transport (e : α ≃ β) (A B : Multiset ℕ) :
    tally α A B = tally β A B := by
  unfold tally
  refine Fintype.sum_equiv e.permCongr _ _ fun g => ?_
  refine Fintype.sum_equiv e.permCongr _ _ fun h => ?_
  have hi : e.permCongr g⁻¹ = (e.permCongr g)⁻¹ := map_inv e.permCongrHom g
  simp only [score, ← hi, ← permCongr_mul, profile_transport, Fintype.card_congr e]

theorem tally_swap (α : Type) [Fintype α] [DecidableEq α] (A B : Multiset ℕ) :
    tally α A B = tally α B A := by
  unfold tally
  rw [sum_comm]
  refine sum_congr rfl fun h _ => sum_congr rfl fun g _ => ?_
  have hi : (g * h⁻¹).partition.parts = (h * g⁻¹).partition.parts := by
    rw [← profile_inv (h * g⁻¹), mul_inv_rev, inv_inv]
  simp only [score, hi, and_left_comm]

def marked (A B : Multiset ℕ) (x : α) : ℕ :=
  ∑ g : Perm α, if g x = x then (∑ h : Perm α, score A B g h) else 0

theorem marked_same (A B : Multiset ℕ) (x y : α) : marked A B x = marked A B y := by
  let e := Equiv.swap x y
  have ey : e x = y := swap_apply_left x y
  have ex : e.symm y = x := e.symm_apply_eq.mpr ey.symm
  unfold marked
  refine Fintype.sum_equiv e.permCongr _ _ fun g => ?_
  have test : e.permCongr g y = y ↔ g x = x := by
    rw [Equiv.permCongr_apply, ex]
    rw [← e.eq_symm_apply, ex]
  simp only [test]
  split
  · refine Fintype.sum_equiv e.permCongr _ _ fun h => ?_
    have hi : e.permCongr g⁻¹ = (e.permCongr g)⁻¹ := map_inv e.permCongrHom g
    simp only [score, ← hi, ← permCongr_mul, profile_transport]
  · rfl

theorem marking (A B : Multiset ℕ) (x : α) :
    A.count 1 * tally α A B = Fintype.card α * marked A B x := by
  calc
    _ = ∑ y : α, marked A B y := by
      unfold tally marked
      rw [sum_comm (s := (univ : Finset α)), mul_sum]
      refine sum_congr rfl fun g _ => ?_
      by_cases hg : g.partition.parts = A
      · rw [← hg, ← fixed_mass, sum_mul]
        exact sum_congr rfl (fun i _ => by simp [ite_mul])
      · simp [score, hg]
    _ = _ := by
      rw [sum_congr rfl (fun y _ => marked_same A B y x)]
      simp

end
end JointCycles

open Equiv Finset

namespace JointCycles
noncomputable section

variable {α : Type} [Fintype α] [DecidableEq α]

def shorten (B : Multiset ℕ) (d : ℕ) : Multiset ℕ :=
  (d - 1) ::ₘ B.erase d

def liftAt (g : Perm α) (x : α) : Perm (Option α) :=
  swap none (some x) * g.optionCongr

theorem insert_long (g : Perm α) (x : α) :
    (liftAt g x).partition.parts = {Fintype.card (Option α)} ↔
      g.partition.parts = {Fintype.card α} := by
  rw [liftAt, prof_insert, Fintype.card_option]
  let r := g.partition.parts.erase (len g x)
  have e : g.partition.parts = len g x ::ₘ r := (Multiset.cons_erase (len_mem g x)).symm
  change (len g x + 1) ::ₘ r = {_} ↔ _
  conv_rhs => rw [e]
  by_cases hr : r = 0
  · simp [hr]
  have ne (a b : ℕ) : a ::ₘ r ≠ {b} := by
    intro he
    have := congrArg Multiset.card he
    simp [hr] at this
  simp only [ne]

omit [Fintype α] [DecidableEq α] in
theorem option_prod (g h : Perm α) :
    h.optionCongr * (g.optionCongr : Perm (Option α))⁻¹ = (h * g⁻¹).optionCongr := by
  ext (_ | a) <;> rfl

omit [Fintype α] in
theorem lift_prod (g h : Perm α) (x : α) :
    liftAt h x * (g.optionCongr : Perm (Option α))⁻¹ = liftAt (h * g⁻¹) x := by
  rw [liftAt, liftAt, mul_assoc, option_prod]

theorem insert_profile (h : Perm α) (x : α) (B : Multiset ℕ) :
    (liftAt h x).partition.parts = B ↔
      len h x + 1 ∈ B ∧ h.partition.parts = shorten B (len h x + 1) := by
  rw [liftAt, prof_insert, shorten, Nat.add_sub_cancel]
  let d := len h x
  let r := h.partition.parts.erase d
  change (d + 1) ::ₘ r = B ↔ d + 1 ∈ B ∧ h.partition.parts = d ::ₘ B.erase (d + 1)
  have e : d ::ₘ r = h.partition.parts := Multiset.cons_erase (len_mem h x)
  constructor
  · intro hb
    rw [← hb, Multiset.erase_cons_head]
    exact ⟨Multiset.mem_cons_self _ _, e.symm⟩
  · rintro ⟨hm, he⟩
    rw [(Multiset.cons_inj_right d).mp (e.trans he), Multiset.cons_erase hm]

theorem insert_score (A B : Multiset ℕ) (g h : Perm α) (x : α) :
    score (1 ::ₘ A) B g.optionCongr (liftAt h x) =
    ∑ d ∈ B.toFinset, (if d = len h x + 1 then 1 else 0) * score A (shorten B d) g h := by
  simp only [ite_mul, one_mul, zero_mul, sum_ite_eq', Multiset.mem_toFinset, score,
    lift_prod, insert_long, prof_none, Multiset.cons_inj_right]
  simp only [insert_profile]
  by_cases hm : len h x + 1 ∈ B <;> simp [hm]

theorem decompose (f : Perm (Option α) → ℕ) :
    (∑ g, f g) = (∑ g : Perm α, f g.optionCongr) +
      ∑ x : α, ∑ g : Perm α, f (liftAt g x) := by
  rw [← Equiv.sum_comp Perm.decomposeOption.symm f, Fintype.sum_prod_type, Fintype.sum_option]
  simp [liftAt, ← Perm.one_def]

theorem remove_score (ht : 0 < Fintype.card α) (A B : Multiset ℕ) (g h : Perm α) :
    score A B g.optionCongr (h.optionCongr : Perm (Option α)) = 0 := by
  have eq : h.optionCongr * (g.optionCongr : Perm (Option α))⁻¹ =
      (h * g⁻¹).optionCongr := option_prod g h
  have ne : 1 ::ₘ (h * g⁻¹).partition.parts ≠ {Fintype.card (Option α)} := by
    intro he
    have hm : 1 ∈ ({Fintype.card (Option α)} : Multiset ℕ) := he ▸ Multiset.mem_cons_self _ _
    simp [Fintype.card_option] at hm
    omega
  simp only [score, eq, prof_none, ne, and_false, if_false]

theorem slots (h : Perm α) (d : ℕ) :
    (∑ x : α, if d = len h x + 1 then 1 else 0 : ℕ) =
    (d - 1) * h.partition.parts.count (d - 1) := by
  cases d with
  | zero => simp
  | succ d =>
    simp only [Nat.succ.injEq, Nat.add_sub_cancel]
    simpa only [eq_comm] using len_count h d

def places (B : Multiset ℕ) (d : ℕ) := (d - 1) * (shorten B d).count (d - 1)

theorem score_sum (A B : Multiset ℕ) (g h : Perm α) :
    (∑ x : α, score (1 ::ₘ A) B g.optionCongr (liftAt h x)) =
    ∑ d ∈ B.toFinset, places B d * score A (shorten B d) g h := by
  simp only [insert_score]
  rw [sum_comm]
  refine sum_congr rfl fun d _ => ?_
  rw [← sum_mul, slots]
  by_cases hb : h.partition.parts = shorten B d
  · rw [hb, places]
  · simp [score, hb]

theorem remove_marked (ht : 0 < Fintype.card α) (A B : Multiset ℕ) :
    marked (1 ::ₘ A) B (none : Option α) =
      ∑ d ∈ B.toFinset, places B d * tally α A (shorten B d) := by
  unfold marked
  rw [decompose]
  have hx (x : α) (g : Perm α) : liftAt g x none ≠ none := by simp [liftAt]
  simp only [optionCongr_apply, Option.map_none, if_true, hx, if_false, sum_const_zero, add_zero]
  unfold tally
  simp only [mul_sum]
  rw [sum_comm (s := B.toFinset)]
  refine sum_congr rfl fun g _ => ?_
  rw [decompose, sum_comm (s := B.toFinset)]
  simp only [remove_score ht, sum_const_zero, zero_add]
  rw [sum_comm]
  exact sum_congr rfl fun h _ => score_sum A B g h

theorem recurrence (ht : 0 < Fintype.card α) (A B : Multiset ℕ) :
    (A.count 1 + 1) * tally (Option α) (1 ::ₘ A) B =
    (Fintype.card α + 1) * ∑ d ∈ B.toFinset, places B d * tally α A (shorten B d) := by
  rw [← Multiset.count_cons_self, marking _ _ (none : Option α), Fintype.card_option,
    remove_marked ht]

end
end JointCycles

open Finset Equiv

namespace JointCycles
noncomputable section

def weight (A : Multiset ℕ) := ∏ d ∈ A.toFinset, (A.count d).factorial

theorem weight_cons (d : ℕ) (A : Multiset ℕ) :
    weight (d ::ₘ A) = (A.count d + 1) * weight A := by
  let s := insert d A.toFinset
  have hw : weight A = ∏ j ∈ s, (A.count j).factorial := by
    refine prod_subset (subset_insert _ _) fun j _ hj => ?_
    have hj' : j ∉ A := by simpa using hj
    rw [Multiset.count_eq_zero.mpr hj', Nat.factorial_zero]
  have hw' : weight (d ::ₘ A) =
      ∏ j ∈ s, (if d = j then A.count d + 1 else 1) * (A.count j).factorial := by
    unfold weight
    rw [Multiset.toFinset_cons]
    refine prod_congr rfl fun j _ => ?_
    by_cases h : j = d
    · simp [h, Nat.factorial_succ]
    · simp [Multiset.count_cons_of_ne h, Ne.symm h]
  rw [hw', prod_mul_distrib, prod_ite_eq, if_pos (mem_insert_self _ _), hw]

theorem cancellation (B : Multiset ℕ) (d : ℕ) (hd : d ∈ B) :
    places B d * weight B = ((d - 1) * B.count d) * weight (shorten B d) := by
  obtain ⟨T, rfl⟩ := Multiset.exists_cons_of_mem hd
  simp only [places, shorten, Multiset.erase_cons_head, weight_cons, Multiset.count_cons_self]
  ring

def valid (A : Multiset ℕ) (n : ℕ) : Prop := A.sum = n ∧ ∀ d ∈ A, 0 < d

theorem count_sum (A : Multiset ℕ) :
    ∑ d ∈ A.toFinset, d * A.count d = A.sum := by
  simpa [mul_comm] using (Finset.sum_multiset_map_count A id).symm

theorem lower_sum {m : ℕ} {A : Multiset ℕ} (hm : ∀ d ∈ A, m ≤ d) :
    m * A.card ≤ A.sum := by
  rw [← count_sum, ← Multiset.toFinset_sum_count_eq, mul_sum]
  exact sum_le_sum fun d hd => Nat.mul_le_mul_right _ (hm d (Multiset.mem_toFinset.mp hd))

theorem leaf {n : ℕ} {A B : Multiset ℕ}
    (ha : valid A n) (hb : valid B n) (ht : A.card + B.card = n + 1) : 1 ∈ A ∨ 1 ∈ B := by
  by_contra! h
  have la := lower_sum (A := A) (m := 2) (fun d hd => by
    have := ha.2 d hd
    have : d ≠ 1 := fun e => h.1 (e ▸ hd)
    omega)
  have lb := lower_sum (A := B) (m := 2) (fun d hd => by
    have := hb.2 d hd
    have : d ≠ 1 := fun e => h.2 (e ▸ hd)
    omega)
  rw [ha.1] at la
  rw [hb.1] at lb
  omega

theorem excess {n : ℕ} {B : Multiset ℕ} (hb : valid B n) :
    ∑ d ∈ B.toFinset, (d - 1) * B.count d = n - B.card := by
  have e : (∑ d ∈ B.toFinset, (d - 1) * B.count d) + B.card = n := by
    rw [← Multiset.toFinset_sum_count_eq, ← sum_add_distrib, ← hb.1, ← count_sum]
    refine sum_congr rfl fun d hd => ?_
    rw [← Nat.succ_mul, Nat.succ_eq_add_one, Nat.sub_add_cancel (hb.2 d (Multiset.mem_toFinset.mp hd))]
  omega

theorem valid_shorten {n d : ℕ} {B : Multiset ℕ} (hb : valid B (n + 1)) (hd : d ∈ B)
    (hd' : 1 < d) : valid (shorten B d) n ∧ (shorten B d).card = B.card := by
  obtain ⟨T, rfl⟩ := Multiset.exists_cons_of_mem hd
  have he := hb.1
  simp only [Multiset.sum_cons] at he
  simp only [shorten, Multiset.erase_cons_head, valid, Multiset.sum_cons, Multiset.card_cons,
    Multiset.mem_cons, and_true]
  refine ⟨by omega, fun j hj => ?_⟩
  rcases hj with rfl | hj
  · omega
  · exact hb.2 j (Multiset.mem_cons_of_mem hj)

theorem card_valid {n : ℕ} {A : Multiset ℕ} (ha : valid A n) (hn : 0 < n) :
    0 < A.card := by
  refine Multiset.card_pos.mpr ?_
  intro h
  have := ha.1
  simp [h] at this
  omega

theorem valid_one {A : Multiset ℕ} (ha : valid A 1) : A = {1} := by
  have le := lower_sum (m := 1) ha.2
  have pos := card_valid ha Nat.one_pos
  rw [ha.1, one_mul] at le
  obtain ⟨d, rfl⟩ := Multiset.card_eq_one.mp (by omega : A.card = 1)
  have := ha.1
  simp at this
  simp [this]

end
end JointCycles

namespace JointCycles
noncomputable section

open Finset Equiv

def answer (n : ℕ) (A B : Multiset ℕ) : Prop :=
  tally (Fin n) A B * (weight A * weight B) =
    n.factorial * (A.card - 1).factorial * (B.card - 1).factorial

def formula (n : ℕ) : Prop :=
  ∀ A B : Multiset ℕ, valid A n → valid B n → A.card + B.card = n + 1 → answer n A B

theorem formula_one : formula 1 := by
  intro A B ha hb _
  rw [valid_one ha, valid_one hb]
  have hp (g : Perm (Fin 1)) : g.partition.parts = {1} := by
    refine valid_one ⟨?_, fun _ hd => g.partition.parts_pos hd⟩
    rw [g.partition.parts_sum, Fintype.card_fin]
  simp [answer, tally, score, hp, weight]

theorem summand {n : ℕ} (ih : formula n) {A B : Multiset ℕ} (ha : valid A n)
    (hb : valid B (n + 1)) (ht : A.card + B.card = n + 1) (d : ℕ) (hd : d ∈ B) :
    places B d * tally (Fin n) A (shorten B d) * (weight A * weight B) =
      (d - 1) * B.count d * (n.factorial * (A.card - 1).factorial * (B.card - 1).factorial) := by
  by_cases hd' : 1 < d
  · obtain ⟨hv, hc⟩ := valid_shorten hb hd hd'
    have h := ih _ _ ha hv (by rw [hc, ht])
    unfold answer at h
    rw [hc] at h
    rw [← h]
    calc
      _ = places B d * weight B * (tally (Fin n) A (shorten B d) * weight A) := by ring
      _ = _ := by rw [cancellation B d hd]; ring
  · have h : d - 1 = 0 := by omega
    simp [places, h]

theorem formula_leaf {n : ℕ} (hn : 0 < n) (ih : formula n) {A B : Multiset ℕ}
    (ha : valid A (n + 1)) (hb : valid B (n + 1)) (ht : A.card + B.card = n + 1 + 1)
    (hl : 1 ∈ A) : answer (n + 1) A B := by
  obtain ⟨A, rfl⟩ := Multiset.exists_cons_of_mem hl
  have ha' : valid A n := by
    have e := ha.1
    rw [Multiset.sum_cons] at e
    exact ⟨by omega, fun _ h => ha.2 _ (Multiset.mem_cons_of_mem h)⟩
  rw [Multiset.card_cons] at ht
  have ht' : A.card + B.card = n + 1 := by omega
  have hm := recurrence (α := Fin n) (by simpa) A B
  rw [Fintype.card_fin] at hm
  have hsum : (∑ d ∈ B.toFinset, places B d * tally (Fin n) A (shorten B d)) *
      (weight A * weight B) = A.card *
        (n.factorial * (A.card - 1).factorial * (B.card - 1).factorial) := by
    conv_rhs => lhs; rw [show A.card = n + 1 - B.card by omega, ← excess hb]
    rw [sum_mul, sum_mul]
    exact sum_congr rfl fun d hd => summand ih ha' hb ht' d (Multiset.mem_toFinset.mp hd)
  unfold answer
  rw [tally_transport (finSuccEquiv n), weight_cons, Multiset.card_cons, Nat.add_sub_cancel]
  calc
    _ = ((A.count 1 + 1) * tally (Option (Fin n)) (1 ::ₘ A) B) *
          (weight A * weight B) := by ring
    _ = _ := by
      rw [hm, mul_assoc, hsum, Nat.factorial_succ]
      have h := Nat.mul_factorial_pred (card_valid ha' hn).ne'
      rw [← h]
      ring

theorem all_orders {n : ℕ} (hn : 0 < n) : formula n := by
  induction n, hn using Nat.le_induction with
  | base => exact formula_one
  | succ n hn ih =>
    intro A B ha hb ht
    rcases leaf ha hb ht with h | h
    · exact formula_leaf hn ih ha hb ht h
    · have r := formula_leaf hn ih hb ha (by rw [add_comm, ht]) h
      unfold answer at r ⊢
      rw [tally_swap, mul_comm (weight A)]
      rw [r]
      ring

end
end JointCycles

namespace JointCycles
noncomputable section

open Finset Equiv

variable {α β : Type} [Fintype α] [DecidableEq α] [Fintype β] [DecidableEq β]

def longCount (α : Type) [Fintype α] [DecidableEq α] : ℕ :=
  ∑ c : Perm α, if c.partition.parts = {Fintype.card α} then 1 else 0

def sectionSize (A B : Multiset ℕ) (c : Perm α) : ℕ :=
  ∑ g : Perm α, if g.partition.parts = A ∧ (c * g).partition.parts = B then 1 else 0

theorem section_eq (A B : Multiset ℕ) {c u : Perm α} (e : c.partition.parts = u.partition.parts) :
    sectionSize A B c = sectionSize A B u := by
  obtain ⟨v, rfl⟩ := isConj_iff.mp (Perm.partition_eq_of_isConj.mpr (Nat.Partition.ext e))
  unfold sectionSize
  refine Fintype.sum_equiv (MulAut.conj v).toEquiv _ _ fun g => ?_
  have eq : v * c * v⁻¹ * (v * g * v⁻¹) = v * (c * g) * v⁻¹ := by group
  change _ = if (v * g * v⁻¹).partition.parts = A ∧
    (v * c * v⁻¹ * (v * g * v⁻¹)).partition.parts = B then 1 else 0
  simp only [eq, profile_conj]

theorem tally_section (A B : Multiset ℕ) (c : Perm α) (hc : c.partition.parts = {Fintype.card α}) :
    tally α A B = longCount α * sectionSize A B c := by
  calc
    _ = ∑ u : Perm α, if u.partition.parts = {Fintype.card α} then sectionSize A B u else 0 := by
      unfold tally
      -- Reindex the second permutation by the product of a long cycle and g.
      conv_rhs =>
        arg 2; ext u
        rw [sectionSize, ite_sum_zero]
      rw [sum_comm (s := univ) (t := univ) (f := fun u g =>
        if (u : Perm α).partition.parts = {Fintype.card α} then
          if (g : Perm α).partition.parts = A ∧ (u * g).partition.parts = B then 1 else 0 else 0)]
      refine sum_congr rfl fun g _ => ?_
      symm
      refine Fintype.sum_equiv (Equiv.mulRight g) _ _ fun u => ?_
      change _ = score A B g (u * g)
      by_cases hu : u.partition.parts = {Fintype.card α} <;> simp [score, hu]
    _ = _ := by
      rw [longCount, sum_mul]
      refine sum_congr rfl fun u _ => ?_
      by_cases hu : u.partition.parts = {Fintype.card α}
      · rw [if_pos hu, if_pos hu, one_mul, section_eq A B (hu.trans hc.symm)]
      · rw [if_neg hu, if_neg hu, zero_mul]

theorem long_transport (e : α ≃ β) : longCount α = longCount β := by
  refine Fintype.sum_equiv e.permCongr _ _ fun g => ?_
  simp only [profile_transport, Fintype.card_congr e]

theorem long_succ (hn : 0 < Fintype.card α) :
    longCount (Option α) = Fintype.card α * longCount α := by
  have ne (g : Perm α) : 1 ::ₘ g.partition.parts ≠ {Fintype.card (Option α)} := by
    intro he
    have hm : 1 ∈ ({Fintype.card (Option α)} : Multiset ℕ) := he ▸ Multiset.mem_cons_self _ _
    simp [Fintype.card_option] at hm
    omega
  unfold longCount
  rw [decompose]
  simp only [prof_none, ne, if_false, sum_const_zero, zero_add, insert_long, sum_const,
    card_univ, smul_eq_mul]

theorem long_fin {n : ℕ} (hn : 0 < n) :
    longCount (Fin n) = (n - 1).factorial := by
  induction n, hn using Nat.le_induction with
  | base =>
    have hp (g : Perm (Fin 1)) : g.partition.parts = {1} := by
      refine valid_one ⟨?_, fun _ hd => g.partition.parts_pos hd⟩
      rw [g.partition.parts_sum, Fintype.card_fin]
    simp [longCount, hp]
  | succ n hn ih =>
    rw [long_transport (finSuccEquiv n), long_succ (by simpa), Fintype.card_fin,
      ih, Nat.add_sub_cancel, Nat.mul_factorial_pred (by omega)]

theorem fin_long {n : ℕ} (hn : 0 < n) :
    (finRotate n)⁻¹.partition.parts = {Fintype.card (Fin n)} := by
  rw [profile_inv]
  conv_rhs => rw [Fintype.card_fin]
  by_cases hn' : 2 ≤ n
  · rw [Perm.parts_partition, support_finRotate_of_le hn', cycleType_finRotate_of_le hn',
      card_univ, Fintype.card_fin, Nat.sub_self, Multiset.replicate_zero, add_zero]
  · have eq : n = 1 := by omega
    subst n
    refine valid_one ⟨?_, fun _ hd => (finRotate 1).partition.parts_pos hd⟩
    rw [Nat.Partition.parts_sum, Fintype.card_fin]

theorem fixed_formula {n : ℕ} (hn : 0 < n) (A B : Multiset ℕ) (ha : valid A n) (hb : valid B n)
    (ht : A.card + B.card = n + 1) :
    sectionSize A B (finRotate n)⁻¹ * (weight A * weight B) =
      n * (A.card - 1).factorial * (B.card - 1).factorial := by
  have h := all_orders hn A B ha hb ht
  unfold answer at h
  rw [tally_section _ _ _ (fin_long hn), long_fin hn] at h
  apply Nat.mul_left_cancel (Nat.factorial_pos (n - 1))
  rw [← mul_assoc, h]
  conv_lhs => rw [← Nat.mul_factorial_pred hn.ne']
  ring

end
end JointCycles

namespace JointCycles
noncomputable section

open Finset Equiv OMA.S_mo_378236

variable {n : ℕ}

def encode (a : Fin n → ℕ) : Multiset ℕ :=
  ∑ i : Fin n, Multiset.replicate (a i) (i.val + 1)

theorem encoded_count (a : Fin n → ℕ) (i : Fin n) :
    (encode a).count (i.val + 1) = a i := by
  unfold encode
  change Multiset.countAddMonoidHom (i.val + 1) _ = _
  rw [map_sum]
  change (∑ j : Fin n, (Multiset.replicate (a j) (j.val + 1)).count (i.val + 1)) = _
  simp [Multiset.count_replicate, ← Fin.ext_iff]

theorem encoded_size (a : Fin n → ℕ) :
    (encode a).sum = ∑ i : Fin n, (i.val + 1) * a i := by
  unfold encode
  change Multiset.sumAddMonoidHom _ = _
  rw [map_sum]
  refine sum_congr rfl fun i _ => ?_
  change (Multiset.replicate (a i) (i.val + 1)).sum = _
  simp [Multiset.sum_replicate, mul_comm]

theorem encoded_card (a : Fin n → ℕ) : (encode a).card = cycleTotal a := by
  simp [encode, Multiset.card_sum, cycleTotal]

theorem encoded_mem (a : Fin n → ℕ) {d : ℕ} (h : d ∈ encode a) :
    ∃ i : Fin n, i.val + 1 = d := by
  obtain ⟨i, _, hi⟩ := Multiset.mem_sum.mp h
  exact ⟨i, (Multiset.eq_of_mem_replicate hi).symm⟩

theorem encoded_valid (a : Fin n → ℕ) (ha : profileOfSize a) : valid (encode a) n := by
  refine ⟨(encoded_size a).trans ha, fun d hd => ?_⟩
  obtain ⟨i, rfl⟩ := encoded_mem a hd
  exact Nat.succ_pos _

theorem encoded_weight (a : Fin n → ℕ) :
    weight (encode a) = ∏ i : Fin n, (a i).factorial := by
  let f (i : Fin n) := i.val + 1
  have hf : Set.InjOn f (↑(univ : Finset (Fin n))) := by
    intro i _ j _ he
    exact Fin.ext (Nat.succ.inj he)
  have he : (encode a).toFinset ⊆ univ.image f := fun d hd => by
    obtain ⟨i, hi⟩ := encoded_mem a (Multiset.mem_toFinset.mp hd)
    exact mem_image.mpr ⟨i, mem_univ _, hi⟩
  unfold weight
  rw [prod_subset he (f := fun d => ((encode a).count d).factorial) (by
    intro d _ hd
    rw [Multiset.count_eq_zero.mpr (fun hm => hd (Multiset.mem_toFinset.mpr hm)), Nat.factorial_zero]),
    prod_image hf]
  simp only [f, encoded_count]

theorem site_count (g : Perm (Fin n)) (d : ℕ) :
    cyclesOfLength g d = g.partition.parts.count d := by
  unfold cyclesOfLength
  by_cases h : d = 1
  · subst d
    rw [if_pos rfl, profile_ones, Fintype.card_fin]
  · rw [if_neg h, Perm.parts_partition, Multiset.count_add, Multiset.count_replicate,
      if_neg (Ne.symm h), add_zero]

theorem site_profile (g : Perm (Fin n)) (a : Fin n → ℕ) :
    (∀ i : Fin n, cyclesOfLength g (i.val + 1) = a i) ↔ g.partition.parts = encode a := by
  simp only [site_count]
  constructor
  · intro hm
    apply Multiset.ext.mpr
    intro d
    by_cases h : ∃ i : Fin n, i.val + 1 = d
    · obtain ⟨i, rfl⟩ := h
      rw [hm, encoded_count]
    have hn : d ∉ g.partition.parts := by
      intro hd
      have hp := g.partition.parts_pos hd
      have hl := Multiset.le_sum_of_mem hd
      rw [g.partition.parts_sum, Fintype.card_fin] at hl
      exact h ⟨⟨d - 1, by omega⟩, Nat.sub_add_cancel hp⟩
    rw [Multiset.count_eq_zero.mpr hn, Multiset.count_eq_zero.mpr (fun hd => h (encoded_mem a hd))]
  · intro he i
    rw [he, encoded_count]

theorem valid_of_match (g : Perm (Fin n)) (a : Fin n → ℕ) (ha : g.partition.parts = encode a) :
    profileOfSize a := by
  unfold profileOfSize
  rw [← encoded_size, ← ha, g.partition.parts_sum, Fintype.card_fin]

theorem joint_as_sum (a b : Fin n → ℕ) :
    jointCount a b = ∑ g : Perm (Fin n),
      if g.partition.parts = encode a ∧ ((finRotate n)⁻¹ * g).partition.parts = encode b ∧
        cycleTotal a + cycleTotal b = n + 1 then 1 else 0 := by
  classical
  unfold jointCount
  rw [Nat.card_eq_fintype_card, Fintype.card_subtype, card_filter]
  simp only [site_profile]

theorem result : ∀ (n : ℕ), 0 < n → ∀ (a b : Fin n → ℕ),
    (profileOfSize a → profileOfSize b → cycleTotal a + cycleTotal b = n + 1 →
      jointCount a b * (∏ i : Fin n, (a i).factorial * (b i).factorial) =
        n * (cycleTotal a - 1).factorial * (cycleTotal b - 1).factorial) ∧
    (¬ (profileOfSize a ∧ profileOfSize b ∧ cycleTotal a + cycleTotal b = n + 1) →
      jointCount a b = 0) := by
  intro n hn a b
  constructor
  · intro ha hb ht
    have e : jointCount a b = sectionSize (encode a) (encode b) (finRotate n)⁻¹ := by
      simp only [joint_as_sum, sectionSize, ht, and_true]
    have r := fixed_formula hn (encode a) (encode b) (encoded_valid a ha) (encoded_valid b hb)
      (by rw [encoded_card, encoded_card, ht])
    rw [encoded_card, encoded_card, encoded_weight, encoded_weight, ← e, ← prod_mul_distrib] at r
    exact r
  · intro h
    rw [joint_as_sum]
    refine sum_eq_zero fun g _ => if_neg ?_
    rintro ⟨ha, hb, ht⟩
    exact h ⟨valid_of_match _ _ ha, valid_of_match _ _ hb, ht⟩

end
end JointCycles

open OMA.S_mo_378236 in
theorem OMA.solution : ∀ (n : ℕ), 0 < n → ∀ (a b : Fin n → ℕ),
    (profileOfSize a → profileOfSize b → cycleTotal a + cycleTotal b = n + 1 →
      jointCount a b * (∏ i : Fin n, (a i).factorial * (b i).factorial) =
        n * (cycleTotal a - 1).factorial * (cycleTotal b - 1).factorial) ∧
    (¬ (profileOfSize a ∧ profileOfSize b ∧ cycleTotal a + cycleTotal b = n + 1) →
      jointCount a b = 0) :=
  JointCycles.result
