import Mathlib.Data.List.Basic

/-! A streaming evaluator can keep a summary of earlier rows that its canonical
shortest generator does not contain. This file checks the finite row algebra. -/

namespace RowScan

abbrev Row := Bool × Bool
-- The two row predicates are "entire row zero" and "matches the designated pattern".
def allZero (xs : List Row) : Prop := ∀ r ∈ xs, r.1=true

inductive Active : List Row → Prop
  | select {r rs} : r.2=true → allZero rs → Active (r :: rs)
  | skip {r rs} : r.1=true → Active rs → Active (r :: rs)

def step (s r : Row) : Row :=
  (s.1 && r.1, (s.2 && r.1) || (s.1 && r.2))

private theorem allZero_cons (r : Row) (rs : List Row) :
    allZero (r :: rs) ↔ r.1=true ∧ allZero rs := by simp [allZero]

private theorem active_cons (r : Row) (rs : List Row) :
    Active (r :: rs) ↔ (Active rs ∧ r.1=true) ∨ (allZero rs ∧ r.2=true) := by
  constructor
  · intro h
    cases h with
    | select hm hz => exact Or.inr ⟨hz,hm⟩
    | skip hz ha => exact Or.inl ⟨ha,hz⟩
  · rintro (⟨ha,hz⟩ | ⟨hz,hm⟩)
    · exact .skip hz ha
    · exact .select hm hz

/-- Actual forward one-pass updates. The semantic history is kept in reverse order. -/
theorem scan_correct (seen more : List Row) (s : Row)
    (hz : s.1=true ↔ allZero seen) (ha : s.2=true ↔ Active seen) :
    ((more.foldl step s).1=true ↔ allZero (more.reverse ++ seen)) ∧
    ((more.foldl step s).2=true ↔ Active (more.reverse ++ seen)) := by
  induction more generalizing seen s with
  | nil => simpa using And.intro hz ha
  | cons r rs ih =>
    have h1 : (step s r).1=true ↔ allZero (r::seen) := by
      simp [step,Bool.and_eq_true,hz,allZero_cons,and_comm]
    have h2 : (step s r).2=true ↔ Active (r::seen) := by
      simp [step,Bool.or_eq_true,Bool.and_eq_true,ha,hz,active_cons]
    simpa [List.reverse_cons,List.append_assoc] using ih (r::seen) (step s r) h1 h2

theorem initialized_scan (rows : List Row) :
    ((rows.foldl step (true,false)).1=true ↔ allZero rows.reverse) ∧
    ((rows.foldl step (true,false)).2=true ↔ Active rows.reverse) := by
  have h0 : ((true,false) : Row).2=true ↔ Active [] := by
    constructor <;> intro h <;> cases h
  simpa using scan_correct [] rows (true,false) (by simp [allZero]) h0

/-- A successful active summary means precisely that one row can be designated;
all others are zero. The designated row is allowed to be zero as well. -/
theorem active_position (rows : List Row) :
    Active rows ↔ ∃ pre r post, rows = pre ++ r :: post ∧
      allZero pre ∧ r.2=true ∧ allZero post := by
  constructor
  · intro h
    induction h with
    | @select r rest hm hz => exact ⟨[],r,rest,rfl,by simp [allZero],hm,hz⟩
    | @skip r rest hz _ ih =>
      obtain ⟨pre,selected,post,hp,hzpre,hm,hzpost⟩ := ih
      exact ⟨r::pre,selected,post,by simp [hp],(allZero_cons ..).2 ⟨hz,hzpre⟩,hm,hzpost⟩
  · rintro ⟨pre,r,post,rfl,hzpre,hm,hzpost⟩
    induction pre with
    | nil => exact .select hm hzpost
    | cons hd tl ih =>
      obtain ⟨hh,ht⟩ := (allZero_cons ..).1 hzpre
      exact .skip hh (ih ht)

variable {U V : Type} [DecidableEq U]

def activeImage (f : U → V → Bool) (x : U → V → Bool) : Prop :=
  ∃ u, ∀ i j, x i j = if i=u then !(f u j) else false

/-- A zero matrix followed by an active marker can be completed exactly on
the existential-universal instances. -/
theorem hard_marker (f : U → V → Bool) :
    activeImage f (fun _ _ => false) ↔ ∃ u, ∀ j, f u j=true := by
  constructor
  · rintro ⟨u,h⟩
    refine ⟨u,fun j => ?_⟩
    have hi := h u j
    cases hv : f u j <;> simp [hv] at hi ⊢
  · rintro ⟨u,h⟩
    refine ⟨u,fun i j => ?_⟩
    by_cases hi : i=u <;> simp [hi,h]

end RowScan

#print axioms RowScan.initialized_scan
#print axioms RowScan.active_position
#print axioms RowScan.hard_marker
