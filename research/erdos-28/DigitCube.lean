import FormalConjecturesForMathlib.Combinatorics.Additive.Convolution
import Mathlib.Data.Fintype.Pi

/-! A digit cube creates many ordered representations in the exact function used
by the formal statement of Erdős problem 28. Positions are least significant first. -/
namespace Erdos28DigitCube

open AdditiveCombinatorics

/-- A fixed digit uses `low`. A switched digit depends on one binary choice.
Several digit positions can belong to the same switch. -/
structure Column (j b : ℕ) where
  switch : Option (Fin j)
  low : Fin b
  high : Fin b

variable {j b : ℕ}

def Column.read (c : Column j b) (s : Fin j → Bool) : Fin b :=
  match c.switch with
  | none => c.low
  | some i => if s i then c.high else c.low

def value (w : List (Column j b)) (s : Fin j → Bool) : ℕ :=
  match w with
  | [] => 0
  | c :: tail => (c.read s).val + b * value tail s

def opposite (s : Fin j → Bool) : Fin j → Bool := fun i => !(s i)

private theorem read_pair (c : Column j b) (s : Fin j → Bool) :
    (c.read s).val + (c.read (opposite s)).val =
    (c.read (fun _ => false)).val + (c.read (fun _ => true)).val := by
  cases h : c.switch with
  | none => simp [Column.read, h]
  | some i => cases hs : s i <;> simp [Column.read, h, opposite, hs, Nat.add_comm]

/-- Opposite choices have the same ordinary integer sum, including all carries. -/
theorem constant_sum (w : List (Column j b)) (s : Fin j → Bool) :
    value w s + value w (opposite s) =
    value w (fun _ => false) + value w (fun _ => true) := by
  induction w with
  | nil => rfl
  | cons c tail ih =>
    simp only [value]
    rw [add_add_add_comm, add_add_add_comm (c.read (fun _ => false)).val,
      ← Nat.mul_add, ← Nat.mul_add, read_pair, ih]

private theorem digits_agree (hb : 0 < b) (w : List (Column j b))
    (s t : Fin j → Bool) (eq : value w s = value w t) :
    ∀ c ∈ w, c.read s = c.read t := by
  induction w with
  | nil => simp
  | cons c tail ih =>
    have modEq := congrArg (fun x : ℕ => x % b) eq
    change ((c.read s).val + b * value tail s) % b =
      ((c.read t).val + b * value tail t) % b at modEq
    simp only [Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt (c.read s).isLt,
      Nat.mod_eq_of_lt (c.read t).isLt] at modEq
    have head : c.read s = c.read t := Fin.ext modEq
    simp only [value, head, Nat.add_right_inj] at eq
    have agree := ih (Nat.eq_of_mul_eq_mul_left hb eq)
    simpa only [List.forall_mem_cons] using And.intro head agree

/-- Every switch is visible if its alternatives differ at some assigned position. -/
def Visible (w : List (Column j b)) : Prop :=
  ∀ i, ∃ c ∈ w, c.switch = some i ∧ c.low ≠ c.high

theorem value_injective (hb : 0 < b) (w : List (Column j b)) (hw : Visible w) :
    Function.Injective (value w) := by
  intro s t eq
  funext i
  obtain ⟨c, hc, hswitch, hne⟩ := hw i
  have h := digits_agree hb w s t eq c hc
  cases hs : s i <;> cases ht : t i <;> simp_all [Column.read]

/-- An arbitrary subset of the naturals containing every vertex of a visible
digit cube has at least 2^j ordered representations at its opposite-corner sum. -/
theorem cube_forces_sumRep (hb : 2 ≤ b) (A : Set ℕ) (w : List (Column j b))
    (hw : Visible w) (hA : ∀ s, value w s ∈ A) :
    2^j ≤ sumRep A (value w (fun _ => false) + value w (fun _ => true)) := by
  classical
  let total := value w (fun _ => false) + value w (fun _ => true)
  let pairs := (Finset.antidiagonal total).filter (fun p : ℕ × ℕ => p.1 ∈ A ∧ p.2 ∈ A)
  let f (s : Fin j → Bool) := (value w s, value w (opposite s))
  have hinj : Function.Injective f := by
    intro s t eq
    exact value_injective (by omega) w hw (congrArg Prod.fst eq)
  have hmem (s : Fin j → Bool) : f s ∈ pairs := by
    exact Finset.mem_filter.mpr ⟨Finset.mem_antidiagonal.mpr (constant_sum w s),
      hA s, hA (opposite s)⟩
  have count := Finset.card_le_card_of_injOn (s := Finset.univ) (t := pairs) f
    (fun s _ => hmem s) hinj.injOn
  simpa [sumRep_def, total, pairs] using count

end Erdos28DigitCube

#print axioms Erdos28DigitCube.cube_forces_sumRep
