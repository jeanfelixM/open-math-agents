import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Data.Fin.Basic

/-! A finite obstruction theorem for repeated-digit constructions of 3-AP-free sets. -/
namespace ThreeDigitTest

structure Column {b : ℕ} (D : Set (Fin b)) where
  x : D
  y : D
  z : D

variable {b : ℕ} {D : Set (Fin b)}

def defect (d : Column D) : ℤ :=
  (d.x.val.val : ℤ) + (d.z.val.val : ℤ) - 2 * (d.y.val.val : ℤ)

def different (d : Column D) : Prop := d.x ≠ d.y ∨ d.y ≠ d.z

/-- Columns are ordered from least to most significant. -/
def total : List (Column D) → ℤ
  | [] => 0
  | d :: ds => defect d + (b : ℤ) * total ds

def witness (w : List (Column D)) : Prop :=
  total w = 0 ∧ ∃ d ∈ w, different d

def edge (D : Set (Fin b)) (u v : ℤ) : Prop :=
  ∃ d : Column D, u + defect d = (b : ℤ) * v

private theorem bounded (d : Column D) :
    -(2 * (b : ℤ) - 2) ≤ defect d ∧ defect d ≤ 2 * (b : ℤ) - 2 := by
  have hx := d.x.val.isLt
  have hy := d.y.val.isLt
  have hz := d.z.val.isLt
  unfold defect
  omega

private theorem carry_bound (hb : 2 ≤ b) (d : Column D) {u v : ℤ}
    (hu : -1 ≤ u ∧ u ≤ 1) (step : u + defect d = (b : ℤ) * v) :
    -1 ≤ v ∧ v ≤ 1 := by
  obtain ⟨hd1, hd2⟩ := bounded d
  have hpos : (0 : ℤ) ≤ b := by positivity
  constructor
  · by_contra! h
    have hv : 0 ≤ -v - 2 := by omega
    nlinarith [mul_nonneg hpos hv, hu.1]
  · by_contra! h
    have hv : 0 ≤ v - 2 := by omega
    nlinarith [mul_nonneg hpos hv, hu.2]

private theorem leave (hb : 2 ≤ b) (w : List (Column D)) {u : ℤ}
    (hu : u = 1 ∨ u = -1) (balance : u + total w = 0) :
    edge D u 0 ∨ (edge D u (-u) ∧ edge D (-u) 0) := by
  induction w generalizing u with
  | nil => simp [total] at balance; omega
  | cons d w ih =>
    let v := -(total w)
    have next : u + defect d = (b : ℤ) * v := by
      simp only [total] at balance
      dsimp [v]
      linarith
    have e : edge D u v := ⟨d, next⟩
    have hbound := carry_bound hb d (u := u) (v := v) (by omega) next
    by_cases hz : v = 0
    · exact Or.inl (hz ▸ e)
    have alt : v = u ∨ v = -u := by omega
    have tail := ih (u := v) (by omega) (by simp [v])
    rcases alt with same | other
    · simpa only [same] using tail
    · rw [other, neg_neg] at tail
      rcases tail with finish | turn
      · exact Or.inr ⟨other ▸ e, finish⟩
      · exact Or.inl turn.2

private theorem nonzero_different {d : Column D} (h : defect d ≠ 0) : different d := by
  by_contra! same
  unfold different at same
  push Not at same
  apply h
  simp [defect, same.1, same.2]
  omega

theorem three_column_test (hb : 2 ≤ b) :
    (∃ w : List (Column D), witness w) ↔
      ∃ w : List (Column D), w.length ≤ 3 ∧ witness w := by
  constructor
  · rintro ⟨w, hw⟩
    induction w with
    | nil => simp [witness] at hw
    | cons d ds ih =>
      obtain ⟨hbal, hwit⟩ := hw
      simp only [total] at hbal
      by_cases zero : defect d = 0
      · have tail : total ds = 0 := by
          rw [zero, zero_add] at hbal
          exact (mul_eq_zero.mp hbal).resolve_left (by omega)
        by_cases nontriv : different d
        · exact ⟨[d], by simp, by simpa [witness, total, zero] using nontriv⟩
        · apply ih
          exact ⟨tail, by simpa [nontriv] using hwit⟩
      · let v := -(total ds)
        have first : defect d = (b : ℤ) * v := by dsimp [v]; linarith
        have vb := carry_bound hb d (u := 0) (v := v) (by omega) (by simpa using first)
        have vn : v ≠ 0 := by intro h; simp [h] at first; contradiction
        have he := leave hb ds (u := v) (by omega) (by simp [v])
        have different_d := nonzero_different zero
        rcases he with ⟨d₁, exit₁⟩ | ⟨⟨d₁, step₁⟩, ⟨d₂, exit₂⟩⟩
        · refine ⟨[d, d₁], by simp, ?_, d, by simp, different_d⟩
          simp only [total, mul_zero, add_zero]
          linear_combination first + (b : ℤ) * exit₁
        · refine ⟨[d, d₁, d₂], by simp, ?_, d, by simp, different_d⟩
          simp only [total, mul_zero, add_zero]
          linear_combination first + (b : ℤ) * step₁ + (b : ℤ)^2 * exit₂
  · rintro ⟨w, _, h⟩
    exact ⟨w, h⟩

/-- Value of one of the three base-b digit strings. -/
def number (take : Column D → D) : List (Column D) → ℤ
  | [] => 0
  | d :: ds => ((take d).val.val : ℤ) + (b : ℤ) * number take ds

private theorem value_eq {f g : Column D → D} (hb : 2 ≤ b) (w : List (Column D)) :
    number f w = number g w ↔ ∀ d ∈ w, f d = g d := by
  induction w with
  | nil => simp [number]
  | cons d w ih =>
    constructor
    · intro he
      have modEq := congrArg (fun x : ℤ => x % (b : ℤ)) he
      have hf := (f d).val.isLt
      have hg := (g d).val.isLt
      simp only [number, Int.add_mul_emod_self_left] at modEq he
      rw [Int.emod_eq_of_lt (by omega) (by omega),
          Int.emod_eq_of_lt (by omega) (by omega)] at modEq
      have eq : f d = g d := Subtype.ext (Fin.ext (by omega))
      rw [eq] at he
      have te := ih.mp (mul_left_cancel₀ (by omega : (b : ℤ) ≠ 0) (add_left_cancel he))
      simpa only [List.forall_mem_cons] using And.intro eq te
    · intro h
      obtain ⟨head,tail⟩ := List.forall_mem_cons.mp h
      simp only [number, head, ih.mpr tail]

def actualAP (w : List (Column D)) : Prop :=
  number Column.x w + number Column.z w = 2 * number Column.y w ∧
  (number Column.x w ≠ number Column.y w ∨ number Column.y w ≠ number Column.z w)

private theorem total_eq (w : List (Column D)) :
    total w = number Column.x w + number Column.z w - 2 * number Column.y w := by
  induction w with
  | nil => simp [total, number]
  | cons d w ih => simp only [total, number, defect, ih]; ring

private theorem witness_iff (hb : 2 ≤ b) (w : List (Column D)) :
    witness w ↔ actualAP w := by
  classical
  simp only [witness, actualAP, total_eq, sub_eq_zero, ne_eq, value_eq hb, different]
  constructor
  · rintro ⟨h, d, hd, hx | hz⟩
    · exact ⟨h, Or.inl (fun eq => hx (eq d hd))⟩
    · exact ⟨h, Or.inr (fun eq => hz (eq d hd))⟩
  · rintro ⟨h, hxy | hyz⟩
    · push Not at hxy
      obtain ⟨d, hd, ne⟩ := hxy
      exact ⟨h,d,hd,Or.inl ne⟩
    · push Not at hyz
      obtain ⟨d, hd, ne⟩ := hyz
      exact ⟨h,d,hd,Or.inr ne⟩

/-- Every nonconstant 3-term AP at any common digit length yields one with at most three digits. -/
theorem three_digit_test (hb : 2 ≤ b) :
    (∃ w : List (Column D), actualAP w) ↔
      ∃ w : List (Column D), w.length ≤ 3 ∧ actualAP w := by
  simpa only [← witness_iff hb] using (three_column_test (D := D) hb)

end ThreeDigitTest

#print axioms ThreeDigitTest.three_digit_test
