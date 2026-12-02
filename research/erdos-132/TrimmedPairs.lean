import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Finset.Prod
import Mathlib.Tactic

/-! The two finite geometric counts behind the trimmed-width estimate.
Coordinates are real, and comparisons use squared Euclidean distances. -/

namespace TrimmedPairs

abbrev Point := ℝ × ℝ
abbrev Edge := Point × Point

def sq (p : Point) : ℝ := p.1 ^ 2 + p.2 ^ 2
def proj (u p : Point) : ℝ := u.1 * p.1 + u.2 * p.2
def disp (e : Edge) : Point := e.2 - e.1

private theorem proj_disp (u : Point) (e : Edge) :
    proj u (disp e) = proj u e.2 - proj u e.1 := by
  simp [proj,disp]; ring

private theorem equality_displacement (u v : Point) (W : ℝ)
    (hu : sq u = 1) (hw : 0 ≤ W) (hp : W ≤ proj u v) (hd : sq v ≤ W ^ 2) :
    v = (W * u.1, W * u.2) := by
  have formula : (v.1-W*u.1)^2+(v.2-W*u.2)^2 =
      sq v - 2*W*proj u v + W^2 := by
    unfold sq at hu ⊢
    unfold proj
    linear_combination W^2 * hu
  have nonpos : (v.1-W*u.1)^2+(v.2-W*u.2)^2 ≤ 0 := by
    rw [formula]
    nlinarith [mul_nonneg hw (sub_nonneg.mpr hp)]
  exact Prod.ext (by nlinarith [sq_nonneg (v.2-W*u.2),sq_nonneg (v.1-W*u.1)])
    (by nlinarith [sq_nonneg (v.2-W*u.2),sq_nonneg (v.1-W*u.1)])

/-- Every bottom/top pair has projected separation at least W. At most t of
these t² pairs can attain Euclidean distance W or less. -/
theorem cross_count (B T : Finset Point) (u : Point) (W : ℝ) (t : ℕ)
    (hB : B.card=t) (hT : T.card=t) (hu : sq u=1) (hw : 0≤W)
    (hgap : ∀ a ∈ B, ∀ b ∈ T, W ≤ proj u b - proj u a) :
    t*(t-1) ≤ (((B.product T).filter fun e => W^2 < sq (disp e)).card) := by
  classical
  let short := (B.product T).filter (fun e => ¬ W^2 < sq (disp e))
  have heq (e : Edge) (he : e ∈ short) : disp e=(W*u.1,W*u.2) := by
    obtain ⟨hm,hs⟩ := Finset.mem_filter.mp he
    obtain ⟨ha,hb⟩ := Finset.mem_product.mp hm
    exact equality_displacement u (disp e) W hu hw
      (by rw [proj_disp]; exact hgap e.1 ha e.2 hb) (le_of_not_gt hs)
  have hshort : short.card ≤ B.card := by
    apply Finset.card_le_card_of_injOn Prod.fst
    · intro e he
      exact (Finset.mem_product.mp (Finset.mem_filter.mp he).1).1
    · intro e he e' he' hf
      have hv : e.2-e.1=e'.2-e'.1 := (heq e he).trans (heq e' he').symm
      exact Prod.ext hf (sub_left_inj.mp (by simpa only [hf] using hv))
  have count := (B.product T).card_filter_add_card_filter_not
    (fun e => W^2 < sq (disp e))
  change _ + short.card = _ at count
  have hsize : (B.product T).card=B.card*T.card := Finset.card_product B T
  rw [hsize,hB,hT] at count
  rw [hB] at hshort
  rw [Nat.mul_sub_left_distrib, Nat.mul_one]
  exact Nat.sub_le_of_le_add (count.symm.le.trans (Nat.add_le_add_left hshort _))

private theorem unit_along (v : Point) (W : ℝ) (hw : 0≤W) (hv : W^2 < sq v) :
    ∃ u : Point, sq u=1 ∧ W < proj u v := by
  let s := Real.sqrt (sq v)
  have hs : 0<s := Real.sqrt_pos.2 (by nlinarith [sq_nonneg W])
  have hs2 : s^2=sq v := Real.sq_sqrt (by linarith [sq_nonneg W])
  have hcoords : s^2=v.1^2+v.2^2 := hs2
  have hn := ne_of_gt hs
  refine ⟨(v.1/s,v.2/s),?_,?_⟩
  · change (v.1/s)^2+(v.2/s)^2=1
    field_simp
    nlinarith [hcoords]
  · change W < v.1/s*v.1+v.2/s*v.2
    have he : v.1/s*v.1+v.2/s*v.2=s := by
      field_simp
      nlinarith [hcoords]
    rw [he]
    nlinarith

/-- For a fixed oriented vector, each occurrence outside a trimmed projection
interval is determined by one of the endpoints in its two strict tails. -/
theorem occurrences (E : Finset Edge) (A : Finset Point)
    (v u : Point) (lo hi : ℝ) (t : ℕ)
    (hend : ∀ e ∈ E, e.1 ∈ A ∧ e.2 ∈ A)
    (hgap : hi-lo < proj u v)
    (hl : (A.filter (fun a => proj u a < lo)).card ≤ t-1)
    (hh : (A.filter (fun a => hi < proj u a)).card ≤ t-1) :
    (E.filter (fun e => disp e=v)).card ≤ 2*(t-1) := by
  classical
  let fiber := E.filter (fun e => disp e=v)
  let lows := fiber.filter (fun e => proj u e.1 < lo)
  let highs := fiber.filter (fun e => ¬ proj u e.1 < lo)
  have low_count : lows.card ≤ (A.filter (fun a => proj u a < lo)).card := by
    apply Finset.card_le_card_of_injOn Prod.fst
    · intro e he
      obtain ⟨hf,hr⟩ := Finset.mem_filter.mp he
      exact Finset.mem_filter.mpr ⟨(hend e (Finset.mem_filter.mp hf).1).1,hr⟩
    · intro e he e' he' hf
      have h := (Finset.mem_filter.mp (Finset.mem_filter.mp he).1).2
      have h' := (Finset.mem_filter.mp (Finset.mem_filter.mp he').1).2
      have hv : e.2-e.1=e'.2-e'.1 := h.trans h'.symm
      exact Prod.ext hf (sub_left_inj.mp (by simpa only [hf] using hv))
  have high_count : highs.card ≤ (A.filter (fun a => hi < proj u a)).card := by
    apply Finset.card_le_card_of_injOn Prod.snd
    · intro e he
      obtain ⟨hf,hr⟩ := Finset.mem_filter.mp he
      obtain ⟨hm,hv⟩ := Finset.mem_filter.mp hf
      have hp := proj_disp u e
      rw [hv] at hp
      exact Finset.mem_filter.mpr ⟨(hend e hm).2,by linarith [le_of_not_gt hr]⟩
    · intro e he e' he' hf
      have h := (Finset.mem_filter.mp (Finset.mem_filter.mp he).1).2
      have h' := (Finset.mem_filter.mp (Finset.mem_filter.mp he').1).2
      have hv : e.2-e.1=e'.2-e'.1 := h.trans h'.symm
      exact Prod.ext (sub_right_inj.mp (by simpa only [hf] using hv)) hf
  have count := fiber.card_filter_add_card_filter_not (fun e => proj u e.1 < lo)
  change lows.card + highs.card = fiber.card at count
  change fiber.card ≤ _
  omega

/-- The two inequalities from the same cutoff. E may be the canonically oriented
endpoint pairs of any given radius above W. Orient equal unsigned vectors alike,
so (E.image disp).card counts unsigned displacements for that radius. -/
theorem trimmed_counts (A B T : Finset Point) (E : Finset Edge) (u : Point) (W : ℝ) (t : ℕ)
    (hB : B.card=t) (hT : T.card=t) (hu : sq u=1) (hw : 0≤W)
    (hgap : ∀ a ∈ B, ∀ b ∈ T, W ≤ proj u b - proj u a)
    (hend : ∀ e ∈ E, e.1 ∈ A ∧ e.2 ∈ A)
    (hlong : ∀ e ∈ E, W^2 < sq (disp e))
    (htrim : ∀ a : Point, sq a=1 → ∃ lo hi : ℝ, hi-lo ≤ W ∧
      (A.filter (fun p => proj a p < lo)).card ≤ t-1 ∧
      (A.filter (fun p => hi < proj a p)).card ≤ t-1) :
    t*(t-1) ≤ (((B.product T).filter fun e => W^2 < sq (disp e)).card) ∧
    E.card ≤ 2*(t-1)*(E.image disp).card := by
  classical
  refine ⟨cross_count B T u W t hB hT hu hw hgap,?_⟩
  calc
    E.card = ∑ v ∈ E.image disp, (E.filter fun e => disp e=v).card :=
        Finset.card_eq_sum_card_image disp E
    _ ≤ ∑ _v ∈ E.image disp, 2*(t-1) := by
      apply Finset.sum_le_sum
      intro v hv
      obtain ⟨e,he,rfl⟩ := Finset.mem_image.mp hv
      obtain ⟨a,ha,hh⟩ := unit_along (disp e) W hw (hlong e he)
      obtain ⟨lo,hi,hwidth,hlo,hhi⟩ := htrim a ha
      exact occurrences E A (disp e) a lo hi t hend (lt_of_le_of_lt hwidth hh) hlo hhi
    _ = _ := by simp [Nat.mul_comm]

end TrimmedPairs

#print axioms TrimmedPairs.trimmed_counts
