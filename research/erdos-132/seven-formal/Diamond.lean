import Mathlib.Analysis.Real.Sqrt
import Mathlib.Data.Finset.Card
import Mathlib.Tactic

/-! Two Euclidean distances to the vertices of two equilateral triangles
sharing an edge. Coordinates, distances and the classification are real. -/

namespace Diamond

abbrev Point := ℝ × ℝ

noncomputable def vertices (g : ℝ) : Finset Point :=
  {(g, 0), (-g, 0), (0, 1), (0, -1)}

def sqDistance (p q : Point) : ℝ :=
  (p.1 - q.1)^2 + (p.2 - q.2)^2

noncomputable def distances (g : ℝ) (p : Point) : Finset ℝ :=
  (vertices g).image (fun q => Real.sqrt (sqDistance p q))

noncomputable def squaredLabels (g : ℝ) (p : Point) : Finset ℝ :=
  (vertices g).image (sqDistance p)

private theorem pair_exhausts {s : Finset ℝ} (hs : s.card ≤ 2)
    {a b c : ℝ} (ha : a ∈ s) (hb : b ∈ s) (hc : c ∈ s) (hab : a ≠ b) :
    c = a ∨ c = b := by
  classical
  by_contra! h
  have hsub : ({c, a, b} : Finset ℝ) ⊆ s := by
    intro x hx
    simp only [Finset.mem_insert, Finset.mem_singleton] at hx
    rcases hx with rfl | rfl | rfl <;> assumption
  have hcard := Finset.card_le_card hsub
  have hnew : c ∉ ({a, b} : Finset ℝ) := by simp [h.1, h.2]
  rw [Finset.card_insert_of_notMem hnew, Finset.card_pair hab] at hcard
  omega

private theorem two_label_algebra (s : Finset ℝ) (hs : s.card ≤ 2) (m X Y : ℝ)
    (ha : m + 3 + 2 * X ∈ s) (hb : m + 3 - 2 * X ∈ s)
    (hc : m + 1 + 2 * Y ∈ s) (hd : m + 1 - 2 * Y ∈ s) :
    (X = 0 ∧ (Y = 0 ∨ Y = 1 ∨ Y = -1)) ∨ ((X = 1 ∨ X = -1) ∧ Y = 0) := by
  by_cases hx : X = 0
  · refine Or.inl ⟨hx, ?_⟩
    by_cases hy : Y = 0
    · exact Or.inl hy
    · have hcd : m + 1 + 2 * Y ≠ m + 1 - 2 * Y := by
        intro h
        exact hy (by linarith)
      rcases pair_exhausts hs hc hd ha hcd with h | h
      · exact Or.inr (Or.inl (by linarith))
      · exact Or.inr (Or.inr (by linarith))
  · have hab : m + 3 + 2 * X ≠ m + 3 - 2 * X := by
      intro h
      exact hx (by linarith)
    rcases pair_exhausts hs ha hb hc hab with hca | hcb <;>
      rcases pair_exhausts hs ha hb hd hab with hda | hdb
    · exact Or.inr ⟨Or.inr (by linarith), by linarith⟩
    · exfalso; linarith
    · exfalso; linarith
    · exact Or.inr ⟨Or.inl (by linarith), by linarith⟩

private theorem squared_card_le (g : ℝ) (p : Point) :
    (squaredLabels g p).card ≤ (distances g p).card := by
  classical
  have heq : (distances g p).image (fun r => r^2) = squaredLabels g p := by
    simp only [distances, squaredLabels, Finset.image_image]
    apply Finset.image_congr
    intro q hq
    exact Real.sq_sqrt (by unfold sqDistance; positivity)
  rw [← heq]
  exact Finset.card_image_le

/-- Every real point seeing the diamond vertices at at most two distances. -/
theorem classify (g : ℝ) (hg : g^2 = 3) (p : Point) (h : (distances g p).card ≤ 2) :
    p = (0, 0) ∨ p = (0, 1) ∨ p = (0, -1) ∨ p = (1/g, 0) ∨ p = (-1/g, 0) := by
  classical
  obtain ⟨x, y⟩ := p
  let s := squaredLabels g (x,y)
  have from_anchor (q : Point) (hq : q ∈ vertices g) : sqDistance (x,y) q ∈ s :=
    Finset.mem_image_of_mem _ hq
  have ha := from_anchor (-g,0) (by simp [vertices])
  have hb := from_anchor (g,0) (by simp [vertices])
  have hc := from_anchor (0,-1) (by simp [vertices])
  have hd := from_anchor (0,1) (by simp [vertices])
  have ea : sqDistance (x,y) (-g,0) = (x^2+y^2) + 3 + 2*(g*x) := by
    dsimp [sqDistance]; nlinarith
  have eb : sqDistance (x,y) (g,0) = (x^2+y^2) + 3 - 2*(g*x) := by
    dsimp [sqDistance]; nlinarith
  have ec : sqDistance (x,y) (0,-1) = (x^2+y^2) + 1 + 2*y := by
    dsimp [sqDistance]; ring
  have ed : sqDistance (x,y) (0,1) = (x^2+y^2) + 1 - 2*y := by
    dsimp [sqDistance]; ring
  rw [ea] at ha
  rw [eb] at hb
  rw [ec] at hc
  rw [ed] at hd
  have hg0 : g ≠ 0 := by intro hz; rw [hz] at hg; norm_num at hg
  rcases two_label_algebra s ((squared_card_le g (x,y)).trans h)
      (x^2+y^2) (g*x) y ha hb hc hd with ⟨hx, hy⟩ | ⟨hx, hy⟩
  · have hzero : x = 0 := (mul_eq_zero.mp hx).resolve_left hg0
    rcases hy with hy | hy | hy <;> simp [hzero, hy]
  · rcases hx with hx | hx
    · have h1 : x = 1/g := (eq_div_iff hg0).2 (by simpa [mul_comm] using hx)
      simp [h1, hy]
    · have h1 : x = -1/g := (eq_div_iff hg0).2 (by simpa [mul_comm] using hx)
      simp [h1, hy]

/-- At most three exterior observers can see the normalized real diamond
at at most two Euclidean distances. -/
theorem exterior_card_le_three (X : Finset Point)
    (h : ∀ p ∈ X, p ∉ vertices (Real.sqrt 3) ∧ (distances (Real.sqrt 3) p).card ≤ 2) :
    X.card ≤ 3 := by
  classical
  let g : ℝ := Real.sqrt 3
  have hg : g^2 = 3 := Real.sq_sqrt (by norm_num)
  have sub : X ⊆ ({(0,0), (1/g,0), (-1/g,0)} : Finset Point) := by
    intro p hp
    obtain ⟨hext, hdist⟩ := h p hp
    rcases classify g hg p hdist with h0 | h1 | h2 | h3 | h4
    · simp [h0]
    · exact False.elim (hext (by simp [h1, vertices]))
    · exact False.elim (hext (by simp [h2, vertices]))
    · simp [h3]
    · simp [h4]
  exact (Finset.card_le_card sub).trans Finset.card_le_three

#print axioms Diamond.classify
#print axioms Diamond.exterior_card_le_three

end Diamond
