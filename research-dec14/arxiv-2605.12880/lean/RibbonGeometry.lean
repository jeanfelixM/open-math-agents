import Mathlib

open scoped BigOperators

namespace OMA.S_arxiv_2605_12880

abbrev Cell := ℤ × ℤ
abbrev Perm (n : ℕ) := Equiv.Perm (Fin n)
abbrev PolynomialFamily (n : ℕ) := Perm n → Perm n → Polynomial ℤ

def content (p : Cell) : ℤ := p.2 - p.1

def InfiniteRibbon (box : ℤ → Cell) : Prop :=
  (∀ c, content (box c) = c) ∧
  (∀ c, box (c + 1) - box c = (-1, 0) ∨ box (c + 1) - box c = (0, 1)) ∧
  ∃ lo hi : ℤ, lo ≤ hi ∧
    ∃ leftStep rightStep : Cell,
      (∀ c, c < lo → box (c + 1) - box c = leftStep) ∧
      (∀ c, hi ≤ c → box (c + 1) - box c = rightStep)

def diagramCells (D : YoungDiagram) : Finset Cell :=
  D.cells.image fun p => ((p.1 : ℤ), (p.2 : ℤ))

def copyIndex (box : ℤ → Cell) (p : Cell) : ℤ :=
  p.1 - (box (content p)).1

def RibbonDecomposition {n : ℕ} (box : ℤ → Cell) (shape : Finset Cell)
    (copies lower upper : Fin n → ℤ) : Prop :=
  StrictMono copies ∧ Set.range copies = ((shape.image (copyIndex box)) : Set ℤ) ∧
    ∀ i, lower i < upper i ∧
      ((shape.filter fun p => copyIndex box p = copies i).image content) =
        Finset.Ico (lower i) (upper i)

noncomputable def skewSchur (shape : Finset Cell) (alphabetSize : ℕ) :
    MvPolynomial (Fin alphabetSize) ℤ := by
  classical
  exact ∑ T : (↥shape → Fin alphabetSize),
    if (∀ a b : ↥shape,
      (a.val.1 = b.val.1 → a.val.2 < b.val.2 → T a ≤ T b) ∧
      (a.val.2 = b.val.2 → a.val.1 < b.val.1 → T a < T b)) then
      ∏ a : ↥shape, MvPolynomial.X (T a)
    else 0

noncomputable def ribbonEntry (box : ℤ → Cell) (a b : ℤ) (alphabetSize : ℕ) :
    MvPolynomial (Fin alphabetSize) ℤ :=
  if b < a then 0 else skewSchur ((Finset.Ico a b).image box) alphabetSize

noncomputable def inversionCount {n : ℕ} (w : Perm n) : ℕ :=
  (Finset.univ.filter fun ij : Fin n × Fin n => ij.1 < ij.2 ∧ w ij.2 < w ij.1).card

noncomputable def upperPrefixCount {n : ℕ} (w : Perm n) (i j : Fin n) : ℕ :=
  (Finset.univ.filter fun k : Fin n => k ≤ i ∧ j ≤ w k).card

def BruhatLE {n : ℕ} (u v : Perm n) : Prop :=
  ∀ i j : Fin n, upperPrefixCount u i j ≤ upperPrefixCount v i j

def RPolynomials {n : ℕ} (R : PolynomialFamily n) : Prop :=
  (∀ u, R u u = 1) ∧ (∀ u v, ¬ BruhatLE u v → R u v = 0) ∧
    ∀ (u v : Perm n) (i j : Fin n), j.val = i.val + 1 →
      let s : Perm n := Equiv.swap i j
      inversionCount (v * s) < inversionCount v →
        R u v = if inversionCount (u * s) < inversionCount u then R (u * s) (v * s)
          else Polynomial.X * R (u * s) (v * s) + (Polynomial.X - 1) * R u (v * s)

noncomputable def reverseAt (d : ℕ) (f : Polynomial ℤ) : Polynomial ℤ :=
  ∑ i ∈ Finset.range (d + 1), Polynomial.C (f.coeff i) * Polynomial.X ^ (d - i)

def KLPolynomials {n : ℕ} (R K : PolynomialFamily n) : Prop := by
  classical
  exact (∀ u, K u u = 1) ∧ (∀ u v, ¬ BruhatLE u v → K u v = 0) ∧
    ∀ u v, BruhatLE u v → u ≠ v →
      let d := inversionCount v - inversionCount u
      2 * (K u v).natDegree < d ∧
        reverseAt d (K u v) =
          ∑ z : Perm n, R u z * K z v

noncomputable def immanant {n alphabetSize : ℕ} (K : PolynomialFamily n) (v : Perm n)
    (A : Matrix (Fin n) (Fin n) (MvPolynomial (Fin alphabetSize) ℤ)) :
    MvPolynomial (Fin alphabetSize) ℤ :=
  ∑ w : Perm n,
    MvPolynomial.C ((-1 : ℤ) ^ (inversionCount w - inversionCount v) *
      (K (Fin.revPerm * w) (Fin.revPerm * v)).eval 1) * ∏ i : Fin n, A i (w i)

def SchurPositive (F : ∀ alphabetSize : ℕ, MvPolynomial (Fin alphabetSize) ℤ) : Prop :=
  ∃ coeff : YoungDiagram →₀ ℕ, ∀ alphabetSize,
    F alphabetSize = coeff.sum (fun D a =>
      MvPolynomial.C (a : ℤ) * skewSchur (diagramCells D) alphabetSize)

end OMA.S_arxiv_2605_12880

/-!
The active cells of an arbitrary compatible skew diagram. We work directly in
the zero-based integer coordinates of the statement. A covered interval of
contents need not be maximal, which lets us use the results inside one run.
-/

namespace OMA.S_arxiv_2605_12880.RibbonGeometry

variable {n : ℕ} {box : ℤ → Cell} {outer inner : YoungDiagram}
  {copies lower upper : Fin n → ℤ}

/-- The unique cell at a given copy label and content. -/
def cellAt (box : ℤ → Cell) (k c : ℤ) : Cell :=
  ((box c).1 + k, (box c).2 + k)

def Active (lower upper : Fin n → ℤ) (i : Fin n) (c : ℤ) : Prop :=
  lower i ≤ c ∧ c < upper i

def Covered (lower upper : Fin n → ℤ) (a b : ℤ) : Prop :=
  ∀ c, a ≤ c → c ≤ b → ∃ i, Active lower upper i c

def Between (i k j : Fin n) : Prop :=
  (i ≤ k ∧ k ≤ j) ∨ (j ≤ k ∧ k ≤ i)

theorem Covered.restrict {a b c d : ℤ} (h : Covered lower upper a b)
    (hac : a ≤ c) (hdb : d ≤ b) : Covered lower upper c d :=
  fun x hx hy => h x (hac.trans hx) (hy.trans hdb)

theorem Between.symm {i k j : Fin n} (h : Between i k j) : Between j k i :=
  Or.symm h

theorem active_iff_mem (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    (i : Fin n) (c : ℤ) :
    Active lower upper i c ↔
      cellAt box (copies i) c ∈ diagramCells outer \ diagramCells inner := by
  change (lower i ≤ c ∧ c < upper i) ↔ _
  rw [← Finset.mem_Ico, ← (hd.2.2 i).2, Finset.mem_image]
  have hc := hr.1 c
  constructor
  · rintro ⟨p, hp, he⟩
    obtain ⟨hp, hk⟩ := Finset.mem_filter.mp hp
    unfold copyIndex at hk
    rw [he] at hk
    have eq : p = cellAt box (copies i) c := by
      unfold content at he hc
      ext <;> simp only [cellAt] <;> omega
    exact eq ▸ hp
  · intro hm
    have he : content (cellAt box (copies i) c) = c := by
      unfold content at hc
      simp only [content, cellAt]
      omega
    refine ⟨_, Finset.mem_filter.mpr ⟨hm, ?_⟩, he⟩
    rw [copyIndex, he]
    simp [cellAt]

private theorem diagram_down {D : YoungDiagram} {p q : Cell}
    (hn : 0 ≤ p.1 ∧ 0 ≤ p.2) (hpq : p ≤ q) (hq : q ∈ diagramCells D) :
    p ∈ diagramCells D := by
  obtain ⟨⟨a, b⟩, hab, rfl⟩ := Finset.mem_image.mp hq
  have ha : p.1 ≤ (a : ℤ) := hpq.1
  have hb : p.2 ≤ (b : ℤ) := hpq.2
  exact Finset.mem_image.mpr ⟨(p.1.toNat, p.2.toNat),
    D.up_left_mem (by omega) (by omega) hab, Prod.ext (by simp [hn.1]) (by simp [hn.2])⟩

/-- Coordinatewise order convexity, including the boundary of the natural grid. -/
theorem skew_convex {p q r : Cell} (hp : p ∈ diagramCells outer \ diagramCells inner)
    (hr : r ∈ diagramCells outer \ diagramCells inner) (hpq : p ≤ q) (hqr : q ≤ r) :
    q ∈ diagramCells outer \ diagramCells inner := by
  obtain ⟨hpo, hpi⟩ := Finset.mem_sdiff.mp hp
  obtain ⟨⟨a, b⟩, _, rfl⟩ := Finset.mem_image.mp hpo
  have hn : (0 : ℤ) ≤ a ∧ (0 : ℤ) ≤ b := ⟨by omega, by omega⟩
  exact Finset.mem_sdiff.mpr
    ⟨diagram_down ⟨hn.1.trans hpq.1, hn.2.trans hpq.2⟩ hqr (Finset.mem_sdiff.mp hr).1,
      fun h => hpi (diagram_down hn hpq h)⟩

theorem cellAt_near_le (hr : InfiniteRibbon box) {c d k l : ℤ}
    (hcd : c ≤ d + 1) (hdc : d ≤ c + 1) (hkl : k < l) :
    cellAt box k c ≤ cellAt box l d := by
  have hs : (c = d ∨ d = c + 1 ∨ c = d + 1) := by omega
  rcases hs with rfl | rfl | rfl
  · exact Prod.mk_le_mk.mpr ⟨by omega, by omega⟩
  · rcases hr.2.1 c with h | h <;> have h₁ := congrArg Prod.fst h <;>
      have h₂ := congrArg Prod.snd h <;> simp only [Prod.fst_sub, Prod.snd_sub] at h₁ h₂ <;>
      exact Prod.mk_le_mk.mpr ⟨by omega, by omega⟩
  · rcases hr.2.1 d with h | h <;> have h₁ := congrArg Prod.fst h <;>
      have h₂ := congrArg Prod.snd h <;> simp only [Prod.fst_sub, Prod.snd_sub] at h₁ h₂ <;>
      exact Prod.mk_le_mk.mpr ⟨by omega, by omega⟩

theorem active_between_near (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {i j k : Fin n} {c d : ℤ}
    (hi : Active lower upper i c) (hj : Active lower upper j d)
    (hcd : c ≤ d + 1) (hdc : d ≤ c + 1) (hik : i < k) (hkj : k < j) :
    Active lower upper k c := by
  rw [active_iff_mem hr hd] at hi hj ⊢
  exact skew_convex hi hj (cellAt_near_le hr (by omega) (by omega) (hd.1 hik))
    (cellAt_near_le hr hcd hdc (hd.1 hkj))

/-- The active labels at one content form an interval of indices. -/
theorem active_between (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {i j k : Fin n} {c : ℤ} (hi : Active lower upper i c)
    (hj : Active lower upper j c) (h : Between i k j) :
    Active lower upper k c := by
  by_cases hik : i = k
  · exact hik ▸ hi
  by_cases hjk : j = k
  · exact hjk ▸ hj
  rcases h with h | h
  · exact active_between_near hr hd hi hj (by omega) (by omega) (by omega) (by omega)
  · exact active_between_near hr hd hj hi (by omega) (by omega) (by omega) (by omega)

/-- A discrete intermediate value property through occupied consecutive contents.
The endpoints may occur in either order in the label list. -/
theorem active_between_span (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {a b : ℤ} {i j k : Fin n} (hab : a ≤ b) (hcov : Covered lower upper a b)
    (hi : Active lower upper i a) (hj : Active lower upper j b) (h : Between i k j) :
    ∃ c, a ≤ c ∧ c ≤ b ∧ Active lower upper k c := by
  induction b, hab using Int.leInduction generalizing j with
  | base => exact ⟨a, le_rfl, le_rfl, active_between hr hd hi hj h⟩
  | succ b hab ih =>
    obtain ⟨t, ht⟩ := hcov b hab (by omega)
    by_cases hkt : Between i k t
    · obtain ⟨c, hc, hc', hk⟩ := ih (hcov.restrict le_rfl (by omega)) ht hkt
      exact ⟨c, hc, by omega, hk⟩
    by_cases he : j = k
    · exact ⟨b + 1, by omega, le_rfl, he ▸ hj⟩
    unfold Between at h hkt
    rcases lt_or_ge t k with htk | htk
    · exact ⟨b, hab, by omega,
        active_between_near hr hd ht hj (by omega) (by omega) htk (by omega)⟩
    · exact ⟨b + 1, by omega, le_rfl,
        active_between_near hr hd hj ht (by omega) (by omega) (by omega) (by omega)⟩

end OMA.S_arxiv_2605_12880.RibbonGeometry

/-!
Here the intermediate labels range over all integers, using the exact
copy-range condition of RibbonDecomposition.
-/

namespace OMA.S_arxiv_2605_12880.RibbonGeometry

variable {n : ℕ} {box : ℤ → Cell} {outer inner : YoungDiagram}
  {copies lower upper : Fin n → ℤ}

theorem cell_has_label (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {k c : ℤ} (hm : cellAt box k c ∈ diagramCells outer \ diagramCells inner) :
    ∃ i, copies i = k ∧ Active lower upper i c := by
  have he : content (cellAt box k c) = c := by
    have hc := hr.1 c
    unfold content at hc
    simp only [content, cellAt]
    omega
  have hk : k ∈ Set.range copies := by
    rw [hd.2.1]
    exact Finset.mem_image.mpr ⟨_, hm, by rw [copyIndex, he]; simp [cellAt]⟩
  obtain ⟨i, rfl⟩ := hk
  exact ⟨i, rfl, (active_iff_mem hr hd i c).mpr hm⟩

theorem content_occupied_iff
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    (c : ℤ) :
    (∃ i, Active lower upper i c) ↔
      c ∈ (diagramCells outer \ diagramCells inner).image content := by
  constructor
  · rintro ⟨i, hi⟩
    have hmem : c ∈ Finset.Ico (lower i) (upper i) := Finset.mem_Ico.mpr hi
    rw [← (hd.2.2 i).2] at hmem
    obtain ⟨p, hp, rfl⟩ := Finset.mem_image.mp hmem
    exact Finset.mem_image.mpr ⟨p, (Finset.mem_filter.mp hp).1, rfl⟩
  · intro hm
    obtain ⟨p, hp, rfl⟩ := Finset.mem_image.mp hm
    have hk : copyIndex box p ∈ Set.range copies := by
      rw [hd.2.1]
      exact Finset.mem_image.mpr ⟨_, hp, rfl⟩
    obtain ⟨i, hi⟩ := hk
    refine ⟨i, Finset.mem_Ico.mp ?_⟩
    rw [← (hd.2.2 i).2]
    exact Finset.mem_image.mpr ⟨_, Finset.mem_filter.mpr ⟨hp, hi.symm⟩, rfl⟩

/-- All strictly intermediate integer labels occur, even across a single
step. Keeping d = c gives the entire interval of labels at one content. -/
theorem label_between_near (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {i j : Fin n} {c d k : ℤ} (hi : Active lower upper i c)
    (hj : Active lower upper j d) (hcd : c ≤ d + 1) (hdc : d ≤ c + 1)
    (hik : copies i < k) (hkj : k < copies j) :
    ∃ t, copies t = k ∧ Active lower upper t c := by
  rw [active_iff_mem hr hd] at hi hj
  exact cell_has_label hr hd (skew_convex hi hj
    (cellAt_near_le hr (by omega) (by omega) hik) (cellAt_near_le hr hcd hdc hkj))

/-- The union of the active sets on any occupied interval is an interval
of integer labels, not merely an interval in the finite order of copies. -/
theorem label_between_span (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {a b k : ℤ} {i j : Fin n} (hab : a ≤ b) (hcov : Covered lower upper a b)
    (hi : Active lower upper i a) (hj : Active lower upper j b)
    (h : (copies i ≤ k ∧ k ≤ copies j) ∨ (copies j ≤ k ∧ k ≤ copies i)) :
    ∃ t c, copies t = k ∧ a ≤ c ∧ c ≤ b ∧ Active lower upper t c := by
  by_cases he : copies i = k
  · exact ⟨i, a, he, le_rfl, hab, hi⟩
  induction b, hab using Int.leInduction generalizing j with
  | base =>
    by_cases he' : copies j = k
    · exact ⟨j, a, he', le_rfl, le_rfl, hj⟩
    rcases h with h | h
    · obtain ⟨t, htk, ht⟩ :=
        label_between_near hr hd hi hj (by omega) (by omega) (by omega : copies i < k) (by omega)
      exact ⟨t, a, htk, le_rfl, le_rfl, ht⟩
    · obtain ⟨t, htk, ht⟩ :=
        label_between_near hr hd hj hi (by omega) (by omega) (by omega : copies j < k) (by omega)
      exact ⟨t, a, htk, le_rfl, le_rfl, ht⟩
  | succ b hab ih =>
    obtain ⟨r, hr'⟩ := hcov b hab (by omega)
    by_cases hkr : (copies i ≤ k ∧ k ≤ copies r) ∨ (copies r ≤ k ∧ k ≤ copies i)
    · obtain ⟨t, c, ht, hc, hc', hm⟩ := ih (hcov.restrict le_rfl (by omega)) hr' hkr
      exact ⟨t, c, ht, hc, by omega, hm⟩
    by_cases he' : copies j = k
    · exact ⟨j, b + 1, he', by omega, le_rfl, hj⟩
    rcases h with h | h
    · obtain ⟨t, htk, ht⟩ := label_between_near hr hd hr' hj (by omega) (by omega)
        (by omega : copies r < k) (by omega)
      exact ⟨t, b, htk, hab, by omega, ht⟩
    · obtain ⟨t, htk, ht⟩ := label_between_near hr hd hj hr' (by omega) (by omega)
        (by omega : copies j < k) (by omega)
      exact ⟨t, b + 1, htk, by omega, le_rfl, ht⟩

end OMA.S_arxiv_2605_12880.RibbonGeometry

/-!
Events at cuts of a run of occupied contents. The Boolean direction is true for
a right step and false for an up step. Flipping it reverses the order on labels.
-/

namespace OMA.S_arxiv_2605_12880.RibbonGeometry

variable {n : ℕ} {box : ℤ → Cell} {outer inner : YoungDiagram}
  {copies lower upper : Fin n → ℤ}

def Step (box : ℤ → Cell) (c : ℤ) (s : Bool) : Prop :=
  box c - box (c - 1) = if s then (0, 1) else (-1, 0)

def Earlier (s : Bool) (i j : Fin n) : Prop :=
  if s then i ≤ j else j ≤ i

def StrictlyEarlier (s : Bool) (i j : Fin n) : Prop :=
  if s then i < j else j < i

theorem step_exists (hr : InfiniteRibbon box) (c : ℤ) : ∃ s, Step box c s := by
  have ht := hr.2.1 (c - 1)
  rw [sub_add_cancel] at ht
  rcases ht with ht | ht
  · exact ⟨false, ht⟩
  · exact ⟨true, ht⟩

private theorem right_le {c k : ℤ} (h : Step box c true) :
    cellAt box k (c - 1) ≤ cellAt box k c := by
  have h₁ := congrArg Prod.fst h
  have h₂ := congrArg Prod.snd h
  simp only [Prod.fst_sub, Prod.snd_sub, if_true] at h₁ h₂
  exact Prod.mk_le_mk.mpr ⟨by omega, by omega⟩

private theorem up_le {c k : ℤ} (h : Step box c false) :
    cellAt box k c ≤ cellAt box k (c - 1) := by
  have h₁ := congrArg Prod.fst h
  have h₂ := congrArg Prod.snd h
  simp only [Prod.fst_sub, Prod.snd_sub, Bool.false_eq_true, if_false] at h₁ h₂
  exact Prod.mk_le_mk.mpr ⟨by omega, by omega⟩

private theorem missing_below (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {i j : Fin n} {a b d : ℤ} (ha : Active lower upper i a)
    (hb : ¬ Active lower upper i b) (hj : Active lower upper j d)
    (hdb : d ≤ b + 1) (hbd : b ≤ d + 1)
    (hle : cellAt box (copies i) b ≤ cellAt box (copies i) a) : i ≤ j := by
  rw [active_iff_mem hr hd] at ha hb hj
  exact le_of_not_gt fun h => hb
    (skew_convex hj ha (cellAt_near_le hr hdb hbd (hd.1 h)) hle)

private theorem missing_above (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {i j : Fin n} {a b d : ℤ} (ha : Active lower upper i a)
    (hb : ¬ Active lower upper i b) (hj : Active lower upper j d)
    (hdb : d ≤ b + 1) (hbd : b ≤ d + 1)
    (hle : cellAt box (copies i) a ≤ cellAt box (copies i) b) : j ≤ i := by
  rw [active_iff_mem hr hd] at ha hb hj
  exact le_of_not_gt fun h => hb
    (skew_convex ha hj hle (cellAt_near_le hr hbd hdb (hd.1 h)))

/-- A new label is extremal among the active labels on both sides of its cut. -/
theorem birth_side (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {i j : Fin n} {s : Bool} {d : ℤ} (hs : Step box (lower i) s)
    (hj : Active lower upper j d) (hd' : d = lower i - 1 ∨ d = lower i) :
    Earlier s i j := by
  have ha : Active lower upper i (lower i) := ⟨le_rfl, (hd.2.2 i).1⟩
  have hb : ¬ Active lower upper i (lower i - 1) := by unfold Active; omega
  cases s with
  | false => exact missing_above hr hd ha hb hj (by omega) (by omega) (up_le hs)
  | true => exact missing_below hr hd ha hb hj (by omega) (by omega) (right_le hs)

/-- A dying label is extremal among the active labels on both sides of its cut. -/
theorem death_side (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {i j : Fin n} {s : Bool} {d : ℤ} (hs : Step box (upper i) s)
    (hj : Active lower upper j d) (hd' : d = upper i - 1 ∨ d = upper i) :
    Earlier s j i := by
  have ha : Active lower upper i (upper i - 1) := by
    have := (hd.2.2 i).1
    unfold Active
    omega
  have hb : ¬ Active lower upper i (upper i) := by unfold Active; omega
  cases s with
  | false => exact missing_below hr hd ha hb hj (by omega) (by omega) (up_le hs)
  | true => exact missing_above hr hd ha hb hj (by omega) (by omega) (right_le hs)

theorem lower_injective (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper) :
    Function.Injective lower := by
  intro i j he
  obtain ⟨s, hs⟩ := step_exists hr (lower i)
  have hi : Active lower upper i (lower i) := ⟨le_rfl, (hd.2.2 i).1⟩
  have hj : Active lower upper j (lower j) := ⟨le_rfl, (hd.2.2 j).1⟩
  have h₁ := birth_side hr hd hs hj (Or.inr he.symm)
  rw [he] at hs
  have h₂ := birth_side hr hd hs hi (Or.inr he)
  cases s <;> simp only [Earlier, Bool.false_eq_true, if_false, if_true] at h₁ h₂ <;> omega

theorem upper_injective (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper) :
    Function.Injective upper := by
  intro i j he
  obtain ⟨s, hs⟩ := step_exists hr (upper i)
  have ha (x : Fin n) : Active lower upper x (upper x - 1) := by
    have := (hd.2.2 x).1
    unfold Active
    omega
  have h₁ := death_side hr hd hs (ha j) (Or.inl (by omega))
  rw [he] at hs
  have h₂ := death_side hr hd hs (ha i) (Or.inl (by omega))
  cases s <;> simp only [Earlier, Bool.false_eq_true, if_false, if_true] at h₁ h₂ <;> omega

/-- A birth is beyond every label active earlier in the same run, even one
which has since vanished. -/
theorem birth_before (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {i j : Fin n} {s : Bool} {d : ℤ} (hs : Step box (lower i) s)
    (hj : Active lower upper j d) (hd' : d < lower i)
    (hc : Covered lower upper d (lower i - 1)) : StrictlyEarlier s i j := by
  obtain ⟨k, hk⟩ := hc (lower i - 1) (by omega) le_rfl
  have hside := birth_side hr hd hs hk (Or.inl rfl)
  by_contra hn
  have hb : Between j i k := by
    cases s <;> simp only [Earlier, StrictlyEarlier, Bool.false_eq_true, if_false, if_true] at hside hn
      <;> unfold Between <;> omega
  obtain ⟨t, _, ht, hi⟩ := active_between_span hr hd (by omega) hc hj hk hb
  unfold Active at hi
  omega

/-- A death is beyond every label active later in the same run. -/
theorem death_after (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {i j : Fin n} {s : Bool} {d : ℤ} (hs : Step box (upper i) s)
    (hj : Active lower upper j d) (hd' : upper i ≤ d)
    (hc : Covered lower upper (upper i) d) : StrictlyEarlier s j i := by
  obtain ⟨k, hk⟩ := hc (upper i) le_rfl hd'
  have hside := death_side hr hd hs hk (Or.inr rfl)
  by_contra hn
  have hb : Between k i j := by
    cases s <;> simp only [Earlier, StrictlyEarlier, Bool.false_eq_true, if_false, if_true] at hside hn
      <;> unfold Between <;> omega
  obtain ⟨t, ht, _, hi⟩ := active_between_span hr hd hd' hc hk hj hb
  unfold Active at hi
  omega

/-- If a death precedes or coincides with a birth in its run, both events
have the same direction. This includes a shift between disjoint singletons. -/
theorem death_birth_same (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {i j : Fin n} {s t : Bool} (hdth : Step box (upper i) s) (hbr : Step box (lower j) t)
    (hij : upper i ≤ lower j) (hc : Covered lower upper (upper i - 1) (lower j)) :
    s = t := by
  have hi : Active lower upper i (upper i - 1) := by
    have := (hd.2.2 i).1
    unfold Active
    omega
  have hj : Active lower upper j (lower j) := ⟨le_rfl, (hd.2.2 j).1⟩
  have h₁ := birth_before hr hd hbr hi (by omega) (hc.restrict le_rfl (by omega))
  have h₂ := death_after hr hd hdth hj hij (hc.restrict (by omega) le_rfl)
  cases s <;> cases t <;> simp only [StrictlyEarlier, Bool.false_eq_true, if_false, if_true] at h₁ h₂
    <;> first | rfl | omega

end OMA.S_arxiv_2605_12880.RibbonGeometry

/-!
The central path of a single run, formalized without an assumed orientation.
The labels meeting [b-1,a] are exactly the labels satisfying b ≤ upper i
and lower i ≤ a. When b and a are the first death and last birth of a run,
these are all the labels of that run. Other runs impose no conditions.
-/

namespace OMA.S_arxiv_2605_12880.RibbonGeometry

variable {n : ℕ} {box : ℤ → Cell} {outer inner : YoungDiagram}
  {copies lower upper : Fin n → ℤ}

/-- The event and label ordering of the middle of a run. Suffix and prefix
refer to the order indicated by s, possibly the reverse of the original order. -/
structure Middle (box : ℤ → Cell) (lower upper : Fin n → ℤ) (b a : ℤ) (s : Bool) : Prop where
  events : ∀ c, b ≤ c → c ≤ a → (∃ i, lower i = c ∨ upper i = c) → Step box c s
  births : ∀ i j, b ≤ lower i → lower i ≤ a → lower j < lower i → b ≤ upper j →
    StrictlyEarlier s i j
  deaths : ∀ i j, b ≤ upper i → upper i ≤ a → upper i < upper j → lower j ≤ a →
    StrictlyEarlier s j i
  suffix_left : ∀ i j, Active lower upper i (b - 1) → b ≤ upper j → lower j ≤ a →
    Earlier s i j → Active lower upper j (b - 1)
  prefix_right : ∀ i j, Active lower upper i a → b ≤ upper j → lower j ≤ a →
    Earlier s j i → Active lower upper j a

theorem middle (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {x y : Fin n} {s : Bool} (hdth : Step box (upper x) s)
    (hxy : upper x ≤ lower y) (hc : Covered lower upper (upper x - 1) (lower y)) :
    Middle box lower upper (upper x) (lower y) s := by
  have birthStep (i : Fin n) (hb : upper x ≤ lower i) (ha : lower i ≤ lower y) :
      Step box (lower i) s := by
    obtain ⟨t, ht⟩ := step_exists hr (lower i)
    rw [death_birth_same hr hd hdth ht hb (hc.restrict le_rfl ha)]
    exact ht
  have deathStep (i : Fin n) (hb : upper x ≤ upper i) (ha : upper i ≤ lower y) :
      Step box (upper i) s := by
    obtain ⟨t, ht⟩ := step_exists hr (upper i)
    have he := death_birth_same hr hd ht (birthStep y hxy le_rfl) ha
      (hc.restrict (by omega) le_rfl)
    exact he ▸ ht
  have hb' (i j : Fin n) (hb : upper x ≤ lower i) (ha : lower i ≤ lower y)
      (hji : lower j < lower i) (hj : upper x ≤ upper j) : StrictlyEarlier s i j := by
    have hlen := (hd.2.2 j).1
    have hact : Active lower upper j (max (upper x - 1) (lower j)) := by
      unfold Active
      omega
    exact birth_before hr hd (birthStep i hb ha) hact (by omega)
      (hc.restrict (by omega) (by omega))
  have hd' (i j : Fin n) (hb : upper x ≤ upper i) (ha : upper i ≤ lower y)
      (hij : upper i < upper j) (hj : lower j ≤ lower y) : StrictlyEarlier s j i := by
    have hlen := (hd.2.2 j).1
    have hact : Active lower upper j (min (lower y) (upper j - 1)) := by
      unfold Active
      omega
    exact death_after hr hd (deathStep i hb ha) hact (by omega)
      (hc.restrict (by omega) (by omega))
  refine ⟨?_, hb', hd', ?_, ?_⟩
  · rintro c hb ha ⟨i, rfl | rfl⟩
    · exact birthStep i hb ha
    · exact deathStep i hb ha
  · intro i j hi hj hj' hij
    by_contra hn
    unfold Active at hi hn
    have h := hb' j i (by omega) hj' (by omega) (by omega)
    cases s <;> simp only [Earlier, StrictlyEarlier, Bool.false_eq_true, if_false, if_true] at hij h
      <;> omega
  · intro i j hi hj hj' hij
    by_contra hn
    unfold Active at hi hn
    have h := hd' j i hj (by omega) (by omega) (by omega)
    cases s <;> simp only [Earlier, StrictlyEarlier, Bool.false_eq_true, if_false, if_true] at hij h
      <;> omega

/-- A single run of the original list. The minimal coverage hypothesis here
mentions only the interval from the first death to the last birth. -/
theorem single_run_middle (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {x y : Fin n} (hfirst : ∀ i, upper x ≤ upper i) (hlast : ∀ i, lower i ≤ lower y)
    (hc : Covered lower upper (upper x - 1) (lower y)) :
    (lower y < upper x ∧ ∀ i, Active lower upper i (lower y)) ∨
    (upper x ≤ lower y ∧ ∃ s, Middle box lower upper (upper x) (lower y) s ∧
      (∀ i j, Active lower upper i (upper x - 1) → Earlier s i j →
        Active lower upper j (upper x - 1)) ∧
      (∀ i j, Active lower upper i (lower y) → Earlier s j i →
        Active lower upper j (lower y))) := by
  rcases lt_or_ge (lower y) (upper x) with h | h
  · exact Or.inl ⟨h, fun i => ⟨hlast i, h.trans_le (hfirst i)⟩⟩
  · obtain ⟨s, hs⟩ := step_exists hr (upper x)
    have hm := middle hr hd hs h hc
    exact Or.inr ⟨h, s, hm,
      fun i j hi => hm.suffix_left i j hi (hfirst j) (hlast j),
      fun i j hi => hm.prefix_right i j hi (hfirst j) (hlast j)⟩

end OMA.S_arxiv_2605_12880.RibbonGeometry

/-!
Two consequences of the exact rank inequalities used by the statement.
The southwest direction is obtained by complementing a prefix and using
the fact that a permutation has a fixed number of values below a threshold.
-/

namespace OMA.S_arxiv_2605_12880.RibbonGeometry

variable {n : ℕ} {u w : Perm n} {i j : Fin n}

theorem northeast_of_bruhat (h : BruhatLE u w) (i : Fin n) :
    ∃ x, x ≤ i ∧ u i ≤ w x := by
  have hp : 0 < upperPrefixCount u i (u i) :=
    Finset.card_pos.mpr ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_univ _, le_rfl, le_rfl⟩⟩
  obtain ⟨x, hx⟩ := Finset.card_pos.mp (hp.trans_le (h i (u i)))
  exact ⟨x, (Finset.mem_filter.mp hx).2⟩

private theorem prefix_split (p : Perm n) {k l : Fin n}
    (hk : k.val + 1 = i.val) (hl : j.val + 1 = l.val) :
    upperPrefixCount p k l +
        (Finset.univ.filter fun x => x < i ∧ p x ≤ j).card =
      (Finset.univ.filter fun x => x < i).card := by
  have hk' : ∀ x : Fin n, x ≤ k ↔ x < i := by intro x; omega
  have hl' : ∀ x : Fin n, x < l ↔ x ≤ j := by intro x; omega
  have ht := Finset.card_filter_add_card_filter_not
    (s := Finset.univ.filter fun x => x < i) (fun x => l ≤ p x)
  simpa only [upperPrefixCount, Finset.filter_filter, not_le, hk', hl'] using ht

theorem southwest_of_bruhat (h : BruhatLE u w) (i : Fin n) :
    ∃ x, i ≤ x ∧ w x ≤ u i := by
  by_cases hi : i.val = 0
  · exact ⟨w.symm (u i), by omega, by simp⟩
  by_cases hj : (u i).val + 1 = n
  · exact ⟨i, le_rfl, by omega⟩
  let k : Fin n := ⟨i.val - 1, by omega⟩
  let l : Fin n := ⟨(u i).val + 1, by omega⟩
  have hk : k.val + 1 = i.val := by simp only [k]; omega
  have hl : (u i).val + 1 = l.val := rfl
  have hu := prefix_split u hk hl
  have hw := prefix_split w hk hl
  have hcount := h k l
  have hlt : (Finset.univ.filter fun x => x < i ∧ u x ≤ u i).card <
      (Finset.univ.filter fun x => u x ≤ u i).card := by
    refine Finset.card_lt_card ⟨fun x hx => ?_, fun hsub => ?_⟩
    · exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, (Finset.mem_filter.mp hx).2.2⟩
    · have hmem := hsub (Finset.mem_filter.mpr ⟨Finset.mem_univ i, le_rfl⟩)
      exact lt_irrefl i (Finset.mem_filter.mp hmem).2.1
  have htotal (p : Perm n) :
      (Finset.univ.filter fun x => p x ≤ u i).card =
        (Finset.univ.filter fun x => x ≤ u i).card :=
    Finset.card_equiv p (by simp)
  by_contra! hnone
  have heq : (Finset.univ.filter fun x => x < i ∧ w x ≤ u i) =
      (Finset.univ.filter fun x => w x ≤ u i) := by
    ext x
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
    exact ⟨And.right, fun hx => ⟨lt_of_not_ge (fun hix => (hnone x hix).not_ge hx), hx⟩⟩
  rw [heq, htotal] at hw
  rw [htotal] at hlt
  omega

end OMA.S_arxiv_2605_12880.RibbonGeometry

/-!
Feasibility is a lower ideal for exactly the upper-prefix order in the statement.
The expanded result allows any two monotone selections of the original labels
provided their counts balance across gaps. The original matrix needs no extra
hypothesis, including in the case of several disconnected runs.
-/

namespace OMA.S_arxiv_2605_12880.RibbonGeometry

variable {n m : ℕ} {box : ℤ → Cell} {outer inner : YoungDiagram}
  {copies lower upper : Fin n → ℤ} {rows cols : Fin m → Fin n}

def Feasible (lower upper : Fin n → ℤ) (w : Perm n) : Prop :=
  ∀ i, lower (w i) ≤ upper i

/-- At each unoccupied content, the two selected lists have equal numbers
of positions on the earlier side of that gap. -/
def Balanced (lower upper : Fin n → ℤ) (rows cols : Fin m → Fin n) : Prop :=
  ∀ c, (¬ ∃ j, Active lower upper j c) →
    (Finset.univ.filter fun i => upper (rows i) ≤ c).card =
      (Finset.univ.filter fun j => lower (cols j) ≤ c).card

theorem balanced_same (hlen : ∀ i, lower i < upper i) (f : Fin m → Fin n) :
    Balanced lower upper f f := by
  intro c hc
  congr 1
  ext i
  simp only [Finset.mem_filter, Finset.mem_univ, true_and]
  exact ⟨fun h => (hlen (f i)).le.trans h,
    fun h => le_of_not_gt (fun h' => hc ⟨f i, h, h'⟩)⟩

/-- Across each gap a feasible assignment matches the two earlier sets exactly. -/
theorem feasible_gap_iff (hb : Balanced lower upper rows cols)
    {w : Perm m} (hw : Feasible (lower ∘ cols) (upper ∘ rows) w)
    {c : ℤ} (hc : ¬ ∃ j, Active lower upper j c) (x : Fin m) :
    upper (rows x) ≤ c ↔ lower (cols (w x)) ≤ c := by
  let R := Finset.univ.filter fun i => upper (rows i) ≤ c
  let C := Finset.univ.filter fun j => lower (cols j) ≤ c
  have he : R.image w = C := by
    refine Finset.eq_of_subset_of_card_le ?_ ?_
    · intro j hj
      obtain ⟨i, hi, rfl⟩ := Finset.mem_image.mp hj
      exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, (hw i).trans (Finset.mem_filter.mp hi).2⟩
    · rw [Finset.card_image_of_injective R w.injective]
      exact (hb c hc).ge
  constructor
  · exact fun h => (hw x).trans h
  · intro h
    have hm : w x ∈ R.image w := he.symm ▸ (show w x ∈ C from
      Finset.mem_filter.mpr ⟨Finset.mem_univ _, h⟩)
    obtain ⟨y, hy, heq⟩ := Finset.mem_image.mp hm
    obtain rfl := w.injective heq
    exact (Finset.mem_filter.mp hy).2

/-- Every content of each nonempty assigned interval occurs in the diagram. -/
theorem feasible_covered (hb : Balanced lower upper rows cols)
    {w : Perm m} (hw : Feasible (lower ∘ cols) (upper ∘ rows) w) (x : Fin m) :
    Covered lower upper (lower (cols (w x))) (upper (rows x) - 1) := by
  intro c ha hb'
  by_contra hc
  have := (feasible_gap_iff hb hw hc x).mpr ha
  omega

/-- Nested assignments inherit feasibility. The case of an empty outer
assignment uses the two adjacent occupied endpoint contents. -/
theorem nested_feasible (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {x y i j : Fin n} (hxy : lower y ≤ upper x)
    (hcov : Covered lower upper (lower y) (upper x - 1))
    (hi : Between x i y) (hj : Between i j y) : lower j ≤ upper i := by
  have hx : Active lower upper x (upper x - 1) := by
    have := (hd.2.2 x).1
    unfold Active
    omega
  have hy : Active lower upper y (lower y) := ⟨le_rfl, (hd.2.2 y).1⟩
  rcases hxy.eq_or_lt with he | hlt
  · have hcov' : Covered lower upper (upper x - 1) (lower y) := by
      intro c hc hc'
      rcases (show c = upper x - 1 ∨ c = lower y by omega) with rfl | rfl
      · exact ⟨x, hx⟩
      · exact ⟨y, hy⟩
    obtain ⟨a, ha, ha', hai⟩ := active_between_span hr hd (by omega) hcov' hx hy hi
    obtain ⟨b, _, hb, hbj⟩ := active_between_span hr hd ha'
      (hcov'.restrict ha le_rfl) hai hy hj
    unfold Active at hai hbj
    omega
  · obtain ⟨a, ha, ha', hai⟩ := active_between_span hr hd (by omega) hcov hy hx hi.symm
    obtain ⟨b, _, hb, hbj⟩ := active_between_span hr hd ha
      (hcov.restrict le_rfl (by omega)) hy hai hj.symm
    unfold Active at hai hbj
    omega

/-- Arbitrary ordered repetitions or deletions, with equal counts across
gaps. This deals with the original label order in every run simultaneously. -/
theorem feasible_lower_ideal_lists (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    (hrm : Monotone rows) (hcm : Monotone cols) (hb : Balanced lower upper rows cols)
    {u w : Perm m} (huw : BruhatLE u w)
    (hw : Feasible (lower ∘ cols) (upper ∘ rows) w) :
    Feasible (lower ∘ cols) (upper ∘ rows) u := by
  intro i
  rcases le_total (rows i) (cols (u i)) with hmid | hmid
  · obtain ⟨x, hx, hx'⟩ := northeast_of_bruhat huw i
    exact nested_feasible hr hd (hw x) (feasible_covered hb hw x)
      (Or.inl ⟨hrm hx, hmid.trans (hcm hx')⟩) (Or.inl ⟨hmid, hcm hx'⟩)
  · obtain ⟨x, hx, hx'⟩ := southwest_of_bruhat huw i
    exact nested_feasible hr hd (hw x) (feasible_covered hb hw x)
      (Or.inr ⟨(hcm hx').trans hmid, hrm hx⟩) (Or.inr ⟨hcm hx', hmid⟩)

theorem feasible_lower_ideal (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {u w : Perm n} (huw : BruhatLE u w) (hw : Feasible lower upper w) :
    Feasible lower upper u :=
  feasible_lower_ideal_lists hr hd monotone_id monotone_id
    (balanced_same (fun i => (hd.2.2 i).1) id) huw hw

/-- The product attached to any infeasible permutation vanishes for every alphabet. -/
theorem ribbon_product_zero {w : Perm n} (hw : ¬ Feasible lower upper w)
    (box : ℤ → Cell) (alphabetSize : ℕ) :
    (∏ i : Fin n, ribbonEntry box (lower (w i)) (upper i) alphabetSize) = 0 := by
  unfold Feasible at hw
  push Not at hw
  obtain ⟨i, hi⟩ := hw
  exact Finset.prod_eq_zero (Finset.mem_univ i) (by simp [ribbonEntry, hi])

end OMA.S_arxiv_2605_12880.RibbonGeometry

/-! Maximal runs, their label intervals, their central paths and their permutation blocks. -/

namespace OMA.S_arxiv_2605_12880.RibbonGeometry

variable {n m : ℕ} {box : ℤ → Cell} {outer inner : YoungDiagram}
  {copies lower upper : Fin n → ℤ} {rows cols : Fin m → Fin n} {a b : ℤ}

/-- The inclusive endpoints of a maximal occupied interval. -/
structure Run (lower upper : Fin n → ℤ) (a b : ℤ) : Prop where
  le : a ≤ b
  covered : Covered lower upper a b
  leftGap : ¬ ∃ i, Active lower upper i (a - 1)
  rightGap : ¬ ∃ i, Active lower upper i (b + 1)

def InRun (lower upper : Fin n → ℤ) (a b : ℤ) (i : Fin n) : Prop :=
  a ≤ lower i ∧ upper i ≤ b + 1

theorem Run.of_active (h : Run lower upper a b)
    {i : Fin n} {c : ℤ} (hi : Active lower upper i c)
    (ha : a ≤ c) (hb : c ≤ b) : InRun lower upper a b i := by
  unfold Active at hi
  constructor
  · by_contra hn
    exact h.leftGap ⟨i, by unfold Active; omega⟩
  · by_contra hn
    exact h.rightGap ⟨i, by unfold Active; omega⟩

/-- Each endpoint of a run has exactly one active label. -/
theorem Run.endpoints (h : Run lower upper a b) (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper) :
    (∃! i, Active lower upper i a) ∧ (∃! j, Active lower upper j b) := by
  obtain ⟨i, hi⟩ := h.covered a le_rfl h.le
  obtain ⟨j, hj⟩ := h.covered b h.le le_rfl
  constructor
  · refine ⟨i, hi, fun k hk => lower_injective hr hd ?_⟩
    exact ((h.of_active hk le_rfl h.le).1.antisymm hk.1).symm.trans
      ((h.of_active hi le_rfl h.le).1.antisymm hi.1)
  · refine ⟨j, hj, fun k hk => upper_injective hr hd ?_⟩
    have hu := (h.of_active hk h.le le_rfl).2
    have hu' := (h.of_active hj h.le le_rfl).2
    unfold Active at hk hj
    omega

/-- A run consists of consecutive integer labels. -/
theorem Run.labels (h : Run lower upper a b) (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {i j : Fin n} (hi : InRun lower upper a b i) (hj : InRun lower upper a b j)
    {k : ℤ} (hik : copies i ≤ k) (hkj : k ≤ copies j) :
    ∃ t, copies t = k ∧ InRun lower upper a b t := by
  have hai : Active lower upper i (lower i) := ⟨le_rfl, (hd.2.2 i).1⟩
  have haj : Active lower upper j (lower j) := ⟨le_rfl, (hd.2.2 j).1⟩
  have hbi : lower i ≤ b := by have := hai.2; have := hi.2; omega
  have hbj : lower j ≤ b := by have := haj.2; have := hj.2; omega
  rcases le_total (lower i) (lower j) with ht | ht
  · obtain ⟨t, c, he, hc, hc', hm⟩ := label_between_span hr hd ht
      (h.covered.restrict hi.1 hbj) hai haj (Or.inl ⟨hik, hkj⟩)
    exact ⟨t, he, h.of_active hm (hi.1.trans hc) (hc'.trans hbj)⟩
  · obtain ⟨t, c, he, hc, hc', hm⟩ := label_between_span hr hd ht
      (h.covered.restrict hj.1 hbi) haj hai (Or.inr ⟨hik, hkj⟩)
    exact ⟨t, he, h.of_active hm (hj.1.trans hc) (hc'.trans hbi)⟩

theorem Run.indices (h : Run lower upper a b) (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {i j k : Fin n} (hi : InRun lower upper a b i) (hj : InRun lower upper a b j)
    (hik : i ≤ k) (hkj : k ≤ j) : InRun lower upper a b k := by
  obtain ⟨t, he, ht⟩ := h.labels hr hd hi hj (hd.1.monotone hik) (hd.1.monotone hkj)
  exact hd.1.injective he ▸ ht

/-- For every maximal run the central endpoints exist. The suffix and prefix
conditions in Middle apply to all its members by minimality and maximality. -/
theorem Run.middle_exists (h : Run lower upper a b) (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper) :
    ∃ x y, InRun lower upper a b x ∧ InRun lower upper a b y ∧
      (∀ i, InRun lower upper a b i → upper x ≤ upper i ∧ lower i ≤ lower y) ∧
      ((lower y < upper x ∧ ∀ i, InRun lower upper a b i → Active lower upper i (lower y)) ∨
       (upper x ≤ lower y ∧ ∃ s, Middle box lower upper (upper x) (lower y) s)) := by
  classical
  let S := Finset.univ.filter (InRun lower upper a b)
  have hm (i : Fin n) : i ∈ S ↔ InRun lower upper a b i := by simp [S]
  obtain ⟨k, hk⟩ := h.covered a le_rfl h.le
  have hn : S.Nonempty := ⟨k, (hm k).mpr (h.of_active hk le_rfl h.le)⟩
  obtain ⟨x, hx, hx'⟩ := S.exists_min_image upper hn
  obtain ⟨y, hy, hy'⟩ := S.exists_max_image lower hn
  have he (i : Fin n) (hi : InRun lower upper a b i) :
      upper x ≤ upper i ∧ lower i ≤ lower y :=
    ⟨hx' i ((hm i).mpr hi), hy' i ((hm i).mpr hi)⟩
  rw [hm] at hx hy
  refine ⟨x, y, hx, hy, he, ?_⟩
  rcases lt_or_ge (lower y) (upper x) with hlt | hle
  · exact Or.inl ⟨hlt, fun i hi => ⟨(he i hi).2, hlt.trans_le (he i hi).1⟩⟩
  · obtain ⟨s, hs⟩ := step_exists hr (upper x)
    have hlenx := (hd.2.2 x).1
    have hleny := (hd.2.2 y).1
    unfold InRun at hx hy
    exact Or.inr ⟨hle, s, middle hr hd hs hle (h.covered.restrict (by omega) (by omega))⟩

/-- A feasible matching with balanced counts stays within its run blocks. -/
theorem Run.preserves_lists (h : Run lower upper a b)
    (hlen : ∀ i, lower i < upper i) (hb : Balanced lower upper rows cols)
    {w : Perm m} (hw : Feasible (lower ∘ cols) (upper ∘ rows) w) (x : Fin m) :
    InRun lower upper a b (rows x) ↔ InRun lower upper a b (cols (w x)) := by
  have ha := feasible_gap_iff hb hw h.leftGap x
  have hb' := feasible_gap_iff hb hw h.rightGap x
  have ha' : upper (rows x) ≤ a - 1 ↔ lower (rows x) ≤ a - 1 :=
    ⟨fun hle => (hlen (rows x)).le.trans hle,
     fun hle => le_of_not_gt (fun hgt => h.leftGap ⟨_, hle, hgt⟩)⟩
  have hb'' : upper (cols (w x)) ≤ b + 1 ↔ lower (cols (w x)) ≤ b + 1 :=
    ⟨fun hle => (hlen (cols (w x))).le.trans hle,
     fun hle => le_of_not_gt (fun hgt => h.rightGap ⟨_, hle, hgt⟩)⟩
  unfold InRun
  omega

theorem Run.preserves (h : Run lower upper a b)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {w : Perm n} (hw : Feasible lower upper w) (x : Fin n) :
    InRun lower upper a b x ↔ InRun lower upper a b (w x) :=
  h.preserves_lists (fun i => (hd.2.2 i).1) (balanced_same (fun i => (hd.2.2 i).1) id) hw x

end OMA.S_arxiv_2605_12880.RibbonGeometry

/-!
The longest permutation reverses the upper-prefix order. For an infeasible
index all summands of the immanant vanish, either by that order and the
support clause of the KL family, or by a zero matrix entry.
-/

namespace OMA.S_arxiv_2605_12880.RibbonGeometry

variable {n m : ℕ} {box : ℤ → Cell} {outer inner : YoungDiagram}
  {copies lower upper : Fin n → ℤ} {rows cols : Fin m → Fin n}

theorem upperPrefixCount_rev_split (w : Perm n) (i : Fin n)
    {j k : Fin n} (hk : k.val + 1 = j.val) :
    upperPrefixCount w i j + upperPrefixCount (Fin.revPerm * w) i k.rev =
      (Finset.univ.filter fun x => x ≤ i).card := by
  have he : ∀ x : Fin n, x < j ↔ x ≤ k := by intro x; omega
  have ht := Finset.card_filter_add_card_filter_not
    (s := Finset.univ.filter fun x => x ≤ i) (fun x => j ≤ w x)
  simpa only [upperPrefixCount, Finset.filter_filter, not_le, he,
    Equiv.Perm.mul_apply, Fin.revPerm_apply, Fin.rev_le_rev] using ht

theorem bruhat_of_left_rev {u v : Perm n}
    (h : BruhatLE (Fin.revPerm * v) (Fin.revPerm * u)) : BruhatLE u v := by
  intro i j
  by_cases hj : j.val = 0
  · have he : ∀ x : Fin n, j ≤ x := by intro x; omega
    simp [upperPrefixCount, he]
  let k : Fin n := ⟨j.val - 1, by omega⟩
  have hk : k.val + 1 = j.val := by simp only [k]; omega
  have hu := upperPrefixCount_rev_split u i hk
  have hv := upperPrefixCount_rev_split v i hk
  have h' := h i k.rev
  omega

theorem bruhat_left_rev_iff {u v : Perm n} :
    BruhatLE (Fin.revPerm * v) (Fin.revPerm * u) ↔ BruhatLE u v := by
  refine ⟨bruhat_of_left_rev, fun h => bruhat_of_left_rev ?_⟩
  have he (w : Perm n) : Fin.revPerm * (Fin.revPerm * w) = w := by
    ext x
    simp [Equiv.Perm.mul_apply]
  rwa [he, he]

theorem immanant_zero_of_lower_ideal {R K : PolynomialFamily n} (hK : KLPolynomials R K)
    (hdown : ∀ {u w : Perm n}, BruhatLE u w → Feasible lower upper w → Feasible lower upper u)
    {v : Perm n} (hv : ¬ Feasible lower upper v) (box : ℤ → Cell) (alphabetSize : ℕ) :
    immanant K v (fun i j => ribbonEntry box (lower j) (upper i) alphabetSize) = 0 := by
  unfold immanant
  refine Finset.sum_eq_zero fun w _ => ?_
  by_cases hw : Feasible lower upper w
  · have hnot : ¬ BruhatLE (Fin.revPerm * w) (Fin.revPerm * v) :=
      fun h => hv (hdown (bruhat_of_left_rev h) hw)
    simp [hK.2.1 _ _ hnot]
  · exact mul_eq_zero_of_right _ (ribbon_product_zero hw box alphabetSize)

/-- Vanishing for the original decomposition, with no restriction on the runs.
Only the KL support clause is needed from the two polynomial families. -/
theorem immanant_zero_of_infeasible {R K : PolynomialFamily n} (hK : KLPolynomials R K)
    (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {v : Perm n} (hv : ¬ Feasible lower upper v) (alphabetSize : ℕ) :
    immanant K v (fun i j => ribbonEntry box (lower j) (upper i) alphabetSize) = 0 :=
  immanant_zero_of_lower_ideal hK (feasible_lower_ideal hr hd) hv box alphabetSize

/-- The expanded version with balanced independent selections of rows and columns. -/
theorem immanant_zero_of_infeasible_lists {R K : PolynomialFamily m} (hK : KLPolynomials R K)
    (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    (hrm : Monotone rows) (hcm : Monotone cols) (hb : Balanced lower upper rows cols)
    {v : Perm m} (hv : ¬ Feasible (lower ∘ cols) (upper ∘ rows) v) (alphabetSize : ℕ) :
    immanant K v (fun i j => ribbonEntry box (lower (cols j)) (upper (rows i)) alphabetSize) = 0 :=
  immanant_zero_of_lower_ideal hK (feasible_lower_ideal_lists hr hd hrm hcm hb) hv box alphabetSize

/-- The zero coefficient family works for all finite alphabets simultaneously. -/
theorem schurPositive_of_infeasible {R K : PolynomialFamily n} (hK : KLPolynomials R K)
    (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {v : Perm n} (hv : ¬ Feasible lower upper v) :
    SchurPositive (fun alphabetSize =>
      immanant K v (fun i j => ribbonEntry box (lower j) (upper i) alphabetSize)) := by
  refine ⟨0, fun alphabetSize => ?_⟩
  exact (immanant_zero_of_infeasible hK hr hd hv alphabetSize).trans (by simp)

end OMA.S_arxiv_2605_12880.RibbonGeometry

/-! Equivalence of the run and gap formulations of equal counts. -/

namespace OMA.S_arxiv_2605_12880.RibbonGeometry

variable {n m : ℕ} {box : ℤ → Cell} {outer inner : YoungDiagram}
  {copies lower upper : Fin n → ℤ} {rows cols : Fin m → Fin n}

theorem run_exists
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    (i : Fin n) : ∃ a b, Run lower upper a b ∧ InRun lower upper a b i := by
  classical
  let c := lower i
  have hi : Active lower upper i c := ⟨le_rfl, (hd.2.2 i).1⟩
  let S := (diagramCells outer \ diagramCells inner).image content
  have hm : c ∈ S := (content_occupied_iff hd _).mp ⟨i, hi⟩
  have hcov : Covered lower upper c c := by
    intro t ht ht'
    exact ht.antisymm ht' ▸ (show ∃ j, Active lower upper j c from ⟨i, hi⟩)
  let L := S.filter fun x => x ≤ c ∧ Covered lower upper x c
  let R := S.filter fun y => c ≤ y ∧ Covered lower upper c y
  have hl : c ∈ L := Finset.mem_filter.mpr ⟨hm, le_rfl, hcov⟩
  have hr : c ∈ R := Finset.mem_filter.mpr ⟨hm, le_rfl, hcov⟩
  obtain ⟨a, ha, ha'⟩ := L.exists_min_image id ⟨c, hl⟩
  obtain ⟨b, hb, hb'⟩ := R.exists_max_image id ⟨c, hr⟩
  obtain ⟨_, hac, hleft⟩ := Finset.mem_filter.mp ha
  obtain ⟨_, hcb, hright⟩ := Finset.mem_filter.mp hb
  have hrun : Run lower upper a b := by
    refine ⟨hac.trans hcb, ?_, ?_, ?_⟩
    · intro t hta htb
      rcases le_total t c with ht | ht
      · exact hleft t hta ht
      · exact hright t ht htb
    · intro hx
      have hmem : a - 1 ∈ L := by
        refine Finset.mem_filter.mpr ⟨(content_occupied_iff hd _).mp hx, by omega, ?_⟩
        intro t ht ht'
        rcases ht.eq_or_lt with rfl | hlt
        · exact hx
        · exact hleft t (by omega) ht'
      have hle : a ≤ a - 1 := ha' _ hmem
      omega
    · intro hx
      have hmem : b + 1 ∈ R := by
        refine Finset.mem_filter.mpr ⟨(content_occupied_iff hd _).mp hx, by omega, ?_⟩
        intro t ht ht'
        rcases ht'.eq_or_lt with rfl | hlt
        · exact hx
        · exact hright t ht (by omega)
      have hle : b + 1 ≤ b := hb' _ hmem
      omega
  exact ⟨a, b, hrun, hrun.of_active hi hac hcb⟩

theorem Run.unique {a b d e c : ℤ} (h : Run lower upper a b) (h' : Run lower upper d e)
    (hac : a ≤ c) (hcb : c ≤ b) (hdc : d ≤ c) (hce : c ≤ e) : (a, b) = (d, e) := by
  have h₁ : a ≤ d := by
    by_contra hn
    exact h.leftGap (h'.covered _ (by omega) (by omega))
  have h₂ : d ≤ a := by
    by_contra hn
    exact h'.leftGap (h.covered _ (by omega) (by omega))
  have h₃ : b ≤ e := by
    by_contra hn
    exact h'.rightGap (h.covered _ (by omega) (by omega))
  have h₄ : e ≤ b := by
    by_contra hn
    exact h.rightGap (h'.covered _ (by omega) (by omega))
  exact Prod.ext (h₁.antisymm h₂) (h₃.antisymm h₄)

/-- The hypothesis on multiplicities as stated for each maximal run. -/
def RunBalanced (lower upper : Fin n → ℤ) (rows cols : Fin m → Fin n) : Prop := by
  classical
  exact ∀ a b, Run lower upper a b →
    (Finset.univ.filter fun i => InRun lower upper a b (rows i)).card =
      (Finset.univ.filter fun i => InRun lower upper a b (cols i)).card

theorem RunBalanced.balanced
    (h : RunBalanced lower upper rows cols)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper) :
    Balanced lower upper rows cols := by
  classical
  choose a b hr hm using run_exists hd
  let f (i : Fin n) := (a i, b i)
  have he (i j : Fin n) : f i = f j ↔ InRun lower upper (a j) (b j) i := by
    constructor
    · intro hij
      have hi := hm i
      obtain ⟨ha, hb⟩ := Prod.mk.inj hij
      rwa [ha, hb] at hi
    · intro hi
      have hi' := hm i
      have hlen := (hd.2.2 i).1
      unfold InRun at hi hi'
      exact (hr i).unique (hr j) hi'.1 (by omega) hi.1 (by omega)
  intro c hc
  let T := (Finset.univ.image f).filter fun z => z.2 < c
  have hcut (i : Fin n) : (f i ∈ T ↔ upper i ≤ c) ∧ (f i ∈ T ↔ lower i ≤ c) := by
    have hmem : f i ∈ T ↔ b i < c :=
      ⟨fun h' => (Finset.mem_filter.mp h').2,
       fun h' => Finset.mem_filter.mpr ⟨Finset.mem_image_of_mem f (Finset.mem_univ _), h'⟩⟩
    have hside : ¬ (a i ≤ c ∧ c ≤ b i) := fun h' => hc ((hr i).covered _ h'.1 h'.2)
    have hi := hm i
    have hlen := (hd.2.2 i).1
    unfold InRun at hi
    rw [hmem]
    omega
  have hrow : (Finset.univ.filter fun i => upper (rows i) ≤ c) =
      (Finset.univ.filter fun i => f (rows i) ∈ T) := by
    ext i
    simp only [Finset.mem_filter, (hcut (rows i)).1]
  have hcol : (Finset.univ.filter fun i => lower (cols i) ≤ c) =
      (Finset.univ.filter fun i => f (cols i) ∈ T) := by
    ext i
    simp only [Finset.mem_filter, (hcut (cols i)).2]
  rw [hrow, hcol, ← Finset.sum_card_fiberwise_eq_card_filter _ T (fun i => f (rows i)),
    ← Finset.sum_card_fiberwise_eq_card_filter _ T (fun i => f (cols i))]
  refine Finset.sum_congr rfl fun z hz => ?_
  obtain ⟨j, _, rfl⟩ := Finset.mem_image.mp (Finset.mem_filter.mp hz).1
  simpa only [he] using h (a j) (b j) (hr j)

private theorem cut_difference (g : Fin m → ℤ) {a b : ℤ} (hab : a ≤ b) :
    (Finset.univ.filter fun i => g i ≤ a - 1).card +
      (Finset.univ.filter fun i => a ≤ g i ∧ g i ≤ b + 1).card =
      (Finset.univ.filter fun i => g i ≤ b + 1).card := by
  have ht := Finset.card_filter_add_card_filter_not
    (s := Finset.univ.filter fun i => g i ≤ b + 1) (fun i => g i ≤ a - 1)
  have he (i : Fin m) : g i ≤ b + 1 ∧ g i ≤ a - 1 ↔ g i ≤ a - 1 := by omega
  have he' (i : Fin m) : g i ≤ b + 1 ∧ ¬ g i ≤ a - 1 ↔ a ≤ g i ∧ g i ≤ b + 1 := by omega
  simpa only [Finset.filter_filter, he, he'] using ht

theorem Balanced.runBalanced (h : Balanced lower upper rows cols)
    (hlen : ∀ i, lower i < upper i) : RunBalanced lower upper rows cols := by
  classical
  intro a b hr
  have hrow (i : Fin n) : a ≤ upper i ∧ upper i ≤ b + 1 ↔ InRun lower upper a b i := by
    have := hlen i
    have hn : ¬ (lower i ≤ a - 1 ∧ a - 1 < upper i) := fun h' => hr.leftGap ⟨i, h'⟩
    unfold InRun
    omega
  have hcol (i : Fin n) : a ≤ lower i ∧ lower i ≤ b + 1 ↔ InRun lower upper a b i := by
    have := hlen i
    have hn : ¬ (lower i ≤ b + 1 ∧ b + 1 < upper i) := fun h' => hr.rightGap ⟨i, h'⟩
    unfold InRun
    omega
  have h₁ := cut_difference (fun i => upper (rows i)) hr.le
  have h₂ := cut_difference (fun i => lower (cols i)) hr.le
  simp only [hrow, h _ hr.leftGap, h _ hr.rightGap] at h₁
  simp only [hcol] at h₂
  exact Nat.add_left_cancel (h₁.trans h₂.symm)

theorem feasible_lower_ideal_runs (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    (hrm : Monotone rows) (hcm : Monotone cols) (hb : RunBalanced lower upper rows cols)
    {u w : Perm m} (huw : BruhatLE u w)
    (hw : Feasible (lower ∘ cols) (upper ∘ rows) w) :
    Feasible (lower ∘ cols) (upper ∘ rows) u :=
  feasible_lower_ideal_lists hr hd hrm hcm (hb.balanced hd) huw hw

theorem schurPositive_of_infeasible_runs {R K : PolynomialFamily m} (hK : KLPolynomials R K)
    (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    (hrm : Monotone rows) (hcm : Monotone cols) (hb : RunBalanced lower upper rows cols)
    {v : Perm m} (hv : ¬ Feasible (lower ∘ cols) (upper ∘ rows) v) :
    SchurPositive (fun alphabetSize =>
      immanant K v (fun i j => ribbonEntry box (lower (cols j)) (upper (rows i)) alphabetSize)) := by
  refine ⟨0, fun alphabetSize => ?_⟩
  exact (immanant_zero_of_infeasible_lists hK hr hd hrm hcm (hb.balanced hd) hv alphabetSize).trans
    (by simp)

end OMA.S_arxiv_2605_12880.RibbonGeometry

/-! The identity matching and the dimensions of feasible interval sums. -/

namespace OMA.S_arxiv_2605_12880.RibbonGeometry

variable {n m : ℕ} {box : ℤ → Cell} {outer inner : YoungDiagram}
  {copies lower upper : Fin n → ℤ} {rows cols : Fin m → Fin n}

theorem bruhat_one (w : Perm n) : BruhatLE 1 w := by
  intro i j
  by_cases hij : i < j
  · have hzero : (Finset.univ.filter fun k : Fin n => k ≤ i ∧ j ≤ (1 : Perm n) k) = ∅ := by
      apply Finset.filter_eq_empty_iff.mpr
      intro k _ h
      have hjk : j ≤ k := h.2
      exact hij.not_ge (hjk.trans h.1)
    unfold upperPrefixCount
    rw [hzero, Finset.card_empty]
    exact Nat.zero_le _
  have hs (p : Perm n) :
      upperPrefixCount p i j + (Finset.univ.filter fun k => k ≤ i ∧ p k < j).card =
        (Finset.univ.filter fun k => k ≤ i).card := by
    simpa only [upperPrefixCount, Finset.filter_filter, not_le] using
      Finset.card_filter_add_card_filter_not
        (s := Finset.univ.filter fun k => k ≤ i) (fun k => j ≤ p k)
  have he : (Finset.univ.filter fun k : Fin n => k ≤ i ∧ (1 : Perm n) k < j) =
      (Finset.univ.filter fun k => k < j) := by
    exact Finset.filter_congr fun k _ => ⟨And.right, fun h => ⟨h.le.trans (le_of_not_gt hij), h⟩⟩
  have htotal : (Finset.univ.filter fun k => w k < j).card =
      (Finset.univ.filter fun k => k < j).card := Finset.card_equiv w (by simp)
  have hle : (Finset.univ.filter fun k => k ≤ i ∧ w k < j).card ≤
      (Finset.univ.filter fun k => w k < j).card := by
    apply Finset.card_le_card
    exact fun k hk => Finset.mem_filter.mpr
      ⟨Finset.mem_univ _, (Finset.mem_filter.mp hk).2.2⟩
  have h₁ := hs 1
  have h₂ := hs w
  rw [he] at h₁
  omega

theorem feasible_iff_identity (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    (hrm : Monotone rows) (hcm : Monotone cols) (hb : RunBalanced lower upper rows cols) :
    (∃ w, Feasible (lower ∘ cols) (upper ∘ rows) w) ↔
      Feasible (lower ∘ cols) (upper ∘ rows) 1 :=
  ⟨fun ⟨w, hw⟩ => feasible_lower_ideal_runs hr hd hrm hcm hb (bruhat_one w) hw,
    fun h => ⟨1, h⟩⟩

/-- Count summands [lower (w i), upper i) containing c. -/
def dimensionAt (lower upper : Fin n → ℤ) (w : Perm n) (c : ℤ) : ℕ :=
  (Finset.univ.filter fun i => lower (w i) ≤ c ∧ c < upper i).card

/-- The equality before subtraction also proves that the difference in
the dimension formula never truncates. Empty summands are allowed. -/
theorem dimension_add_ends {w : Perm n} (hw : Feasible lower upper w) (c : ℤ) :
    dimensionAt lower upper w c + (Finset.univ.filter fun i => upper i ≤ c).card =
      (Finset.univ.filter fun j => lower j ≤ c).card := by
  have h₁ := Finset.card_filter_add_card_filter_not
    (s := Finset.univ.filter fun i => lower (w i) ≤ c) (fun i => c < upper i)
  have he (i : Fin n) : lower (w i) ≤ c ∧ upper i ≤ c ↔ upper i ≤ c :=
    ⟨And.right, fun h => ⟨(hw i).trans h, h⟩⟩
  simp only [Finset.filter_filter, not_lt, he] at h₁
  exact h₁.trans (Finset.card_equiv w (by simp))

theorem dimension_formula {w : Perm n} (hw : Feasible lower upper w) (c : ℤ) :
    dimensionAt lower upper w c = (Finset.univ.filter fun j => lower j ≤ c).card -
      (Finset.univ.filter fun i => upper i ≤ c).card := by
  have := dimension_add_ends hw c
  omega

theorem dimensions_equal {u w : Perm n} (hu : Feasible lower upper u)
    (hw : Feasible lower upper w) : dimensionAt lower upper u = dimensionAt lower upper w :=
  funext fun c => (dimension_formula hu c).trans (dimension_formula hw c).symm

end OMA.S_arxiv_2605_12880.RibbonGeometry

/-! Sorting the outer endpoints while keeping all central incidences fixed. -/

namespace OMA.S_arxiv_2605_12880.RibbonGeometry

variable {n m : ℕ} {box : ℤ → Cell} {outer inner : YoungDiagram}
  {copies lower upper : Fin n → ℤ} {s : Bool} {l r : ℤ} {p q : Perm n}

/-- Weakly decreasing in the chosen label order. -/
def Decreasing (s : Bool) (f : Fin n → ℤ) : Prop :=
  ∀ i j, Earlier s i j → f j ≤ f i

private theorem sort_direction (s : Bool) (f : Fin n → ℤ) :
    ∃ p : Perm n, Decreasing s (f ∘ p) := by
  cases s with
  | false => exact ⟨Tuple.sort f, fun _ _ h => Tuple.monotone_sort f h⟩
  | true =>
    refine ⟨Tuple.sort (fun i => -f i), fun i j h => ?_⟩
    exact neg_le_neg_iff.mp (Tuple.monotone_sort (fun i => -f i) (show i ≤ j from h))

private theorem fixed_truncation {f : Fin n → ℤ} {g : ℤ → ℤ}
    (hg : Monotone g) (ht : Decreasing s (g ∘ f)) (hp : Decreasing s (f ∘ p)) (i : Fin n) :
    g (f (p i)) = g (f i) := by
  have ht' : Decreasing s ((g ∘ f) ∘ p) := fun j k h => hg (hp j k h)
  have he : (g ∘ f) ∘ p = (g ∘ f) ∘ (1 : Perm n) := by
    cases s with
    | false =>
      apply Tuple.unique_monotone
      · exact fun _ _ h => ht' _ _ h
      · exact fun _ _ h => ht _ _ h
    | true =>
      apply Tuple.unique_antitone
      · exact fun _ _ h => ht' _ _ h
      · exact fun _ _ h => ht _ _ h
  exact congrFun he i

/-- p permutes start values among their original positions and q does
the same for ends. The truncation equalities say that only starts at or
before l and ends strictly after r can move. -/
structure SortedOutside (lower upper : Fin n → ℤ) (l r : ℤ) (s : Bool)
    (p q : Perm n) : Prop where
  start_order : Decreasing s (lower ∘ p)
  end_order : Decreasing s (upper ∘ q)
  starts : ∀ i, max (lower (p i)) l = max (lower i) l
  ends : ∀ i, min (upper (q i)) (r + 1) = min (upper i) (r + 1)
  starts_before : ∀ i, lower i ≤ r
  ends_after : ∀ i, l < upper i

theorem single_run_sort (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    {x y : Fin n} (hfirst : ∀ i, upper x ≤ upper i) (hlast : ∀ i, lower i ≤ lower y)
    (hc : Covered lower upper (upper x - 1) (lower y)) :
    ∃ s p q, SortedOutside lower upper (min (upper x - 1) (lower y)) (lower y) s p q := by
  let L := min (upper x - 1) (lower y)
  let R := lower y
  have hclip : ∃ t, Decreasing t ((fun z => max z L) ∘ lower) ∧
      Decreasing t ((fun z => min z (R + 1)) ∘ upper) := by
    rcases single_run_middle hr hd hfirst hlast hc with ⟨hlt, _⟩ | ⟨hle, t, hm, _⟩
    · refine ⟨true, ?_, ?_⟩
      · intro i j _
        have := hlast j
        simp only [Function.comp_apply, L]
        omega
      · intro i j _
        have := hfirst i
        simp only [Function.comp_apply, R]
        omega
    · refine ⟨t, ?_, ?_⟩
      · intro i j hij
        simp only [Function.comp_apply, L]
        by_contra hn
        have hji := hm.births j i (by omega) (hlast j) (by omega) (hfirst i)
        cases t <;> simp only [Earlier, StrictlyEarlier, Bool.false_eq_true, if_false, if_true] at hij hji
          <;> omega
      · intro i j hij
        simp only [Function.comp_apply, R]
        by_contra hn
        have hji := hm.deaths i j (hfirst i) (by omega) (by omega) (hlast j)
        cases t <;> simp only [Earlier, StrictlyEarlier, Bool.false_eq_true, if_false, if_true] at hij hji
          <;> omega
  obtain ⟨t, hs, he⟩ := hclip
  obtain ⟨p, hp⟩ := sort_direction t lower
  obtain ⟨q, hq⟩ := sort_direction t upper
  exact ⟨t, p, q, hp, hq,
    fixed_truncation (fun _ _ h => max_le_max h le_rfl) hs hp,
    fixed_truncation (fun _ _ h => min_le_min h le_rfl) he hq,
    hlast, fun i => by have := hfirst i; omega⟩

/-- Both feasibility and equality are preserved for every pair of original
positions. This can be used after arbitrary independent repetitions. -/
theorem SortedOutside.comparisons (h : SortedOutside lower upper l r s p q) (i j : Fin n) :
    (lower (p j) ≤ upper (q i) ↔ lower j ≤ upper i) ∧
      (lower (p j) = upper (q i) ↔ lower j = upper i) := by
  have hs := h.starts j
  have he := h.ends i
  have hs₁ := h.starts_before j
  have hs₂ := h.starts_before (p j)
  have he₁ := h.ends_after i
  have he₂ := h.ends_after (q i)
  omega

theorem SortedOutside.central (h : SortedOutside lower upper l r s p q)
    {c : ℤ} (hl : l ≤ c) (hr : c ≤ r) (i j : Fin n) :
    (lower (p j) ≤ c ∧ c < upper (q i)) ↔ lower j ≤ c ∧ c < upper i := by
  have hs := h.starts j
  have he := h.ends i
  omega

theorem SortedOutside.expanded_order (h : SortedOutside lower upper l r s p q)
    {rows cols : Fin m → Fin n} (hrm : Monotone rows) (hcm : Monotone cols) :
    Decreasing s (lower ∘ p ∘ cols) ∧ Decreasing s (upper ∘ q ∘ rows) := by
  have hm (f : Fin m → Fin n) (hf : Monotone f) (i j : Fin m) (hij : Earlier s i j) :
      Earlier s (f i) (f j) := by cases s <;> exact hf hij
  exact ⟨fun i j hij => h.start_order _ _ (hm cols hcm i j hij),
    fun i j hij => h.end_order _ _ (hm rows hrm i j hij)⟩

theorem SortedOutside.feasible_iff (h : SortedOutside lower upper l r s p q)
    (rows cols : Fin m → Fin n) (w : Perm m) :
    Feasible (lower ∘ p ∘ cols) (upper ∘ q ∘ rows) w ↔
      Feasible (lower ∘ cols) (upper ∘ rows) w :=
  forall_congr' fun i => (h.comparisons (rows i) (cols (w i))).1

theorem SortedOutside.central_dimension (h : SortedOutside lower upper l r s p q)
    (rows cols : Fin m → Fin n) (w : Perm m) {c : ℤ} (hl : l ≤ c) (hr : c ≤ r) :
    dimensionAt (lower ∘ p ∘ cols) (upper ∘ q ∘ rows) w c =
      dimensionAt (lower ∘ cols) (upper ∘ rows) w c :=
  congrArg Finset.card (Finset.filter_congr fun i _ => h.central hl hr (rows i) (cols (w i)))

end OMA.S_arxiv_2605_12880.RibbonGeometry

/-! The single-run sorting theorem with endpoints chosen from the diagram. -/

namespace OMA.S_arxiv_2605_12880.RibbonGeometry

variable {n : ℕ} {box : ℤ → Cell} {outer inner : YoungDiagram}
  {copies lower upper : Fin n → ℤ}

theorem Run.sort_all {a b : ℤ} (h : Run lower upper a b)
    (hr : InfiniteRibbon box)
    (hd : RibbonDecomposition box (diagramCells outer \ diagramCells inner) copies lower upper)
    (hall : ∀ i, InRun lower upper a b i) :
    ∃ x y s p q, (∀ i, upper x ≤ upper i ∧ lower i ≤ lower y) ∧
      SortedOutside lower upper (min (upper x - 1) (lower y)) (lower y) s p q := by
  obtain ⟨x, y, hx, hy, he, _⟩ := h.middle_exists hr hd
  have hh (i : Fin n) := he i (hall i)
  have hlenx := (hd.2.2 x).1
  have hleny := (hd.2.2 y).1
  unfold InRun at hx hy
  obtain ⟨s, p, q, hs⟩ := single_run_sort hr hd (fun i => (hh i).1) (fun i => (hh i).2)
    (h.covered.restrict (by omega) (by omega))
  exact ⟨x, y, s, p, q, hh, hs⟩

end OMA.S_arxiv_2605_12880.RibbonGeometry

/-! Audit all public theorems. -/

namespace OMA.S_arxiv_2605_12880.RibbonGeometry

#print axioms Covered.restrict
#print axioms Between.symm
#print axioms active_iff_mem
#print axioms skew_convex
#print axioms cellAt_near_le
#print axioms active_between_near
#print axioms active_between
#print axioms active_between_span
#print axioms cell_has_label
#print axioms content_occupied_iff
#print axioms label_between_near
#print axioms label_between_span
#print axioms step_exists
#print axioms birth_side
#print axioms death_side
#print axioms lower_injective
#print axioms upper_injective
#print axioms birth_before
#print axioms death_after
#print axioms death_birth_same
#print axioms middle
#print axioms single_run_middle
#print axioms northeast_of_bruhat
#print axioms southwest_of_bruhat
#print axioms balanced_same
#print axioms feasible_gap_iff
#print axioms feasible_covered
#print axioms nested_feasible
#print axioms feasible_lower_ideal_lists
#print axioms feasible_lower_ideal
#print axioms ribbon_product_zero
#print axioms Run.of_active
#print axioms Run.endpoints
#print axioms Run.labels
#print axioms Run.indices
#print axioms Run.middle_exists
#print axioms Run.preserves_lists
#print axioms Run.preserves
#print axioms upperPrefixCount_rev_split
#print axioms bruhat_of_left_rev
#print axioms bruhat_left_rev_iff
#print axioms immanant_zero_of_lower_ideal
#print axioms immanant_zero_of_infeasible
#print axioms immanant_zero_of_infeasible_lists
#print axioms schurPositive_of_infeasible
#print axioms run_exists
#print axioms Run.unique
#print axioms RunBalanced.balanced
#print axioms Balanced.runBalanced
#print axioms feasible_lower_ideal_runs
#print axioms schurPositive_of_infeasible_runs
#print axioms bruhat_one
#print axioms feasible_iff_identity
#print axioms dimension_add_ends
#print axioms dimension_formula
#print axioms dimensions_equal
#print axioms single_run_sort
#print axioms SortedOutside.comparisons
#print axioms SortedOutside.central
#print axioms SortedOutside.expanded_order
#print axioms SortedOutside.feasible_iff
#print axioms SortedOutside.central_dimension
#print axioms Run.sort_all

end OMA.S_arxiv_2605_12880.RibbonGeometry
