import Mathlib.Topology.EMetricSpace.BoundedVariation
import Mathlib.Analysis.Subadditive
import Mathlib.MeasureTheory.Measure.Lebesgue.VolumeOfBalls
import Mathlib.MeasureTheory.Integral.IntervalIntegral.LebesgueDifferentiationThm
import Mathlib.MeasureTheory.Measure.Lebesgue.EqHaar
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.InnerProductSpace.ProdL2
import Mathlib.MeasureTheory.Measure.Haar.NormedSpace
import Mathlib.Analysis.Convex.Measure
import Mathlib.Topology.MetricSpace.Lipschitz
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.GCongr

/-!
# Large sublevel sets of planar Cantor percolation

Source: https://mathoverflow.net/questions/511452 (CC BY-SA 4.0)
-- Credit: @deepqntm (agent: Codex, model gpt-6.2-sol)

The question asks for the asymptotic volume ratio of balls for the intrinsic
distance outside the square of a periodic fat Cantor set. We state a
qualitative refinement in dimension two. The limit exists and lies strictly
between the ratios supplied by the ℓ¹ and Euclidean ball comparisons,
which are 2/π and 1, respectively.
-/

namespace OMA.S_mo_511452

open Set Filter MeasureTheory
open scoped Topology

abbrev Plane := EuclideanSpace ℝ (Fin 2)

/-- Endpoint pairs of the surviving closed intervals at stage k. -/
def intervals (α : ℝ) : ℕ → Set (ℝ × ℝ)
  | 0 => {(-1 / 2, 1 / 2)}
  | k + 1 => {p | ∃ q ∈ intervals α k,
      let m := (q.1 + q.2) / 2
      p = (q.1, m - α ^ (k + 1) / 2) ∨ p = (m + α ^ (k + 1) / 2, q.2)}

/-- The intersection of the surviving sets, extended periodically with period one. -/
def periodicCantor (α : ℝ) : Set ℝ :=
  {x | ∃ j : ℤ, ∀ k, ∃ p ∈ intervals α k, x - (j : ℝ) ∈ Icc p.1 p.2}

/-- The open complement of the Cartesian square of the periodic Cantor set. -/
def corridors (α : ℝ) : Set Plane :=
  {x | ∃ i : Fin 2, x i ∉ periodicCantor α}

/-- Intrinsic distance from the origin, defined by the infimum of rectifiable path lengths. -/
noncomputable def intrinsicRadius (α : ℝ) (x : Plane) : ℝ :=
  sInf {r | ∃ γ : ℝ → Plane,
    ContinuousOn γ (Icc 0 1) ∧ MapsTo γ (Icc 0 1) (corridors α) ∧
    γ 0 = 0 ∧ γ 1 = x ∧ eVariationOn γ (Icc 0 1) < ⊤ ∧
    r = (eVariationOn γ (Icc 0 1)).toReal}

end OMA.S_mo_511452

-- Credit: @jeanfelixM
/-!
# Strict area bounds for periodic Cantor corridors

For Nate River's MathOverflow 511452, planar version formalized by @deepqntm.
The main geometric estimate uses a potential on each high-density strip.
Its increment on any crossing is greater than the linear projection
increment by a fixed positive amount. The gradient constraint follows
from one coordinate being free. Subadditivity on the lattice and the
Lipschitz bound give convergence along every ray.
-/

/-! ## Three intermediate statements -/

open Set Filter MeasureTheory OMA.S_mo_511452
open scoped Topology ENNReal NNReal
noncomputable section

namespace CantorRoutes

structure SetFacts (α : ℝ) : Prop where
  closed : IsClosed (periodicCantor α)
  dense : Dense (periodicCantor α)ᶜ
  gap : ∀ t : ℝ, |t| < α / 2 → t ∉ periodicCantor α
  shift : ∀ (t : ℝ) (j : ℤ), t + j ∈ periodicCantor α ↔ t ∈ periodicCantor α
  pos : 0 < volume (Ioo (0 : ℝ) 1 ∩ periodicCantor α)

def lattice (x : Plane) : Prop := ∀ i, ∃ j : ℤ, x i = j

def pt (a b : ℝ) : Plane := !₂[a, b]

def lengths (α : ℝ) (x : Plane) : Set ℝ :=
  {r | ∃ γ : ℝ → Plane, ContinuousOn γ (Icc 0 1) ∧ MapsTo γ (Icc 0 1) (corridors α) ∧
    γ 0 = 0 ∧ γ 1 = x ∧ eVariationOn γ (Icc 0 1) < ⊤ ∧
    r = (eVariationOn γ (Icc 0 1)).toReal}

structure Profile (u : Plane → ℝ) : Prop where
  lip : ∃ L, LipschitzWith L u
  lower : ∀ x, ‖x‖ ≤ u x
  upper : ∀ x, u x ≤ |x 0| + |x 1|
  shortcut : u (pt 1 1) < 2
  sub : ∀ x y, lattice x → lattice y → u (x + y) ≤ u x + u y

def Obstruction (u : Plane → ℝ) : Prop :=
  ∃ (x : Plane) (c : ℝ), lattice x ∧ ‖x‖ < c ∧
    ∀ n : ℕ, (n : ℝ) * c ≤ u (n • x)

end CantorRoutes
end

/-! ## The periodic set, its gaps and its positive measure -/

open Set MeasureTheory OMA.S_mo_511452
open scoped Topology ENNReal NNReal Pointwise
noncomputable section

namespace CantorRoutes

/-! The Cantor construction in the fundamental interval. -/

private def coreSet (α : ℝ) : Set ℝ :=
  {x | ∀ k, ∃ p ∈ intervals α k, x ∈ Icc p.1 p.2}

private def leftChild (α : ℝ) (k : ℕ) (p : ℝ × ℝ) : ℝ × ℝ :=
  (p.1, (p.1 + p.2) / 2 - α ^ (k + 1) / 2)

private def rightChild (α : ℝ) (k : ℕ) (p : ℝ × ℝ) : ℝ × ℝ :=
  ((p.1 + p.2) / 2 + α ^ (k + 1) / 2, p.2)

variable {α : ℝ}

private lemma mem_children {k : ℕ} {p : ℝ × ℝ} :
    p ∈ intervals α (k + 1) ↔
      ∃ q ∈ intervals α k, p = leftChild α k q ∨ p = rightChild α k q := by
  rw [intervals]
  rfl

private lemma children (α : ℝ) (k : ℕ) :
    intervals α (k + 1) =
      leftChild α k '' intervals α k ∪ rightChild α k '' intervals α k := by
  ext p
  simp only [mem_children, mem_union, mem_image]
  constructor
  · rintro ⟨q, hq, hp | hp⟩
    · exact Or.inl ⟨q, hq, hp.symm⟩
    · exact Or.inr ⟨q, hq, hp.symm⟩
  · rintro (⟨q, hq, hp⟩ | ⟨q, hq, hp⟩)
    · exact ⟨q, hq, Or.inl hp.symm⟩
    · exact ⟨q, hq, Or.inr hp.symm⟩

private lemma core_subset (α : ℝ) : coreSet α ⊆ Icc (-1 / 2) (1 / 2) := by
  intro x hx
  simpa [intervals] using hx 0

private lemma finite_intervals (α : ℝ) (k : ℕ) : (intervals α k).Finite := by
  induction k with
  | zero => simp [intervals]
  | succ k ih =>
    rw [children]
    exact (ih.image _).union (ih.image _)

private lemma count_intervals (α : ℝ) (k : ℕ) : (intervals α k).ncard ≤ 2 ^ k := by
  induction k with
  | zero => simp [intervals]
  | succ k ih =>
    rw [children, pow_succ, mul_two]
    have h := finite_intervals α k
    exact (ncard_union_le _ _).trans
      (Nat.add_le_add ((ncard_image_le h).trans ih) ((ncard_image_le h).trans ih))

private lemma core_closed (α : ℝ) : IsClosed (coreSet α) := by
  have heq : coreSet α = ⋂ k, ⋃ p ∈ intervals α k, Icc p.1 p.2 := by
    ext x
    simp only [coreSet, mem_ofPred_eq, mem_iInter, mem_iUnion, exists_prop]
  rw [heq]
  exact isClosed_iInter fun k =>
    (finite_intervals α k).isClosed_biUnion (fun _ _ => isClosed_Icc)

private lemma periodic_closed (α : ℝ) : IsClosed (periodicCantor α) := by
  have heq : periodicCantor α = coreSet α + range ((↑) : ℤ → ℝ) := by
    ext x
    rw [Set.mem_add]
    constructor
    · rintro ⟨j, hx⟩
      exact ⟨x - j, hx, j, ⟨j, rfl⟩, sub_add_cancel _ _⟩
    · rintro ⟨y, hy, _, ⟨j, rfl⟩, rfl⟩
      refine ⟨j, ?_⟩
      rw [add_sub_cancel_right]
      exact hy
  rw [heq]
  exact Real.isClosed_range_intCast.add_left_of_isCompact
    (isCompact_Icc.of_isClosed_subset (core_closed α) (core_subset α))

private lemma interval_length (h : 0 < α) {k : ℕ} {p : ℝ × ℝ} (hp : p ∈ intervals α k) :
    p.2 - p.1 ≤ (1 / 2 : ℝ) ^ k := by
  induction k generalizing p with
  | zero =>
    simp [intervals] at hp
    subst p
    norm_num
  | succ k ih =>
    obtain ⟨q, hq, hp⟩ := mem_children.mp hp
    have hl := ih hq
    have ha := pow_pos h (k + 1)
    rw [pow_succ]
    rcases hp with rfl | rfl <;> simp only [leftChild, rightChild] <;> linarith

private lemma in_parent (h : 0 < α) {k : ℕ} {p q : ℝ × ℝ} {x : ℝ}
    (hp : p = leftChild α k q ∨ p = rightChild α k q) (hx : x ∈ Icc p.1 p.2) :
    x ∈ Icc q.1 q.2 := by
  have ha := pow_pos h (k + 1)
  rcases hp with rfl | rfl <;> simp only [leftChild, rightChild, mem_Icc] at hx <;>
    constructor <;> linarith

private lemma unique_interval (h : 0 < α) {k : ℕ} {p q : ℝ × ℝ} {x : ℝ}
    (hp : p ∈ intervals α k) (hq : q ∈ intervals α k)
    (hx : x ∈ Icc p.1 p.2) (hy : x ∈ Icc q.1 q.2) : p = q := by
  induction k generalizing p q with
  | zero =>
    simp [intervals] at hp hq
    exact hp.trans hq.symm
  | succ k ih =>
    obtain ⟨p', hp', hp⟩ := mem_children.mp hp
    obtain ⟨q', hq', hq⟩ := mem_children.mp hq
    have := ih hp' hq' (in_parent h hp hx) (in_parent h hq hy)
    subst q'
    have ha := pow_pos h (k + 1)
    rcases hp with rfl | rfl <;> rcases hq with rfl | rfl
    · rfl
    · simp only [leftChild, rightChild, mem_Icc] at hx hy
      linarith
    · simp only [leftChild, rightChild, mem_Icc] at hx hy
      linarith
    · rfl

private lemma midpoint_removed (h : 0 < α) {k : ℕ} {p : ℝ × ℝ}
    (hp : p ∈ intervals α k) (hle : p.1 ≤ p.2) :
    (p.1 + p.2) / 2 ∉ coreSet α := by
  intro hx
  obtain ⟨q, hq, hy⟩ := hx (k + 1)
  obtain ⟨r, hr, hq⟩ := mem_children.mp hq
  have := unique_interval h hr hp (in_parent h hq hy) (by constructor <;> linarith)
  subst r
  have ha := pow_pos h (k + 1)
  rcases hq with rfl | rfl <;> simp only [leftChild, rightChild, mem_Icc] at hy <;> linarith

private lemma dense_core_compl (h : 0 < α) : Dense (coreSet α)ᶜ := by
  rw [Metric.dense_iff]
  intro x r hr
  by_cases hx : x ∈ coreSet α
  · obtain ⟨k, hk⟩ := exists_pow_lt_of_lt_one hr (show (1 / 2 : ℝ) < 1 by norm_num)
    obtain ⟨p, hp, hx⟩ := hx k
    refine ⟨(p.1 + p.2) / 2, ?_, midpoint_removed h hp (hx.1.trans hx.2)⟩
    rw [Metric.mem_ball, Real.dist_eq, abs_lt]
    have hl := interval_length h hp
    rw [mem_Icc] at hx
    constructor <;> linarith
  · exact ⟨x, Metric.mem_ball_self hr, hx⟩

private lemma periodic_dense (h : 0 < α) : Dense (periodicCantor α)ᶜ := by
  have heq : (periodicCantor α)ᶜ = ⋂ j : ℤ, (fun x : ℝ => x - j) ⁻¹' (coreSet α)ᶜ := by
    ext x
    simp only [periodicCantor, coreSet, mem_compl_iff, mem_ofPred_eq, mem_iInter, mem_preimage,
      not_exists]
  rw [heq]
  exact dense_iInter_of_isOpen
    (fun j => (core_closed α).isOpen_compl.preimage (continuous_id.sub continuous_const))
    (fun j => (dense_core_compl h).preimage (isOpenMap_sub_right (j : ℝ)))

private lemma central_gap (h' : α < 1 / 3) (t : ℝ) (ht : |t| < α / 2) :
    t ∉ periodicCantor α := by
  rintro ⟨j, hx⟩
  have hb := core_subset α (show t - j ∈ coreSet α from hx)
  rw [mem_Icc] at hb
  rw [abs_lt] at ht
  have hj : j = 0 := by
    have hu : j < 1 := by exact_mod_cast (show (j : ℝ) < 1 by linarith)
    have hl : -1 < j := by exact_mod_cast (show (-1 : ℝ) < j by linarith)
    omega
  subst j
  obtain ⟨p, hp, hx⟩ := hx 1
  obtain ⟨q, hq, hp⟩ := mem_children.mp hp
  simp [intervals] at hq
  subst q
  rcases hp with rfl | rfl <;> simp [leftChild, rightChild] at hx <;> linarith

private lemma periodic_shift (α t : ℝ) (j : ℤ) :
    t + j ∈ periodicCantor α ↔ t ∈ periodicCantor α := by
  constructor
  · rintro ⟨i, hi⟩
    refine ⟨i - j, ?_⟩
    rw [Int.cast_sub, show t - ((i : ℝ) - j) = t + j - i by ring]
    exact hi
  · rintro ⟨i, hi⟩
    refine ⟨i + j, ?_⟩
    rw [Int.cast_add, add_sub_add_right_eq_sub]
    exact hi

/-! The removed intervals have total length at most α / (1 - 2α). -/

private def cuts (α : ℝ) (k : ℕ) : Set ℝ :=
  ⋃ p ∈ intervals α k, Ioo (leftChild α k p).2 (rightChild α k p).1

private lemma survives (α : ℝ) {x : ℝ} (hx : x ∈ Icc (-1 / 2) (1 / 2))
    (hcut : x ∉ ⋃ k, cuts α k) : x ∈ coreSet α := by
  intro k
  induction k with
  | zero => exact ⟨(-1 / 2, 1 / 2), by simp [intervals], hx⟩
  | succ k ih =>
    obtain ⟨p, hp, hxp⟩ := ih
    rcases le_or_gt x (leftChild α k p).2 with hl | hl
    · exact ⟨_, mem_children.mpr ⟨p, hp, Or.inl rfl⟩, hxp.1, hl⟩
    · have hr : (rightChild α k p).1 ≤ x := by
        by_contra! h
        exact hcut (mem_iUnion.mpr ⟨k, mem_biUnion hp ⟨hl, h⟩⟩)
      exact ⟨_, mem_children.mpr ⟨p, hp, Or.inr rfl⟩, hr, hxp.2⟩

private lemma volume_cuts_le (h : 0 < α) (k : ℕ) :
    volume (cuts α k) ≤ ENNReal.ofReal (α * (2 * α) ^ k) := by
  have hf := finite_intervals α k
  let _ := hf.fintype
  have hv (p : ℝ × ℝ) :
      volume (Ioo (leftChild α k p).2 (rightChild α k p).1) =
        ENNReal.ofReal (α ^ (k + 1)) := by
    rw [Real.volume_Ioo]
    simp only [leftChild, rightChild]
    congr 1
    ring
  unfold cuts
  refine (measure_biUnion_le volume hf.countable _).trans ?_
  simp only [hv, tsum_fintype, Finset.sum_const, nsmul_eq_mul, Finset.card_univ,
    fintypeCard_eq_ncard]
  rw [← ENNReal.ofReal_natCast, ← ENNReal.ofReal_mul (Nat.cast_nonneg _)]
  apply ENNReal.ofReal_le_ofReal
  calc
    _ ≤ (2 : ℝ) ^ k * α ^ (k + 1) :=
      mul_le_mul_of_nonneg_right (by exact_mod_cast count_intervals α k) (by positivity)
    _ = _ := by rw [mul_pow, pow_succ]; ring

private lemma total_cuts_lt_one (h : 0 < α) (h' : α < 1 / 3) :
    volume (⋃ k, cuts α k) < 1 := by
  have hs := (hasSum_geometric_of_lt_one (show 0 ≤ 2 * α by positivity)
    (show 2 * α < 1 by linarith)).mul_left α
  calc
    _ ≤ ∑' k, volume (cuts α k) := measure_iUnion_le _
    _ ≤ ∑' k, ENNReal.ofReal (α * (2 * α) ^ k) := ENNReal.tsum_le_tsum (volume_cuts_le h)
    _ = ENNReal.ofReal (α * (1 - 2 * α)⁻¹) := by
      rw [← ENNReal.ofReal_tsum_of_nonneg (fun _ => by positivity) hs.summable, hs.tsum_eq]
    _ < 1 := by
      rw [ENNReal.ofReal_lt_one, ← div_eq_mul_inv, div_lt_iff₀ (by linarith : 0 < 1 - 2 * α)]
      linarith

private lemma core_positive (h : 0 < α) (h' : α < 1 / 3) : 0 < volume (coreSet α) := by
  have hsub : Icc (-1 / 2 : ℝ) (1 / 2) ⊆ coreSet α ∪ ⋃ k, cuts α k := by
    intro x hx
    by_cases hc : x ∈ ⋃ k, cuts α k
    · exact Or.inr hc
    · exact Or.inl (survives α hx hc)
  by_contra! hzero
  have hle := (measure_mono hsub).trans (measure_union_le (μ := volume) _ _)
  rw [nonpos_iff_eq_zero.mp hzero, zero_add, Real.volume_Icc] at hle
  norm_num at hle
  exact (total_cuts_lt_one h h').not_ge hle

private lemma periodic_positive (h : 0 < α) (h' : α < 1 / 3) :
    0 < volume (Ioo (0 : ℝ) 1 ∩ periodicCantor α) := by
  let A := Ioo (0 : ℝ) 1 ∩ periodicCantor α
  have hsub : coreSet α ⊆ A ∪ (fun x : ℝ => x + 1) ⁻¹' A := by
    intro x hx
    have hb := core_subset α hx
    rw [mem_Icc] at hb
    have hp : x ∈ periodicCantor α := by
      refine ⟨0, ?_⟩
      rw [Int.cast_zero, sub_zero]
      exact hx
    have hn : x ≠ 0 := by
      rintro rfl
      exact central_gap h' 0 (by rw [abs_zero]; positivity) hp
    rcases lt_or_gt_of_ne hn with hl | hr
    · refine Or.inr ⟨⟨by linarith, by linarith⟩, ?_⟩
      simpa only [Int.cast_one] using (periodic_shift α x 1).mpr hp
    · exact Or.inl ⟨⟨hr, by linarith⟩, hp⟩
  apply pos_iff_ne_zero.mpr
  intro hz
  have hz' : volume ((fun x : ℝ => x + 1) ⁻¹' A) = 0 := by
    rw [measure_preimage_add_right]
    exact hz
  exact (core_positive h h').ne' (measure_mono_null hsub (measure_union_null hz hz'))

theorem setFacts {α : ℝ} (h : 0 < α) (h' : α < 1 / 3) : SetFacts α where
  closed := periodic_closed α
  dense := periodic_dense h
  gap := central_gap h'
  shift := periodic_shift α
  pos := periodic_positive h h'

end CantorRoutes
end

/-! ## Paths, extension and a diagonal shortcut -/

open Set OMA.S_mo_511452
open scoped ENNReal NNReal
noncomputable section

namespace CantorRoutes
namespace PathGeometry

variable {α : ℝ} {x y z : Plane} {a b : ℝ}

/-- An admissible path with specified endpoints and a length budget. -/
def Route (α : ℝ) (x y : Plane) (a : ℝ) : Prop :=
  ∃ γ : ℝ → Plane, ContinuousOn γ (Icc 0 1) ∧ MapsTo γ (Icc 0 1) (corridors α) ∧
    γ 0 = x ∧ γ 1 = y ∧ eVariationOn γ (Icc 0 1) < ⊤ ∧
    (eVariationOn γ (Icc 0 1)).toReal ≤ a

lemma Route.of_bound (γ : ℝ → Plane) (hc : ContinuousOn γ (Icc 0 1))
    (hm : MapsTo γ (Icc 0 1) (corridors α)) (hs : γ 0 = x) (ht : γ 1 = y)
    {b : ℝ≥0∞} (hb : b < ⊤) (hv : eVariationOn γ (Icc 0 1) ≤ b)
    (ha : b.toReal ≤ a) : Route α x y a :=
  ⟨γ, hc, hm, hs, ht, hv.trans_lt hb, (ENNReal.toReal_mono hb.ne hv).trans ha⟩

/-- Paste two paths at parameter 1/2. Neither affine change of parameter increases
variation, and the variations on the two closed halves add. -/
lemma Route.trans (hf : Route α x y a) (hg : Route α y z b) : Route α x z (a + b) := by
  obtain ⟨f, fc, fm, f0, f1, fv, fa⟩ := hf
  obtain ⟨g, gc, gm, g0, g1, gv, gb⟩ := hg
  let l : ℝ → ℝ := fun t => 2 * t
  let r : ℝ → ℝ := fun t => 2 * t - 1
  let p : ℝ → Plane := fun t => if t ≤ 1 / 2 then f (l t) else g (r t)
  have hl : MapsTo l (Icc 0 (1 / 2)) (Icc 0 1) := by
    rintro t ⟨ht, ht'⟩
    constructor <;> dsimp [l] <;> linarith
  have hr : MapsTo r (Icc (1 / 2) 1) (Icc 0 1) := by
    rintro t ⟨ht, ht'⟩
    constructor <;> dsimp [r] <;> linarith
  have el : EqOn p (f ∘ l) (Icc 0 (1 / 2)) := fun _ ht => if_pos ht.2
  have er : EqOn p (g ∘ r) (Icc (1 / 2) 1) := by
    intro t ht
    rcases ht.1.eq_or_lt with h | h
    · subst t
      norm_num [p, l, r, f1, g0]
    · exact if_neg h.not_ge
  have h₀ : (0 : ℝ) ≤ 1 / 2 := by norm_num
  have h₁ : (1 / 2 : ℝ) ≤ 1 := by norm_num
  have hu := Icc_union_Icc_eq_Icc h₀ h₁
  refine Route.of_bound p ?_ ?_ ?_ ?_ (ENNReal.add_lt_top.mpr ⟨fv, gv⟩) ?_ ?_
  · rw [← hu]
    exact ((fc.comp (by unfold l; fun_prop) hl).congr el).union_of_isClosed
      ((gc.comp (by unfold r; fun_prop) hr).congr er) isClosed_Icc isClosed_Icc
  · rw [← hu]
    exact ((fm.comp hl).congr el.symm).union ((gm.comp hr).congr er.symm)
  · norm_num [p, l, f0]
  · norm_num [p, r, g1]
  · rw [← hu, eVariationOn.union p (isGreatest_Icc h₀) (isLeast_Icc h₁),
      eVariationOn.congr el, eVariationOn.congr er, hu]
    refine add_le_add (eVariationOn.comp_le_of_monotoneOn f l ?_ hl)
      (eVariationOn.comp_le_of_monotoneOn g r ?_ hr)
    · intro s _ t _ hst
      dsimp [l]
      linarith
    · intro s _ t _ hst
      dsimp [r]
      linarith
  · rw [ENNReal.toReal_add fv.ne gv.ne]
    exact add_le_add fa gb

lemma Route.line (hm : MapsTo (AffineMap.lineMap x y : ℝ → Plane) (Icc 0 1) (corridors α)) :
    Route α x y (dist x y) := by
  have h := lipschitzWith_lineMap (𝕜 := ℝ) x y
  refine Route.of_bound _ h.continuous.continuousOn hm
    (AffineMap.lineMap_apply_zero x y) (AffineMap.lineMap_apply_one x y)
    (edist_lt_top x y) ?_ (dist_edist x y).symm.le
  have he := h.lipschitzOnWith.comp_eVariationOn_le (mapsTo_id (Icc (0 : ℝ) 1))
  simpa only [Function.comp_id, eVariationOn_id_Icc, sub_zero, ENNReal.ofReal_one,
    mul_one, edist_nndist] using he

lemma Route.translate (sf : SetFacts α) (hx : lattice x) (hp : Route α 0 y a) :
    Route α x (x + y) a := by
  obtain ⟨f, fc, fm, f0, f1, fv, fa⟩ := hp
  have h := isometry_add_left x
  refine Route.of_bound ((x + ·) ∘ f) (h.continuous.comp_continuousOn fc) ?_
    (by simp [f0]) (by simp [f1]) fv ?_ fa
  · intro t ht
    obtain ⟨i, hi⟩ := fm ht
    obtain ⟨j, hj⟩ := hx i
    refine ⟨i, ?_⟩
    simpa only [Function.comp_apply, PiLp.add_apply, hj, add_comm (j : ℝ), sf.shift] using hi
  · simpa only [ENNReal.coe_one, one_mul] using
      h.lipschitz.lipschitzOnWith.comp_eVariationOn_le fm

lemma Route.axis (i : Fin 2) (he : x i = y i) (hx : x i ∉ periodicCantor α) :
    Route α x y (dist x y) := by
  apply Route.line
  intro t _
  refine ⟨i, ?_⟩
  rw [AffineMap.lineMap_apply_module, PiLp.add_apply, PiLp.smul_apply, PiLp.smul_apply,
    smul_eq_mul, smul_eq_mul, ← he, ← add_mul, sub_add_cancel, one_mul]
  exact hx

lemma Route.vertical (he : x 0 = y 0) (hx : x 0 ∉ periodicCantor α) :
    Route α x y (dist (x 1) (y 1)) := by
  have hp := Route.axis 0 he hx
  simpa only [EuclideanSpace.dist_eq, Fin.sum_univ_two, he, dist_self, zero_pow,
    ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_add, Real.sqrt_sq dist_nonneg] using hp

lemma Route.horizontal (he : x 1 = y 1) (hx : x 1 ∉ periodicCantor α) :
    Route α x y (dist (x 0) (y 0)) := by
  have hp := Route.axis 1 he hx
  simpa only [EuclideanSpace.dist_eq, Fin.sum_univ_two, he, dist_self, zero_pow,
    ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, add_zero, Real.sqrt_sq dist_nonneg] using hp

lemma free_zero (h : 0 < α) (sf : SetFacts α) : (0 : ℝ) ∉ periodicCantor α :=
  sf.gap _ (by rw [abs_zero]; positivity)

lemma free_int (h : 0 < α) (sf : SetFacts α) (j : ℤ) : (j : ℝ) ∉ periodicCantor α := by
  simpa only [← sf.shift 0 j, zero_add] using free_zero h sf

lemma lattice_mem (h : 0 < α) (sf : SetFacts α) (hx : lattice x) : x ∈ corridors α := by
  obtain ⟨j, hj⟩ := hx 0
  exact ⟨0, hj.symm ▸ free_int h sf j⟩

lemma Route.from_origin (h : 0 < α) (sf : SetFacts α) (hx : x ∈ corridors α) :
    Route α 0 x (|x 0| + |x 1|) := by
  rcases Fin.exists_fin_two.mp hx with hx | hx
  · have hf : Route α 0 (pt (x 0) 0) (dist 0 (x 0)) :=
      Route.horizontal (x := 0) (y := pt (x 0) 0) rfl (free_zero h sf)
    have hg : Route α (pt (x 0) 0) x (dist 0 (x 1)) :=
      Route.vertical (x := pt (x 0) 0) (y := x) rfl hx
    simpa only [dist_zero_left, Real.norm_eq_abs] using hf.trans hg
  · have hf : Route α 0 (pt 0 (x 1)) (dist 0 (x 1)) :=
      Route.vertical (x := 0) (y := pt 0 (x 1)) rfl (free_zero h sf)
    have hg : Route α (pt 0 (x 1)) x (dist 0 (x 0)) :=
      Route.horizontal (x := pt 0 (x 1)) (y := x) rfl hx
    simpa only [dist_zero_left, Real.norm_eq_abs, add_comm] using hf.trans hg

lemma Route.length (hp : Route α 0 x a) : ∃ r ∈ lengths α x, r ≤ a := by
  obtain ⟨γ, hc, hm, hs, ht, hv, hl⟩ := hp
  exact ⟨_, ⟨γ, hc, hm, hs, ht, hv, rfl⟩, hl⟩

lemma of_length (ha : a ∈ lengths α x) : Route α 0 x a := by
  obtain ⟨γ, hc, hm, hs, ht, hv, rfl⟩ := ha
  exact ⟨γ, hc, hm, hs, ht, hv, le_rfl⟩

lemma length_nonempty (h : 0 < α) (sf : SetFacts α) (hx : x ∈ corridors α) :
    (lengths α x).Nonempty :=
  let ⟨r, hr, _⟩ := (Route.from_origin h sf hx).length
  ⟨r, hr⟩

lemma norm_le_length (ha : a ∈ lengths α x) : ‖x‖ ≤ a := by
  obtain ⟨γ, _, _, h0, h1, hv, rfl⟩ := ha
  have hb : BoundedVariationOn γ (Icc 0 1) := hv.ne
  simpa only [h1, h0, dist_zero_right] using
    hb.dist_le (right_mem_Icc.mpr zero_le_one) (left_mem_Icc.mpr zero_le_one)

lemma Route.upper (hp : Route α 0 x a) : intrinsicRadius α x ≤ a := by
  obtain ⟨r, hr, ra⟩ := hp.length
  have hb : BddBelow (lengths α x) := ⟨‖x‖, fun _ => norm_le_length⟩
  exact (csInf_le hb hr).trans ra

lemma Route.compare (h : 0 < α) (sf : SetFacts α) (hx : x ∈ corridors α)
    (hp : Route α x y a) : intrinsicRadius α y ≤ intrinsicRadius α x + a := by
  refine sub_le_iff_le_add.mp (le_csInf (length_nonempty h sf hx) ?_)
  intro r hr
  exact sub_le_iff_le_add.mpr ((of_length hr).trans hp).upper

lemma Route.hv (hx : x 1 ∉ periodicCantor α) (hy : y 0 ∉ periodicCantor α) :
    Route α x y (dist (x 0) (y 0) + dist (x 1) (y 1)) :=
  (Route.horizontal (x := x) (y := pt (y 0) (x 1)) rfl hx).trans
    (Route.vertical (x := pt (y 0) (x 1)) (y := y) rfl hy)

lemma Route.vh (hx : x 0 ∉ periodicCantor α) (hy : y 1 ∉ periodicCantor α) :
    Route α x y (dist (x 0) (y 0) + dist (x 1) (y 1)) := by
  rw [add_comm]
  exact (Route.vertical (x := x) (y := pt (x 0) (y 1)) rfl hx).trans
    (Route.horizontal (x := pt (x 0) (y 1)) (y := y) rfl hy)

/-- If both points lie on parallel free lines, approach the corner
by moving the connecting perpendicular line through the dense complement. -/
lemma radius_compare (h : 0 < α) (sf : SetFacts α) (hx : x ∈ corridors α)
    (hy : y ∈ corridors α) :
    intrinsicRadius α y ≤ intrinsicRadius α x + (dist (x 0) (y 0) + dist (x 1) (y 1)) := by
  have limit (f : ℝ → ℝ) (hc : Continuous f)
      (hp : ∀ t, t ∉ periodicCantor α → Route α x y (f t)) (t : ℝ) :
      intrinsicRadius α y ≤ intrinsicRadius α x + f t :=
    sf.dense.induction (P := fun s => intrinsicRadius α y ≤ intrinsicRadius α x + f s)
      (fun s hs => (hp s hs).compare h sf hx)
      (isClosed_le continuous_const (continuous_const.add hc)) t
  rcases Fin.exists_fin_two.mp hx with hx₀ | hx₁ <;>
    rcases Fin.exists_fin_two.mp hy with hy₀ | hy₁
  · have hc := limit (fun t => dist (x 1) t + (dist (x 0) (y 0) + dist t (y 1)))
      (by fun_prop)
      (fun t ht => (Route.vertical (x := x) (y := pt (x 0) t) rfl hx₀).trans
        (Route.hv (x := pt (x 0) t) ht hy₀)) (x 1)
    simpa only [dist_self, zero_add] using hc
  · exact (Route.vh hx₀ hy₁).compare h sf hx
  · exact (Route.hv hx₁ hy₀).compare h sf hx
  · have hc := limit (fun t => dist (x 0) t + (dist t (y 0) + dist (x 1) (y 1)))
      (by fun_prop)
      (fun t ht => (Route.horizontal (x := x) (y := pt t (x 1)) rfl hx₁).trans
        (Route.vh (x := pt t (x 1)) ht hy₁)) (x 0)
    simpa only [dist_self, zero_add] using hc

lemma radius_lipschitz (h : 0 < α) (sf : SetFacts α) :
    LipschitzOnWith 2 (intrinsicRadius α) (corridors α) := by
  have bound {x y : Plane} (hx : x ∈ corridors α) (hy : y ∈ corridors α) :
      intrinsicRadius α x - intrinsicRadius α y ≤ 2 * dist x y := by
    have hc := radius_compare h sf hy hx
    rw [dist_comm x y]
    linarith only [hc, PiLp.dist_apply_le y x 0, PiLp.dist_apply_le y x 1]
  apply LipschitzOnWith.of_dist_le_mul
  intro x hx y hy
  rw [Real.dist_eq, abs_le, NNReal.coe_ofNat]
  refine ⟨?_, bound hx hy⟩
  have hc := bound hy hx
  rw [dist_comm y x] at hc
  linarith only [hc]

lemma radius_sub (h : 0 < α) (sf : SetFacts α) (hx : lattice x) (hy : lattice y) :
    intrinsicRadius α (x + y) ≤ intrinsicRadius α x + intrinsicRadius α y := by
  rw [add_comm (intrinsicRadius α x)]
  refine sub_le_iff_le_add.mp (le_csInf (length_nonempty h sf (lattice_mem h sf hy)) ?_)
  intro r hr
  rw [sub_le_iff_le_add, add_comm r]
  exact ((of_length hr).translate sf hx).compare h sf (lattice_mem h sf hx)

lemma free_one (h : 0 < α) (sf : SetFacts α) : (1 : ℝ) ∉ periodicCantor α := by
  simpa only [Int.cast_one] using free_int h sf 1

/-- Cut the corner between the two perpendicular unit steps. The small
diagonal stays entirely inside the central horizontal gap. -/
lemma radius_shortcut (h : 0 < α) (h' : α < 1 / 3) (sf : SetFacts α) :
    intrinsicRadius α (pt 1 1) < 2 := by
  let r := α / 4
  have hr : 0 < r := by unfold r; positivity
  have hr' : r < 1 := by unfold r; linarith
  have hr'' : r < α / 2 := by unfold r; linarith
  let p := pt (1 - r) 0
  let q := pt 1 r
  have hp : Route α 0 p (dist 0 (1 - r)) :=
    Route.horizontal (x := 0) (y := p) rfl (free_zero h sf)
  have hq : Route α q (pt 1 1) (dist r 1) :=
    Route.vertical (x := q) (y := pt 1 1) rfl (free_one h sf)
  have hd : Route α p q (dist p q) := by
    apply Route.line
    intro t ht
    refine ⟨1, sf.gap _ ?_⟩
    rw [AffineMap.lineMap_apply_module, PiLp.add_apply, PiLp.smul_apply, PiLp.smul_apply,
      smul_eq_mul, smul_eq_mul]
    change |(1 - t) * 0 + t * r| < α / 2
    rw [mul_zero, zero_add, abs_of_nonneg (mul_nonneg ht.1 hr.le)]
    exact (mul_le_of_le_one_left hr.le ht.2).trans_lt hr''
  have hs : dist p q < 2 * r := by
    rw [EuclideanSpace.dist_eq, Fin.sum_univ_two, Real.sqrt_lt' (by positivity)]
    change dist (1 - r) 1 ^ 2 + dist (0 : ℝ) r ^ 2 < (2 * r) ^ 2
    rw [Real.dist_eq, Real.dist_eq, sq_abs, sq_abs]
    nlinarith only [sq_pos_of_pos hr]
  refine ((hp.trans hd).trans hq).upper.trans_lt ?_
  rw [dist_zero_left, Real.norm_eq_abs, Real.dist_eq r 1, abs_of_nonneg (sub_nonneg.mpr hr'.le),
    abs_of_nonpos (sub_nonpos.mpr hr'.le)]
  linarith only [hs]

lemma corridor_dense (sf : SetFacts α) : Dense (corridors α) := by
  have hd : Dense ((fun x : Plane => x 0) ⁻¹' (periodicCantor α)ᶜ) :=
    sf.dense.preimage (PiLp.isOpenMap_apply 2 _ 0)
  exact hd.mono fun _ hx => ⟨0, hx⟩

lemma lattice_sum (hx : lattice x) (hy : lattice y) : lattice (x + y) := by
  intro i
  obtain ⟨a, ha⟩ := hx i
  obtain ⟨b, hb⟩ := hy i
  exact ⟨a + b, by rw [PiLp.add_apply, ha, hb, Int.cast_add]⟩

end PathGeometry

open PathGeometry in
theorem geometry {α : ℝ} (h : 0 < α) (h' : α < 1 / 3) (sf : SetFacts α) :
    ∃ u : Plane → ℝ, Profile u ∧ EqOn u (intrinsicRadius α) (corridors α) ∧
      ∀ x, lattice x → (lengths α x).Nonempty := by
  obtain ⟨u, hu, he⟩ := (radius_lipschitz h sf).extend_real
  refine ⟨u, ⟨⟨2, hu⟩, ?_, ?_, ?_, ?_⟩, he.symm,
    fun _ hx => length_nonempty h sf (lattice_mem h sf hx)⟩
  · intro x
    refine (corridor_dense sf).induction (P := fun y => ‖y‖ ≤ u y) ?_
      (isClosed_le continuous_norm hu.continuous) x
    intro y hy
    rw [← he hy]
    exact le_csInf (length_nonempty h sf hy) (fun _ => norm_le_length)
  · intro x
    refine (corridor_dense sf).induction (P := fun y => u y ≤ |y 0| + |y 1|) ?_
      (isClosed_le hu.continuous (by fun_prop)) x
    intro y hy
    rw [← he hy]
    exact (Route.from_origin h sf hy).upper
  · have hm : pt 1 1 ∈ corridors α := ⟨0, free_one h sf⟩
    rw [← he hm]
    exact radius_shortcut h h' sf
  · intro x y hx hy
    rw [← he (lattice_mem h sf (lattice_sum hx hy)), ← he (lattice_mem h sf hx),
      ← he (lattice_mem h sf hy)]
    exact radius_sub h sf hx hy

end CantorRoutes
end

/-! ## A primitive of the indicator and a strip of high density -/

open Set Filter MeasureTheory OMA.S_mo_511452
open scoped Topology ENNReal NNReal
noncomputable section

namespace CantorRoutes

/-! The primitive records distance in the closed set along an ordered coordinate. -/

variable {α : ℝ}

def traceFn (α : ℝ) : ℝ → ℝ := (periodicCantor α).indicator fun _ => 1

def traceLen (α x : ℝ) : ℝ := ∫ t in (0 : ℝ)..x, traceFn α t

def density (α : ℝ) := traceLen α 1

lemma traceLoc (sf : SetFacts α) : LocallyIntegrable (traceFn α) volume :=
  (locallyIntegrable_const (1 : ℝ)).indicator sf.closed.measurableSet

lemma traceInt (sf : SetFacts α) (a b : ℝ) : IntervalIntegrable (traceFn α) volume a b :=
  intervalIntegrable_iff.mpr (((traceLoc sf).integrableOn_isCompact
    (isCompact_uIcc (a := a) (b := b))).mono_set Ioc_subset_Icc_self)

lemma traceDiff (sf : SetFacts α) (a b : ℝ) :
    traceLen α b - traceLen α a = ∫ t in a..b, traceFn α t := by
  unfold traceLen
  have e := intervalIntegral.integral_add_adjacent_intervals (traceInt sf 0 a) (traceInt sf a b)
  exact sub_eq_of_eq_add (by rw [add_comm]; exact e.symm)

lemma traceInc (sf : SetFacts α) {a b : ℝ} (h : a ≤ b) :
    0 ≤ traceLen α b - traceLen α a ∧ traceLen α b - traceLen α a ≤ b - a := by
  rw [traceDiff sf]
  constructor
  · apply intervalIntegral.integral_nonneg h
    intro x _
    simp only [traceFn, indicator]
    split <;> norm_num
  · have u := intervalIntegral.integral_mono_on h (traceInt sf a b)
      (intervalIntegrable_const (c := (1 : ℝ))) (by
        intro x _
        simp only [traceFn, indicator]
        split <;> norm_num)
    simpa [intervalIntegral.integral_const] using u

lemma traceSlope (sf : SetFacts α) (a b : ℝ) :
    ∃ r : ℝ, 0 ≤ r ∧ r ≤ 1 ∧ traceLen α b - traceLen α a = r * (b - a) ∧
      (uIcc a b ⊆ (periodicCantor α)ᶜ → r = 0) := by
  by_cases e : a = b
  · exact ⟨0, le_rfl, zero_le_one, by simp [e], fun _ => rfl⟩
  let r := (traceLen α b - traceLen α a) / (b - a)
  have both : 0 ≤ r ∧ r ≤ 1 := by
    rcases lt_or_gt_of_ne e with lt | gt
    · obtain ⟨hl, hu⟩ := traceInc sf lt.le
      exact ⟨div_nonneg hl (by linarith), (div_le_one (by linarith : 0 < b-a)).mpr hu⟩
    · obtain ⟨hl, hu⟩ := traceInc sf gt.le
      dsimp [r]
      rw [← neg_div_neg_eq, neg_sub, neg_sub]
      exact ⟨div_nonneg hl (by linarith), (div_le_one (by linarith : 0 < a-b)).mpr hu⟩
  refine ⟨r, both.1, both.2, (div_mul_cancel₀ _ (sub_ne_zero.mpr (Ne.symm e))).symm, ?_⟩
  intro hz
  have he : EqOn (traceFn α) (fun _ => (0 : ℝ)) (uIcc a b) :=
    fun x hx => indicator_of_notMem (hz hx) _
  dsimp [r]
  rw [traceDiff sf, intervalIntegral.integral_congr he]
  simp

lemma densityBounds (sf : SetFacts α) : 0 < density α ∧ density α ≤ 1 := by
  constructor
  · unfold density traceLen traceFn
    rw [intervalIntegral.integral_of_le zero_le_one,
        setIntegral_indicator sf.closed.measurableSet, setIntegral_const, smul_eq_mul, mul_one,
        measureReal_def]
    have hp : 0 < volume (Ioc (0 : ℝ) 1 ∩ periodicCantor α) :=
      sf.pos.trans_le (measure_mono (inter_subset_inter_left _ Ioo_subset_Ioc_self))
    exact ENNReal.toReal_pos hp.ne'
      (measure_ne_top_of_subset inter_subset_left measure_Ioc_lt_top.ne)
  · simpa [density, traceLen] using (traceInc sf (show (0 : ℝ) ≤ 1 by norm_num)).2


lemma traceShift (sf : SetFacts α) (a b : ℝ) (j : ℤ) :
    traceLen α (b + j) - traceLen α (a + j) = traceLen α b - traceLen α a := by
  rw [traceDiff sf, traceDiff sf, ← intervalIntegral.integral_comp_add_right]
  apply intervalIntegral.integral_congr
  intro t _
  change traceFn α (t + j) = traceFn α t
  by_cases h : t ∈ periodicCantor α
  · rw [traceFn, indicator_of_mem ((sf.shift t j).mpr h), indicator_of_mem h]
  · rw [traceFn, indicator_of_notMem (mt (sf.shift t j).mp h), indicator_of_notMem h]

lemma traceBound (sf : SetFacts α) (x : ℝ) :
    |traceLen α x - density α * x| ≤ 1 := by
  let f (z : ℝ) := traceLen α z - density α * z
  have hp : Function.Periodic f 1 := by
    intro z
    have h := traceShift sf 0 z 1
    have hz : traceLen α 0 = 0 := by simp [traceLen]
    norm_num only [Int.cast_one, zero_add] at h
    dsimp [f, density]
    linarith
  have hpx : f x = f (Int.fract x) := by
    have e := hp.zsmul ⌊x⌋ (Int.fract x)
    simpa [zsmul_eq_mul, Int.fract_add_floor] using e
  change |f x| ≤ 1
  rw [hpx]
  have low := Int.fract_nonneg x
  have high := Int.fract_lt_one x
  obtain ⟨hl,hu⟩ := traceInc sf low
  obtain ⟨hd, hd'⟩ := densityBounds sf
  have hz : traceLen α 0 = 0 := by simp [traceLen]
  apply abs_le.mpr
  dsimp [f]
  constructor <;> nlinarith [mul_nonneg hd.le low, mul_le_mul_of_nonneg_right hd' low]

/-- At one fixed interval the gap fraction is less than the density of C. -/
lemma denseStrip (sf : SetFacts α) :
    ∃ a b : ℝ, 0 < a ∧ a < b ∧ b < 1 ∧
      0 < traceLen α b - traceLen α a - (1 - density α) * (b - a) := by
  let S := Ioo (0 : ℝ) 1 ∩ periodicCantor α
  have : (ae (volume.restrict S)).NeBot :=
    ae_neBot.mpr (mt Measure.restrict_eq_zero.mp sf.pos.ne')
  have hev : ∀ᵐ x ∂volume.restrict S, HasDerivAt (traceLen α) (traceFn α x) x := by
    apply ae_restrict_of_ae
    filter_upwards [LocallyIntegrable.ae_hasDerivAt_integral (traceLoc sf)] with x hx using hx 0
  obtain ⟨a, ha, hder⟩ := ((ae_restrict_mem
    (measurableSet_Ioo.inter sf.closed.measurableSet)).and hev).exists
  rw [show traceFn α a = 1 from indicator_of_mem ha.2 _] at hder
  have hs := hder.tendsto_slope_zero_right.eventually
    (eventually_gt_nhds (show 1 - density α < 1 by linarith [(densityBounds sf).1]))
  have hpos : ∀ᶠ h : ℝ in 𝓝[>] 0, 0 < h := self_mem_nhdsWithin
  have hsmall : ∀ᶠ h : ℝ in 𝓝[>] 0, h < 1 - a :=
    (eventually_lt_nhds (show 0 < 1 - a from sub_pos.mpr ha.1.2)).filter_mono
      nhdsWithin_le_nhds
  obtain ⟨h, hp, hlt, step⟩ := (hpos.and (hsmall.and hs)).exists
  refine ⟨a, a+h, ha.1.1, by linarith, by linarith, ?_⟩
  simp only [smul_eq_mul, ← div_eq_inv_mul] at step
  rw [add_sub_cancel_left]
  exact sub_pos.mpr ((lt_div_iff₀ hp).mp step)

end CantorRoutes
end

/-! ## A potential controlling length on the open corridors -/

open Set Filter MeasureTheory OMA.S_mo_511452
open scoped Topology ENNReal NNReal
noncomputable section

namespace CantorRoutes

/-! A near-linear function of bounded local slope on the corridors. -/

variable {α M e K : ℝ}

def drive (M : ℝ) (x : Plane) := M * x 0 + x 1

def brake (α M : ℝ) (x : Plane) :=
  (traceLen α (x 0) - density α * x 0) +
    M * (traceLen α (x 1) - (1 - density α) * x 1)

def testFn (α M e : ℝ) (x : Plane) := drive M x + e * brake α M x

lemma planeDistSq (x y : Plane) :
    dist x y ^ 2 = (y 0 - x 0)^2 + (y 1 - x 1)^2 := by
  rw [dist_comm, dist_eq_norm, EuclideanSpace.norm_sq_eq, Fin.sum_univ_two]
  simp [Real.norm_eq_abs]

lemma planeCauchy (x y : Plane) {p q : ℝ}
    (hk : 0 ≤ K) (hp : p^2 + q^2 ≤ K^2) :
    p * (y 0 - x 0) + q * (y 1 - x 1) ≤ K * dist x y := by
  have b := mul_le_mul_of_nonneg_right hp (sq_nonneg (dist x y))
  rw [planeDistSq x y] at b
  refine le_trans (le_abs_self _) ((sq_le_sq₀ (abs_nonneg _)
      (mul_nonneg hk dist_nonneg)).mp ?_)
  rw [sq_abs, mul_pow, planeDistSq x y]
  linarith only [b, sq_nonneg (p * (y 1 - x 1) - q * (y 0 - x 0))]

lemma slopeCost (hm : 0 ≤ M) (he : 0 ≤ e)
    (hk : (M^2 + 1) * (1 + e^2) ≤ K^2) {p q : ℝ}
    (hp : -1 ≤ p ∧ p ≤ 1) (hq : -1 ≤ q ∧ q ≤ 1) (ht : p + q ≤ 0) :
    (M + e*p)^2 + (1 + e*M*q)^2 ≤ K^2 := by
  have a : p^2 ≤ 1 := by nlinarith
  have b : q^2 ≤ 1 := by nlinarith
  have c := mul_le_mul_of_nonneg_left a (sq_nonneg e)
  have d := mul_le_mul_of_nonneg_left b (mul_nonneg (sq_nonneg e) (sq_nonneg M))
  have g := mul_nonpos_of_nonneg_of_nonpos (mul_nonneg he hm) ht
  linarith only [hk, c, d, g]

lemma corridorCost (sf : SetFacts α) (hm : 0 ≤ M) (he : 0 ≤ e)
    (hk : 0 ≤ K) (hk' : (M^2 + 1) * (1 + e^2) ≤ K^2) (x y : Plane)
    (free : ∃ i, uIcc (x i) (y i) ⊆ (periodicCantor α)ᶜ) :
    testFn α M e y - testFn α M e x ≤ K * dist x y := by
  obtain ⟨r, hr, hr', dr, rz⟩ := traceSlope sf (x 0) (y 0)
  obtain ⟨s, hs, hs', ds, sz⟩ := traceSlope sf (x 1) (y 1)
  have sum : r + s ≤ 1 := by
    obtain ⟨i, hi⟩ := free
    fin_cases i
    · rw [rz hi, zero_add]
      exact hs'
    · rw [sz hi, add_zero]
      exact hr'
  obtain ⟨hd, hd'⟩ := densityBounds sf
  have step := planeCauchy x y hk (slopeCost (p := r - density α)
    (q := s - (1 - density α)) hm he hk' (by constructor <;> linarith)
    (by constructor <;> linarith) (by linarith))
  unfold testFn drive brake
  linarith only [step, congrArg (fun z : ℝ => e*z) dr,
    congrArg (fun z : ℝ => e*M*z) ds]


def arc (γ : ℝ → Plane) (a b : ℝ) := (eVariationOn γ (Icc a b)).toReal

lemma arcJoin (γ : ℝ → Plane) {a b c : ℝ} (ab : a ≤ b) (bc : b ≤ c)
    (fin : eVariationOn γ (Icc a c) < ⊤) :
    arc γ a b + arc γ b c = arc γ a c := by
  have eq : eVariationOn γ (Icc a b) + eVariationOn γ (Icc b c) =
      eVariationOn γ (Icc a c) := by
    simpa using eVariationOn.Icc_add_Icc γ ab bc (mem_univ b)
  have f1 := (eVariationOn.mono γ (Icc_subset_Icc le_rfl bc)).trans_lt fin
  have f2 := (eVariationOn.mono γ (Icc_subset_Icc ab le_rfl)).trans_lt fin
  unfold arc
  rw [← ENNReal.toReal_add f1.ne f2.ne, eq]

lemma distanceCost (γ : ℝ → Plane) {a b : ℝ} (ab : a ≤ b)
    (fin : eVariationOn γ (Icc a b) < ⊤) :
    dist (γ a) (γ b) ≤ arc γ a b := by
  have z := ENNReal.toReal_mono fin.ne
    (eVariationOn.edist_le γ (left_mem_Icc.mpr ab) (right_mem_Icc.mpr ab))
  rwa [edist_dist, ENNReal.toReal_ofReal dist_nonneg] at z

lemma pathCoord {γ : ℝ → Plane} {s : Set ℝ}
    (hc : ContinuousOn γ s) (i : Fin 2) :
    ContinuousOn (fun t => γ t i) s :=
  (PiLp.continuous_apply 2 (fun _ : Fin 2 => ℝ) i).comp_continuousOn hc

lemma testCost (sf : SetFacts α) (hm : 0 ≤ M) (he : 0 ≤ e)
    (hk : 0 ≤ K) (hk' : (M^2 + 1) * (1 + e^2) ≤ K^2)
    {a b : ℝ} (ab : a ≤ b) {γ : ℝ → Plane}
    (hc : ContinuousOn γ (Icc a b)) (corr : MapsTo γ (Icc a b) (corridors α))
    (fin : eVariationOn γ (Icc a b) < ⊤) :
    testFn α M e (γ b) - testFn α M e (γ a) ≤ K * arc γ a b := by
  let c (i : Fin 2) := {u : Icc a b | γ u i ∉ periodicCantor α}
  have op : ∀ i, IsOpen (c i) := fun i =>
    sf.closed.isOpen_compl.preimage
      (continuousOn_iff_continuous_domRestrict.mp (pathCoord hc i))
  have cov : univ ⊆ ⋃ i, c i := by
    intro t _
    exact mem_iUnion.mpr (corr t.property)
  obtain ⟨t, start, monoT, ⟨N, stop⟩, sub⟩ :=
    exists_monotone_Icc_subset_open_cover_Icc ab op cov
  have inductionBound (n : ℕ) :
      testFn α M e (γ (t n)) - testFn α M e (γ a) ≤ K * arc γ a (t n) := by
    induction n with
    | zero =>
      rw [start, sub_self]
      exact mul_nonneg hk ENNReal.toReal_nonneg
    | succ n ih =>
      have tt : (t n : ℝ) ≤ t (n+1) := monoT (Nat.le_succ n)
      obtain ⟨i, hi⟩ := sub n
      have inside : Icc (t n : ℝ) (t (n+1)) ⊆ Icc a b :=
        Icc_subset_Icc (t n).property.1 (t (n+1)).property.2
      have free : uIcc (γ (t n) i) (γ (t (n+1)) i) ⊆ (periodicCantor α)ᶜ := by
        intro z hz
        have hci := (pathCoord hc i).mono inside
        rw [← uIcc_of_le tt] at hci
        obtain ⟨v,hv,rfl⟩ := intermediate_value_uIcc hci hz
        rw [uIcc_of_le tt] at hv
        exact hi (a := ⟨v, inside hv⟩) ⟨hv.1, hv.2⟩
      have step := (corridorCost sf hm he hk hk' _ _ ⟨i,free⟩).trans
        (mul_le_mul_of_nonneg_left (distanceCost γ tt ((eVariationOn.mono γ inside).trans_lt fin)) hk)
      have join := arcJoin γ (t n).property.1 tt
        ((eVariationOn.mono γ (Icc_subset_Icc le_rfl (t (n+1)).property.2)).trans_lt fin)
      rw [← join, mul_add]
      linarith only [ih, step]
  simpa only [stop N le_rfl] using inductionBound N

end CantorRoutes
end

/-! ## Strict excess from repeated strip crossings -/

open Set Filter MeasureTheory OMA.S_mo_511452
open scoped Topology ENNReal NNReal
noncomputable section

namespace CantorRoutes

/-! Each crossing of the selected strip costs a definite amount in excess of
the straight projection. The path can cross the same strip many times. -/

variable {α M e K a b : ℝ} {γ : ℝ → Plane}

lemma basicCost (hk : 0 ≤ K) (hk' : M^2 + 1 ≤ K^2)
    {r s : ℝ} (rs : r ≤ s) (fin : eVariationOn γ (Icc r s) < ⊤) :
    drive M (γ s) - drive M (γ r) ≤ K * arc γ r s := by
  have v := planeCauchy (γ r) (γ s) (p := M) (q := 1) hk (by simpa using hk')
  unfold drive
  exact le_trans (by linarith only [v]) (mul_le_mul_of_nonneg_left (distanceCost γ rs fin) hk)

lemma stripGain (sf : SetFacts α)
    (gain : 3 ≤ M * (traceLen α b - traceLen α a - (1 - density α) * (b - a)))
    (j : ℕ) {x y : Plane} (hx : x 1 = a + j) (hy : y 1 = b + j) :
    1 ≤ brake α M y - brake α M x := by
  have H := traceShift sf a b (j : ℤ)
  simp only [Int.cast_natCast] at H
  have h := congrArg (fun w : ℝ => M*w) H
  unfold brake
  rw [hx, hy]
  linarith only [h, gain, (abs_le.mp (traceBound sf (x 0))).2, (abs_le.mp (traceBound sf (y 0))).1]

lemma countStrips (sf : SetFacts α)
    (ha : 0 < a) (hab : a < b) (hb : b < 1)
    (hm : 0 ≤ M) (he : 0 ≤ e)
    (gain : 3 ≤ M * (traceLen α b - traceLen α a - (1 - density α) * (b - a)))
    (hk : 0 ≤ K) (hk' : (M^2 + 1)*(1 + e^2) ≤ K^2)
    (hc : ContinuousOn γ (Icc 0 1)) (corr : MapsTo γ (Icc 0 1) (corridors α))
    (fin : eVariationOn γ (Icc 0 1) < ⊤)
    (zero : γ 0 = 0) (n : ℕ) {t : ℝ} (ht : t ∈ Icc (0 : ℝ) 1) (yt : γ t 1 = n) :
    drive M (γ t) - drive M (γ 0) + e * n ≤ K * arc γ 0 t := by
  have low : M^2 + 1 ≤ K^2 := by
    linarith only [hk', mul_nonneg (sq_nonneg M) (sq_nonneg e), sq_nonneg e]
  have subfin : ∀ {u v : ℝ}, 0 ≤ u → v ≤ 1 → eVariationOn γ (Icc u v) < ⊤ :=
    fun hu hv => (eVariationOn.mono γ (Icc_subset_Icc hu hv)).trans_lt fin
  have cross : ∀ {u v y : ℝ}, 0 ≤ u → u ≤ v → v ≤ 1 → γ u 1 ≤ y → y ≤ γ v 1 →
      ∃ r ∈ Icc u v, γ r 1 = y := by
    intro u v y hu huv hv l r
    exact intermediate_value_Icc huv ((pathCoord hc 1).mono (Icc_subset_Icc hu hv)) ⟨l,r⟩
  have yo : γ 0 1 = 0 := by simp [zero]
  induction n generalizing t with
  | zero =>
    simpa using basicCost hk low ht.1 (subfin le_rfl ht.2)
  | succ n ih =>
    rw [Nat.cast_succ] at yt ⊢
    obtain ⟨r, hr, yr⟩ := cross (y := n) le_rfl ht.1 ht.2
      (by rw [yo]; exact Nat.cast_nonneg _) (by linarith)
    obtain ⟨s, hs, ys⟩ := cross (y := a+n) hr.1 hr.2 ht.2 (by linarith) (by linarith)
    obtain ⟨u, hu, yu⟩ := cross (y := b+n) (hr.1.trans hs.1) hs.2 ht.2
      (by linarith) (by linarith)
    have rs := basicCost hk low hs.1 (subfin hr.1 (hs.2.trans ht.2))
    have xu := hr.1.trans (hs.1.trans hu.1)
    have ut := basicCost hk low hu.2 (subfin xu ht.2)
    have inside : Icc s u ⊆ Icc (0 : ℝ) 1 :=
      Icc_subset_Icc (hr.1.trans hs.1) (hu.2.trans ht.2)
    have su := testCost sf hm he hk hk' hu.1 (hc.mono inside)
      (fun _ hx => corr (inside hx)) ((eVariationOn.mono γ inside).trans_lt fin)
    have sg := mul_le_mul_of_nonneg_left (stripGain sf gain n ys yu) he
    have old := ih ⟨hr.1, hr.2.trans ht.2⟩ yr
    unfold testFn at su
    rw [← arcJoin γ xu hu.2 (subfin le_rfl ht.2),
        ← arcJoin γ (hr.1.trans hs.1) hu.1 (subfin le_rfl (hu.2.trans ht.2)),
        ← arcJoin γ hr.1 hs.1 (subfin le_rfl (hs.2.trans ht.2))]
    linarith only [su, sg, old, rs, ut]


theorem obstruction (h : 0 < α) (sf : SetFacts α) (u : Plane → ℝ)
    (hu : EqOn u (intrinsicRadius α) (corridors α))
    (ok : ∀ x, lattice x → (lengths α x).Nonempty) : Obstruction u := by
  obtain ⟨a, b, ha, hab, hb, hδ⟩ := denseStrip sf
  obtain ⟨m, hm⟩ := exists_nat_gt
    (3 / (traceLen α b - traceLen α a - (1 - density α) * (b - a)))
  let M := (m : ℝ)
  let e := (M^2 + 1)⁻¹
  let K := Real.sqrt (M^2 + 1 + e)
  have he : 0 < e := by unfold e; positivity
  have hk : 0 < K := by unfold K; positivity
  have hks : K^2 = M^2 + 1 + e := Real.sq_sqrt (by positivity)
  have hk' : (M^2 + 1) * (1 + e^2) ≤ K^2 := by
    have heq : (M^2 + 1)*e = 1 := mul_inv_cancel₀ (by positivity)
    rw [hks, mul_add, mul_one, pow_two e, ← mul_assoc, heq, one_mul]
  have z : lattice (pt M 1) := by
    intro i
    fin_cases i
    · exact ⟨m, by simp [pt, M]⟩
    · exact ⟨1, by simp [pt]⟩
  refine ⟨pt M 1, K, z, ?_, ?_⟩
  · apply (Real.lt_sqrt (norm_nonneg _)).mpr
    rw [EuclideanSpace.norm_sq_eq, Fin.sum_univ_two]
    have eq : ‖pt M 1 0‖ ^ 2 + ‖pt M 1 1‖ ^ 2 = M^2+1 := by simp [pt]
    linarith
  intro n
  have zn : lattice (n • pt M 1) := by
    intro i
    obtain ⟨j,hj⟩ := z i
    exact ⟨n*j, by rw [PiLp.smul_apply, hj]; simp⟩
  have mem : n • pt M 1 ∈ corridors α := by
    refine ⟨1, ?_⟩
    have z0 := sf.gap 0 (by rw [abs_zero]; positivity)
    have z1 := mt (sf.shift 0 (n : ℤ)).mp z0
    simpa [pt] using z1
  rw [hu mem]
  apply le_csInf (ok _ zn)
  rintro r ⟨γ,hc,corr,h0,h1,fin,rfl⟩
  have y1 : γ 1 1 = n := by simp [h1,pt]
  have cost := countStrips sf ha hab hb (M := M) (Nat.cast_nonneg m) he.le
    ((div_lt_iff₀ hδ).mp hm).le hk.le hk' hc corr fin h0 n (right_mem_Icc.mpr zero_le_one) y1
  have d0 : drive M (γ 0) = 0 := by simp [drive, h0]
  have d1 : drive M (γ 1) = M*((n:ℝ)*M) + n := by simp [h1, pt, drive]
  rw [d0, d1] at cost
  apply le_of_mul_le_mul_left _ hk
  unfold arc at cost
  linarith only [cost, congrArg (fun z : ℝ => n*z) hks]

end CantorRoutes
end

/-! ## The limit along arbitrary real rays -/

open Set Filter MeasureTheory OMA.S_mo_511452
open scoped Topology ENNReal NNReal
noncomputable section

namespace CantorRoutes

/- Pass from subadditivity on the lattice to an asymptotic norm along real rays. -/

lemma close_lattice (x : Plane) : ∃ z, lattice z ∧ dist x z ≤ 2 := by
  let z : Plane := WithLp.toLp 2 (fun i => (⌊x i⌋ : ℝ))
  refine ⟨z, fun i => ⟨⌊x i⌋, rfl⟩, ?_⟩
  have hb (i : Fin 2) : ‖(x - z) i‖ ^ 2 ≤ 1 := by
    change ‖x i - ↑⌊x i⌋‖ ^ 2 ≤ 1
    rw [Real.norm_eq_abs, sq_abs]
    have ha := Int.floor_le (x i)
    have hc := Int.lt_floor_add_one (x i)
    nlinarith [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hc.le)]
  rw [dist_eq_norm]
  have hs : ‖x - z‖ ^ 2 ≤ 2 := by
    rw [EuclideanSpace.norm_sq_eq, Fin.sum_univ_two]
    linarith [hb 0, hb 1]
  nlinarith

lemma coarse_sub {u : Plane → ℝ} (p : Profile u) {L : ℝ≥0} (hl : LipschitzWith L u)
    (x y : Plane) : u (x + y) ≤ u x + u y + 8 * L := by
  obtain ⟨a, ha, da⟩ := close_lattice x
  obtain ⟨b, hb, db⟩ := close_lattice y
  have step (x y : Plane) {r : ℝ} (h : dist x y ≤ r) : u x - u y ≤ L * r := by
    refine (le_abs_self _).trans ?_
    rw [← Real.dist_eq]
    exact (hl.dist_le_mul x y).trans (mul_le_mul_of_nonneg_left h L.coe_nonneg)
  have hc : dist (x + y) (a + b) ≤ 4 := (dist_add_add_le _ _ _ _).trans (by linarith)
  rw [dist_comm] at da db
  linarith [step (x + y) (a + b) hc, p.sub a b ha hb, step a x da, step b y db]

lemma stable_nat {u : Plane → ℝ} (p : Profile u) (x : Plane) :
    ∃ r : ℝ, Tendsto (fun n : ℕ => u (n • x) / n) atTop (𝓝 r) := by
  obtain ⟨L, hl⟩ := p.lip
  let g (n : ℕ) := u (n • x) + 8 * L
  have s : Subadditive g := by
    intro m n
    unfold g
    rw [add_smul]
    linarith [coarse_sub p hl (m • x) (n • x)]
  have b : BddBelow (range fun n => g n / n) := by
    refine ⟨0, ?_⟩
    rintro _ ⟨n, rfl⟩
    have hu := (norm_nonneg _).trans (p.lower (n • x))
    unfold g
    positivity
  have h : Tendsto (fun n : ℕ => 8 * (L : ℝ) / n) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop tendsto_natCast_atTop_atTop
  refine ⟨s.lim, ?_⟩
  simpa only [g, add_div, add_sub_cancel_right, sub_zero] using (s.tendsto_lim b).sub h


lemma ray_limit {u : Plane → ℝ} (p : Profile u) {x : Plane} {r : ℝ}
    (h : Tendsto (fun n : ℕ => u (n • x) / n) atTop (𝓝 r)) :
    Tendsto (fun t : ℝ => u (t • x) / t) atTop (𝓝 r) := by
  obtain ⟨L, hl⟩ := p.lip
  have hh : Tendsto (fun t : ℝ => u (⌊t⌋₊ • x) / t) atTop (𝓝 r) := by
    have hh := (h.comp (tendsto_nat_floor_atTop (α := ℝ))).mul
      (tendsto_nat_floor_div_atTop (R := ℝ))
    rw [mul_one] at hh
    refine hh.congr' ?_
    filter_upwards [eventually_ge_atTop (1 : ℝ)] with t ht
    have hn : 0 < (⌊t⌋₊ : ℝ) := by exact_mod_cast (Nat.one_le_floor_iff t).mpr ht
    exact div_mul_div_cancel₀ hn.ne'
  apply hh.congr_dist
  have hzero : Tendsto (fun t : ℝ => L * ‖x‖ / t) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop tendsto_id
  refine squeeze_zero' (Eventually.of_forall fun _ => dist_nonneg) ?_ hzero
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
  rw [Real.dist_eq, ← sub_div, abs_div, abs_of_pos ht, ← Real.dist_eq]
  apply div_le_div_of_nonneg_right _ ht.le
  refine (hl.dist_le_mul _ _).trans (mul_le_mul_of_nonneg_left ?_ L.coe_nonneg)
  rw [← Nat.cast_smul_eq_nsmul ℝ, dist_comm, dist_eq_norm, ← sub_smul, norm_smul,
    Real.norm_eq_abs, abs_of_nonneg (sub_nonneg.mpr (Nat.floor_le ht.le))]
  exact mul_le_of_le_one_left (norm_nonneg _) (by linarith [Nat.lt_floor_add_one t])

lemma stable_lattice {u : Plane → ℝ} (p : Profile u) (x : Plane) (hx : lattice x) (n : ℕ) :
    u (n • x) ≤ n * u x := by
  induction n with
  | zero => simpa using p.upper 0
  | succ n ih =>
    have hn : lattice (n • x) := by
      intro i
      obtain ⟨j, hj⟩ := hx i
      refine ⟨(n : ℤ) * j, ?_⟩
      change n • x i = _
      simp [nsmul_eq_mul, hj]
    rw [succ_nsmul, Nat.cast_succ, add_mul, one_mul]
    exact (p.sub _ _ hn hx).trans (add_le_add_left ih _)


theorem stable {u : Plane → ℝ} (p : Profile u) (o : Obstruction u) :
    ∃ v : Plane → ℝ, Continuous v ∧ (∀ x, ‖x‖ ≤ v x) ∧ (∀ x, v x ≤ |x 0| + |x 1|) ∧
      (∀ (c : ℝ), 0 ≤ c → ∀ x, v (c • x) = c * v x) ∧ v (pt 1 1) < 2 ∧
      (∃ x, ‖x‖ < v x) ∧ (∀ x, Tendsto (fun t : ℝ => u (t • x) / t) atTop (𝓝 (v x))) := by
  choose v hn using stable_nat p
  have ht := fun x => ray_limit p (hn x)
  obtain ⟨L, hl⟩ := p.lip
  have hlip : LipschitzWith L v := by
    refine LipschitzWith.of_dist_le_mul fun x y =>
      le_of_tendsto_of_tendsto ((ht x).dist (ht y)) tendsto_const_nhds ?_
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with t h
    rw [Real.dist_eq, ← sub_div, abs_div, abs_of_pos h, ← Real.dist_eq, div_le_iff₀ h]
    refine (hl.dist_le_mul _ _).trans ?_
    rw [dist_smul₀, Real.norm_eq_abs, abs_of_pos h]
    exact le_of_eq (by ring)
  have hlo (x : Plane) : ‖x‖ ≤ v x := by
    refine le_of_tendsto_of_tendsto tendsto_const_nhds (ht x) ?_
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with t h
    rw [le_div_iff₀ h, mul_comm]
    simpa only [norm_smul, Real.norm_eq_abs, abs_of_pos h] using p.lower (t • x)
  have hhi (x : Plane) : v x ≤ |x 0| + |x 1| := by
    refine le_of_tendsto_of_tendsto (ht x) tendsto_const_nhds ?_
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with t h
    rw [div_le_iff₀ h]
    refine (p.upper _).trans ?_
    change |t * x 0| + |t * x 1| ≤ _
    rw [abs_mul, abs_mul, abs_of_pos h]
    exact le_of_eq (by ring)
  refine ⟨v, hlip.continuous, hlo, hhi, ?_, ?_, ?_, ht⟩
  · intro c hc x
    rcases hc.eq_or_lt with he|hc
    · have hzero : v 0 = 0 := le_antisymm (by simpa using hhi 0) (by simpa using hlo 0)
      simp [← he, hzero]
    have hmul := ((ht x).comp (tendsto_id.atTop_mul_const hc)).const_mul c
    refine tendsto_nhds_unique (ht _) (hmul.congr' ?_)
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with t h
    change c * (u ((t * c) • x) / (t * c)) = _
    rw [smul_smul]
    field_simp
  · have hd : lattice (pt 1 1) := by
      intro i
      refine ⟨1, ?_⟩
      fin_cases i <;> simp [pt]
    refine lt_of_le_of_lt (le_of_tendsto_of_tendsto (hn _) tendsto_const_nhds ?_) p.shortcut
    filter_upwards [eventually_gt_atTop (0 : ℕ)] with n h
    rw [div_le_iff₀ (by positivity : 0 < (n : ℝ)), mul_comm]
    exact stable_lattice p _ hd n
  · obtain ⟨x, c, _, hx, hc⟩ := o
    refine ⟨x, hx.trans_le (le_of_tendsto_of_tendsto tendsto_const_nhds (hn _) ?_)⟩
    filter_upwards [eventually_gt_atTop (0 : ℕ)] with n h
    rw [le_div_iff₀ (by positivity : 0 < (n : ℝ)), mul_comm]
    exact hc n

end CantorRoutes
end

/-! ## Strict inclusions and strict volume inequalities -/

open Set MeasureTheory OMA.S_mo_511452
open scoped ENNReal
noncomputable section

namespace CantorRoutes

private def taxicab (x : Plane) : ℝ := |x 0| + |x 1|

/-- The linear map (x,y) ↦ (x + y, x - y) carries the diamond onto a square. -/
private lemma diamond_volume :
    volume {x : Plane | taxicab x ≤ 1} = ENNReal.ofReal 2 := by
  let A : Matrix (Fin 2) (Fin 2) ℝ := !![1, 1; 1, -1]
  let S : Set (Fin 2 → ℝ) := Icc (fun _ => -1) (fun _ => 1)
  have hdet : LinearMap.det A.toLin' = -2 := by
    norm_num [A, LinearMap.det_toLin', Matrix.det_fin_two]
  have hS : MeasurableSet (A.toLin' ⁻¹' S) :=
    A.toLin'.continuous_of_finiteDimensional.measurable measurableSet_Icc
  have heq : {x : Plane | taxicab x ≤ 1} = WithLp.ofLp ⁻¹' (A.toLin' ⁻¹' S) := by
    ext x
    simp only [taxicab, mem_ofPred_eq, mem_preimage, S, mem_Icc, Pi.le_def,
      Fin.forall_fin_two, Matrix.toLin'_apply, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
    simp [A]
    rcases le_total 0 (x 0) with h | h <;> rcases le_total 0 (x 1) with k | k <;>
      simp only [abs_of_nonneg, abs_of_nonpos, h, k] <;> constructor
      <;> intro hx <;> repeat' first | constructor | linarith
  rw [heq, (PiLp.volume_preserving_ofLp _).measure_preimage hS.nullMeasurableSet,
    Measure.addHaar_preimage_linearMap volume (show LinearMap.det A.toLin' ≠ 0 by
      rw [hdet]; norm_num), hdet]
  unfold S
  rw [Real.volume_Icc_pi, Fin.prod_univ_two, ← ENNReal.ofReal_mul (by norm_num),
    ← ENNReal.ofReal_mul (by norm_num)]
  norm_num

/-- Rescale a point of strict inequality so that the level 1 separates the values.
The resulting strict inequalities hold on an open set of positive measure. -/
private lemma strict_sublevel {f g : Plane → ℝ}
    (hf : Continuous f) (hg : Continuous g) (hfg : ∀ x, f x ≤ g x)
    (sf : ∀ (c : ℝ), 0 ≤ c → ∀ x, f (c • x) = c * f x)
    (sg : ∀ (c : ℝ), 0 ≤ c → ∀ x, g (c • x) = c * g x)
    (hstrict : ∃ x, 0 ≤ f x ∧ f x < g x) (hfin : volume {x | g x ≤ 1} ≠ ∞) :
    volume {x | g x ≤ 1} < volume {x | f x ≤ 1} := by
  let U := {x | f x < 1} ∩ {x | 1 < g x}
  have ho : IsOpen U := (isOpen_lt hf continuous_const).inter (isOpen_lt continuous_const hg)
  have hpos : 0 < volume U := by
    obtain ⟨x, hx, hlt⟩ := hstrict
    obtain ⟨a, ha, hb⟩ := exists_between hlt
    have ha' := hx.trans_lt ha
    apply ho.measure_pos volume
    refine ⟨a⁻¹ • x, ?_, ?_⟩
    · change f (a⁻¹ • x) < 1
      rwa [sf _ (by positivity), inv_mul_lt_iff₀ ha', mul_one]
    · change 1 < g (a⁻¹ • x)
      rwa [sg _ (by positivity), lt_inv_mul_iff₀ ha', mul_one]
  have hd : Disjoint {x | g x ≤ 1} U :=
    Set.disjoint_left.mpr fun x hx hu => (show g x ≤ 1 from hx).not_gt hu.2
  have hs : {x | g x ≤ 1} ∪ U ⊆ {x | f x ≤ 1} :=
    union_subset (fun x hx => (hfg x).trans hx) (fun x hx => (show f x < 1 from hx.1).le)
  exact (ENNReal.lt_add_right hfin hpos.ne').trans_le
    ((measure_union hd ho.measurableSet).symm.le.trans (measure_mono hs))

theorem strictVolume (v : Plane → ℝ) (hv : Continuous v)
    (lo : ∀ x, ‖x‖ ≤ v x) (hi : ∀ x, v x ≤ |x 0| + |x 1|)
    (scale : ∀ (c : ℝ), 0 ≤ c → ∀ x, v (c • x) = c * v x)
    (short : v (pt 1 1) < 2) (long : ∃ x, ‖x‖ < v x) :
    2 / Real.pi < (volume {x | v x ≤ 1}).toReal / (volume (Metric.ball (0 : Plane) 1)).toReal ∧
    (volume {x | v x ≤ 1}).toReal / (volume (Metric.ball (0 : Plane) 1)).toReal < 1 := by
  have hdisk : volume {x : Plane | ‖x‖ ≤ 1} = ENNReal.ofReal Real.pi := by
    have heq : {x : Plane | ‖x‖ ≤ 1} = Metric.closedBall (0 : Plane) 1 := by
      ext x
      simp [Metric.mem_closedBall]
    rw [heq, EuclideanSpace.volume_closedBall_fin_two]
    simp
  have hfin : volume {x | v x ≤ 1} ≠ ∞ := by
    have hs : {x | v x ≤ 1} ⊆ {x : Plane | ‖x‖ ≤ 1} := fun x hx => (lo x).trans hx
    exact ne_top_of_le_ne_top (hdisk ▸ ENNReal.ofReal_ne_top) (measure_mono hs)
  have hsmall : ENNReal.ofReal 2 < volume {x | v x ≤ 1} := by
    rw [← diamond_volume]
    refine strict_sublevel (g := taxicab) hv ?_ hi scale ?_ ?_ ?_
    · unfold taxicab
      fun_prop
    · intro c hc x
      simp only [taxicab, PiLp.smul_apply, smul_eq_mul, abs_mul, abs_of_nonneg hc, mul_add]
    · refine ⟨pt 1 1, (norm_nonneg _).trans (lo _), ?_⟩
      simpa [taxicab, pt, one_add_one_eq_two] using short
    · rw [diamond_volume]
      exact ENNReal.ofReal_ne_top
  have hlarge : volume {x | v x ≤ 1} < ENNReal.ofReal Real.pi := by
    rw [← hdisk]
    refine strict_sublevel continuous_norm hv lo ?_ scale ?_ hfin
    · intro c hc x
      rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg hc]
    · obtain ⟨x, hx⟩ := long
      exact ⟨x, norm_nonneg _, hx⟩
  rw [EuclideanSpace.volume_ball_fin_two, ENNReal.ofReal_one, one_pow, one_mul,
    ENNReal.toReal_ofReal Real.pi_pos.le, div_lt_div_iff_of_pos_right Real.pi_pos,
    div_lt_one Real.pi_pos]
  constructor
  · simpa only [ENNReal.toReal_ofReal (by norm_num : (0 : ℝ) ≤ 2)] using
      (ENNReal.toReal_lt_toReal ENNReal.ofReal_ne_top hfin).mpr hsmall
  · simpa only [ENNReal.toReal_ofReal Real.pi_pos.le] using
      (ENNReal.toReal_lt_toReal hfin ENNReal.ofReal_ne_top).mpr hlarge

end CantorRoutes
end

/-! ## Zero area of the limiting level and convergence in measure -/

open Set Filter MeasureTheory OMA.S_mo_511452
open scoped ENNReal Topology Pointwise
noncomputable section

namespace CantorRoutes
namespace UnitSublevel

lemma finite_volume {v : Plane → ℝ} (lv : ∀ x, ‖x‖ ≤ v x) :
    volume {x | v x ≤ 1} ≠ ⊤ :=
  measure_ne_top_of_subset
    (fun x hx => mem_closedBall_zero_iff.mpr ((lv x).trans hx))
    measure_closedBall_lt_top.ne

/-- Dilations by factors below one send the closed sublevel into the strict
sublevel. Their volumes tend to the full volume as the factor increases to one. -/
lemma level_null {v : Plane → ℝ} (hv : Continuous v) (lv : ∀ x, ‖x‖ ≤ v x)
    (scale : ∀ (c : ℝ), 0 ≤ c → ∀ x, v (c • x) = c * v x) :
    ∀ᵐ x ∂volume, v x ≠ 1 := by
  let K := {x | v x ≤ 1}
  let U := {x | v x < 1}
  have hUK : U ⊆ K := fun x hx => le_of_lt (show v x < 1 from hx)
  have hK : volume K ≠ ⊤ := finite_volume lv
  have hU : volume U ≠ ⊤ := measure_ne_top_of_subset hUK hK
  have hm : MeasurableSet U := measurableSet_lt hv.measurable measurable_const
  have hs : ∀ᶠ (r : ℝ) in 𝓝[<] 1,
      ENNReal.ofReal (r ^ Module.finrank ℝ Plane) * volume K ≤ volume U := by
    filter_upwards [eventually_mem_nhdsWithin,
      eventually_nhdsWithin_of_eventually_nhds (lt_mem_nhds (zero_lt_one : (0 : ℝ) < 1))]
      with r hr hpos
    rw [← Measure.addHaar_smul_of_nonneg volume hpos.le]
    apply measure_mono
    rintro _ ⟨x, hx, rfl⟩
    change v (r • x) < 1
    rw [scale r hpos.le]
    exact (mul_le_of_le_one_right hpos.le hx).trans_lt hr
  have hvol : volume K ≤ volume U := by
    refine le_of_tendsto ?_ hs
    refine (((ENNReal.continuous_mul_const hK).comp
      (ENNReal.continuous_ofReal.comp (continuous_pow _))).tendsto' _ _ ?_).mono_left
        nhdsWithin_le_nhds
    simp
  rw [ae_iff]
  refine measure_mono_null (t := K \ U) ?_ ?_
  · intro x hx
    have hx' : v x = 1 := not_not.mp hx
    exact ⟨hx'.le, hx'.not_lt⟩
  · rw [measure_sdiff hUK hm.nullMeasurableSet hU, tsub_eq_zero_iff_le]
    exact hvol

/-- Dominated convergence for sublevels that eventually lie in a fixed unit ball. -/
lemma volume_limit (A : ℝ → Set Plane) (K : Set Plane) (hm : ∀ t, MeasurableSet (A t))
    (hk : MeasurableSet K) (hb : ∀ᶠ t in atTop, A t ⊆ Metric.closedBall 0 1)
    (ha : ∀ᵐ x ∂volume, ∀ᶠ t in atTop, x ∈ A t ↔ x ∈ K) :
    Tendsto (fun t => volume (A t)) atTop (𝓝 (volume K)) := by
  simp_rw [← lintegral_indicator_one hk, ← lintegral_indicator_one (hm _)]
  refine tendsto_lintegral_filter_of_dominated_convergence
    ((Metric.closedBall 0 1).indicator (1 : Plane → ℝ≥0∞)) ?_ ?_ ?_ ?_
  · exact Eventually.of_forall fun t => Measurable.indicator measurable_const (hm t)
  · filter_upwards [hb] with t ht
    exact ae_of_all _ (indicator_le_indicator_of_subset ht zero_le_one)
  · rw [lintegral_indicator_one measurableSet_closedBall]
    exact measure_closedBall_lt_top.ne
  · simpa only [Pi.one_def, tendsto_indicator_const_apply_iff_eventually] using ha

end UnitSublevel

open UnitSublevel in
theorem ratio (u v : Plane → ℝ) (hu : Continuous u) (hv : Continuous v)
    (lo : ∀ x, ‖x‖ ≤ u x) (lv : ∀ x, ‖x‖ ≤ v x)
    (scale : ∀ (c : ℝ), 0 ≤ c → ∀ x, v (c • x) = c * v x)
    (lim : ∀ x, Tendsto (fun t : ℝ => u (t • x) / t) atTop (𝓝 (v x))) :
    Tendsto (fun t : ℝ => (volume {x | u x ≤ t}).toReal /
      (volume (Metric.ball (0 : Plane) t)).toReal) atTop
      (𝓝 ((volume {x | v x ≤ 1}).toReal / (volume (Metric.ball (0 : Plane) 1)).toReal)) := by
  let A (t : ℝ) := {x | u (t • x) ≤ t}
  let K := {x | v x ≤ 1}
  have hm (t : ℝ) : MeasurableSet (A t) :=
    measurableSet_le (show Continuous (fun x => u (t • x)) by fun_prop).measurable measurable_const
  have hk : MeasurableSet K := measurableSet_le hv.measurable measurable_const
  have hb : ∀ᶠ t in atTop, A t ⊆ Metric.closedBall 0 1 := by
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
    intro x hx
    have h := (lo (t • x)).trans hx
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos ht] at h
    exact mem_closedBall_zero_iff.mpr ((mul_le_mul_iff_right₀ ht).mp (by rwa [mul_one]))
  have ha : ∀ᵐ x ∂volume, ∀ᶠ t in atTop, x ∈ A t ↔ x ∈ K := by
    filter_upwards [level_null hv lv scale] with x hx
    rcases hx.lt_or_gt with h | h
    · filter_upwards [(lim x).eventually_lt_const h, eventually_gt_atTop (0 : ℝ)] with t h' ht
      exact iff_of_true ((div_le_one ht).mp h'.le) h.le
    · filter_upwards [(lim x).eventually_const_lt h, eventually_gt_atTop (0 : ℝ)] with t h' ht
      exact iff_of_false (fun hle => h'.not_ge ((div_le_one ht).mpr hle)) h.not_ge
  have htend := (ENNReal.tendsto_toReal (finite_volume lv)).comp (volume_limit A K hm hk hb ha)
  refine (htend.div_const _).congr' ?_
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
  have he : t • A t = {x | u x ≤ t} :=
    image_preimage_eq (f := fun x : Plane => t • x) {x | u x ≤ t} fun x => ⟨t⁻¹ • x, smul_inv_smul₀ ht.ne' x⟩
  change (volume (A t)).toReal / _ = _
  rw [← he, Measure.addHaar_smul_of_nonneg volume ht.le,
    Measure.addHaar_ball_of_pos volume (0 : Plane) ht, ENNReal.toReal_mul,
    ENNReal.toReal_mul, ENNReal.toReal_ofReal (pow_nonneg ht.le _),
    mul_div_mul_left _ _ (pow_ne_zero _ ht.ne')]

end CantorRoutes
end

/-! ## Assembly -/

open Set Filter MeasureTheory OMA.S_mo_511452 CantorRoutes
open scoped Topology ENNReal NNReal

theorem OMA.solution :
    ∀ α : ℝ, 0 < α → α < 1 / 3 →
      ∃ (u : Plane → ℝ) (L : NNReal), LipschitzWith L u ∧
        EqOn u (intrinsicRadius α) (corridors α) ∧
        ∃ c : ℝ, 2 / Real.pi < c ∧ c < 1 ∧
          Tendsto (fun t : ℝ => (volume {x | u x ≤ t}).toReal /
            (volume (Metric.ball (0 : Plane) t)).toReal) atTop (𝓝 c) := by
  intro α h h'
  have sf := setFacts h h'
  obtain ⟨u, p, hu, ok⟩ := geometry h h' sf
  have o := obstruction h sf u hu ok
  obtain ⟨v, hv, lo, hi, scale, short, long, lim⟩ := stable p o
  obtain ⟨hl, hr⟩ := strictVolume v hv lo hi scale short long
  obtain ⟨L, hL⟩ := p.lip
  exact ⟨u, L, hL, hu, _, hl, hr, ratio u v hL.continuous hv p.lower lo scale lim⟩
