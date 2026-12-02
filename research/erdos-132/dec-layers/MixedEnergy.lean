import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Finset.Card

/-!
# A finite counting bound for mixed distance energy

An edge has a label (for example its squared distance) and a type (for example
the unordered pair of radii of its endpoints). Partners are ordered: the outer
summation chooses the first edge, and its fiber counts second edges. All
multiplicities are always taken over the full edge set.
-/

namespace MixedEnergy

open Finset

variable {Edge Label Kind : Type*} [DecidableEq Label] [DecidableEq Kind]

def fiber (E : Finset Edge) (label : Edge → Label) (d : Label) : Finset Edge :=
  E.filter fun e => label e = d

def samePartners (E : Finset Edge) (label : Edge → Label) (kind : Edge → Kind)
    (e : Edge) : ℕ :=
  ((fiber E label (label e)).filter fun f => kind f = kind e).card

def foreignPartners (E : Finset Edge) (label : Edge → Label) (kind : Edge → Kind)
    (e : Edge) : ℕ :=
  ((fiber E label (label e)).filter fun f => ¬kind f = kind e).card

def energy (E : Finset Edge) (label : Edge → Label) (kind : Edge → Kind) : ℕ :=
  ∑ e ∈ E, foreignPartners E label kind e

def heavyCandidates (E C : Finset Edge) (label : Edge → Label) (b : ℕ) : Finset Edge :=
  C.filter fun e => 2 * b < (fiber E label (label e)).card

/-- Realized light labels occurring in the candidate sample, with full multiplicity. -/
def lightLabels (E C : Finset Edge) (label : Edge → Label) (b : ℕ) : Finset Label :=
  (C.image label).filter fun d => (fiber E label d).card ≤ 2 * b

/-- The strict heavy threshold gives at least b+1 foreign partners per heavy candidate. -/
theorem heavy_charge_succ (E C : Finset Edge) (hCE : C ⊆ E)
    (label : Edge → Label) (kind : Edge → Kind) (b : ℕ)
    (hcap : ∀ e ∈ C, samePartners E label kind e ≤ b) :
    (b + 1) * (heavyCandidates E C label b).card ≤ energy E label kind := by
  have hsub : heavyCandidates E C label b ⊆ E :=
    (Finset.filter_subset _ C).trans hCE
  calc
    (b + 1) * (heavyCandidates E C label b).card =
        ∑ _e ∈ heavyCandidates E C label b, (b + 1) := by simp [Nat.mul_comm]
    _ ≤ ∑ e ∈ heavyCandidates E C label b, foreignPartners E label kind e := by
      apply Finset.sum_le_sum
      intro e he
      obtain ⟨heC, hheavy⟩ := Finset.mem_filter.mp he
      have hsum : samePartners E label kind e + foreignPartners E label kind e =
          (fiber E label (label e)).card :=
        Finset.card_filter_add_card_filter_not (fun f => kind f = kind e)
      have hs := hcap e heC
      omega
    _ ≤ energy E label kind :=
      Finset.sum_le_sum_of_subset_of_nonneg hsub fun _ _ _ => Nat.zero_le _

theorem heavy_charge (E C : Finset Edge) (hCE : C ⊆ E)
    (label : Edge → Label) (kind : Edge → Kind) (b : ℕ)
    (hcap : ∀ e ∈ C, samePartners E label kind e ≤ b) :
    b * (heavyCandidates E C label b).card ≤ energy E label kind :=
  (Nat.mul_le_mul_right _ (Nat.le_succ b)).trans (heavy_charge_succ E C hCE label kind b hcap)

/-- A light label accounts for at most 2b candidates, including when b is zero. -/
theorem candidate_count (E C : Finset Edge) (hCE : C ⊆ E) (label : Edge → Label)
    (b : ℕ) :
    C.card ≤ 2 * b * (lightLabels E C label b).card +
      (heavyCandidates E C label b).card := by
  let low := C.filter fun e => ¬ 2 * b < (fiber E label (label e)).card
  have hlow : low.card ≤ 2 * b * (lightLabels E C label b).card := by
    apply Finset.card_le_mul_card_image_of_maps_to (f := label)
    · intro e he
      obtain ⟨heC, hsmall⟩ := Finset.mem_filter.mp he
      exact Finset.mem_filter.mpr ⟨Finset.mem_image_of_mem label heC, Nat.le_of_not_gt hsmall⟩
    · intro d hd
      apply (Finset.card_le_card ?_).trans (Finset.mem_filter.mp hd).2
      intro e he
      obtain ⟨heLow, heLabel⟩ := Finset.mem_filter.mp he
      exact Finset.mem_filter.mpr ⟨hCE (Finset.mem_filter.mp heLow).1, heLabel⟩
  have hsplit : (heavyCandidates E C label b).card + low.card = C.card :=
    Finset.card_filter_add_card_filter_not (fun e => 2 * b < (fiber E label (label e)).card)
  omega

/-- Combined bound retaining only the number of light labels and the global mixed energy. -/
theorem candidate_count_with_energy (E C : Finset Edge) (hCE : C ⊆ E)
    (label : Edge → Label) (kind : Edge → Kind) (b : ℕ)
    (hcap : ∀ e ∈ C, samePartners E label kind e ≤ b) :
    (b + 1) * C.card ≤ (b + 1) * (2 * b * (lightLabels E C label b).card) +
      energy E label kind := by
  have h := Nat.mul_le_mul_left (b + 1) (candidate_count E C hCE label b)
  rw [Nat.mul_add] at h
  exact h.trans (Nat.add_le_add_left (heavy_charge_succ E C hCE label kind b hcap) _)

#print axioms heavy_charge_succ
#print axioms heavy_charge
#print axioms candidate_count
#print axioms candidate_count_with_energy

end MixedEnergy
