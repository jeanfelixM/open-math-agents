import Mathlib.NumberTheory.Divisors

/- A kernel-checkable obstruction for searches on Erdős problem 647. -/
namespace Erdos647Search

/-- Every divisor of d gives two distinct divisors of d*t when t > d. -/
theorem doubling (d t : ℕ) (hd : 0 < d) (hlt : d < t) :
    2 * d.divisors.card ≤ (d * t).divisors.card := by
  have ht : 0 < t := lt_trans hd hlt
  have hn : d * t ≠ 0 := Nat.ne_of_gt (Nat.mul_pos hd ht)
  let large := d.divisors.image (fun a => t * a)
  have disjoint : Disjoint d.divisors large := by
    rw [Finset.disjoint_left]
    intro a ha hb
    obtain ⟨b, hb', rfl⟩ := Finset.mem_image.mp hb
    have hsmall := Nat.divisor_le ha
    have hlarge : t ≤ t * b := by
      simpa using Nat.mul_le_mul_left t (Nat.pos_of_mem_divisors hb')
    omega
  have incl : d.divisors ∪ large ⊆ (d * t).divisors := by
    intro a ha
    rcases Finset.mem_union.mp ha with h | h
    · exact Nat.divisors_subset_of_dvd hn (dvd_mul_right d t) h
    · obtain ⟨b, hb, rfl⟩ := Finset.mem_image.mp h
      exact Nat.mem_divisors.mpr ⟨by
        simpa [Nat.mul_comm] using Nat.mul_dvd_mul_left t (Nat.dvd_of_mem_divisors hb), hn⟩
  have card : large.card = d.divisors.card :=
    Finset.card_image_of_injective _ (fun _ _ h => Nat.eq_of_mul_eq_mul_left ht h)
  have h := Finset.card_le_card incl
  rw [Finset.card_union_of_disjoint disjoint, card] at h
  omega

/-- This is the strict exclusion condition used for a single offset k. -/
theorem rejects (d t k : ℕ) (hd : 0 < d) (hlt : d < t)
    (hcount : k + 2 < 2 * d.divisors.card) :
    d * t + k + 2 < d * t + (d * t).divisors.card := by
  have := doubling d t hd hlt
  omega

end Erdos647Search

#print axioms Erdos647Search.rejects
