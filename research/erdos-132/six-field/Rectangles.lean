import Mathlib.Tactic

/- The two steps of the signed-area extremal bound: distinct maximizers
cannot invert, and a set of non-inverting index pairs has small cardinality. -/
namespace SignedRectangles

def area (a b c d : ℝ) : ℝ := (c-a)*(d-b)

theorem no_inverted_maxima {a a' b b' c c' d d' M : ℝ}
    (ha : a < a') (hb : b' < b) (hc : c < c') (hd : d' < d)
    (h₁ : area a b c' d' = M) (h₂ : area a' b' c d = M)
    (h₃ : area a b c d ≤ M) (h₄ : area a' b' c' d' ≤ M) : False := by
  have h := mul_pos (sub_pos.mpr ha) (sub_pos.mpr hd)
  have h' := mul_pos (sub_pos.mpr hb) (sub_pos.mpr hc)
  unfold area at *
  nlinarith

theorem card_of_no_inversions {m k : ℕ} (E : Finset (ℕ × ℕ))
    (bounds : ∀ p ∈ E, p.1 < m ∧ p.2 < k)
    (ordered : ∀ p ∈ E, ∀ q ∈ E, p.1 < q.1 → p.2 ≤ q.2) :
    E.card ≤ m+k-1 := by
  let rank := fun p : ℕ × ℕ => p.1+p.2
  have maps : Set.MapsTo rank (E : Set (ℕ × ℕ)) (Finset.range (m+k-1) : Set ℕ) := by
    intro p hp
    obtain ⟨hl, hr⟩ := bounds p hp
    change rank p ∈ Finset.range (m+k-1)
    rw [Finset.mem_range]
    dsimp [rank]
    omega
  have inj : Set.InjOn rank (E : Set (ℕ × ℕ)) := by
    intro p hp q hq heq
    change p.1 + p.2 = q.1 + q.2 at heq
    have h₁ := ordered p hp q hq
    have h₂ := ordered q hq p hp
    apply Prod.ext <;> omega
  simpa only [Finset.card_range] using Finset.card_le_card_of_injOn rank maps inj

theorem split_distance (x x' y y' t s : ℝ) (ht : t*t = -s) :
    area (x+t*y) (x-t*y) (x'+t*y') (x'-t*y') =
      (x'-x)^2+s*(y'-y)^2 := by
  unfold area
  linear_combination -(y'-y)^2 * ht

#print axioms no_inverted_maxima
#print axioms card_of_no_inversions
#print axioms split_distance

/- Component counts in the exceptional 17-site column configuration.
Here m counts all columns, k the nonsingletons and h their excess over two.
The double-edge forest has c nontrivial components incident to s singleton
and d nonsingleton columns. The active forest has c₀ components. -/
theorem exceptional_column_counts (m k h s d c c₀ : ℕ)
    (hn : m+k+h=17) (hh : 1 ≤ h) (hc : 1 ≤ c) (hc₀ : 1 ≤ c₀)
    (hd : d ≤ k) (hm : s+k ≤ m)
    (hinc : s+ (s-2*c) ≤ d)
    (hlarge : 17+c₀+c < m+s+d) :
    c=1 ∧ s=4 ∧ d=6 ∧ k=6 ∧ h=1 ∧ m=10 ∧ c₀=1 := by
  omega

#print axioms exceptional_column_counts
end SignedRectangles
