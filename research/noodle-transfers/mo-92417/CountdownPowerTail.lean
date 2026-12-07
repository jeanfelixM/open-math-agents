import CountdownRealization
import Mathlib.Analysis.PSeries

/-! Counterexamples with an exact unit power tail and no one-step returns.
The jump distribution may depend on the site. -/

namespace OMA.S_mo_92417.Countdown

open Filter

noncomputable section

/-- An arbitrary nonnegative summable tail can be realized exactly, past a
finite cutoff, with the remaining mass assigned to return duration two. -/
theorem exists_walk_with_tail (q : ℕ → ℝ) (hq : ∀ n, 0 ≤ q n)
    (hs : Summable q) :
    ∃ (P : Lattice 1 → PMF (Lattice 1)) (N : ℕ), 3 ≤ N ∧
      HasSum (returnFor P) 1 ∧ returnFor P 1 = 0 ∧
      ∀ n, N ≤ n → returnFor P n = q n := by
  obtain ⟨N,hN,hsmall⟩ :=
    ((eventually_ge_atTop (3 : ℕ)).and
      ((tendsto_sum_nat_add q).eventually_lt_const (zero_lt_one : (0:ℝ) < 1))).exists
  let T := ∑' k, q (k+N)
  let w (n : ℕ) := if N ≤ n then q n else 0
  have hw : HasSum w T := by
    have hz : ∑ i ∈ Finset.range N, w i = 0 :=
      Finset.sum_eq_zero fun i hi => if_neg (Nat.not_le.mpr (Finset.mem_range.mp hi))
    have ht : HasSum (fun n => w (n+N)) T := by
      simpa only [w, Nat.le_add_left N, if_true] using
        ((summable_nat_add_iff (f := q) N).mpr hs).hasSum
    simpa [hz] using (hasSum_nat_add_iff (f := w) N).mp ht
  let f (n : ℕ) := w n + if n = 2 then 1-T else 0
  have hf₀ : f 0 = 0 := by simp [f,w,show ¬N ≤ 0 by omega]
  have hf₁ : f 1 = 0 := by simp [f,w,show ¬N ≤ 1 by omega]
  have hf : ∀ n, 0 ≤ f n := by
    intro n
    apply add_nonneg
    · simp only [w]; split
      · exact hq n
      · exact le_rfl
    · split
      · exact sub_nonneg.mpr (le_of_lt hsmall)
      · exact le_rfl
  have hsum : HasSum f 1 := by
    convert hw.add (hasSum_ite_eq (2:ℕ) (1-T)) using 1
    ring
  obtain ⟨P,hP⟩ := exists_return_law f hf₀ hf hsum
  refine ⟨P,N,hN,hP ▸ hsum,hP ▸ hf₁, fun n hn => ?_⟩
  rw [hP]
  simp [f,w,hn,show n ≠ 2 by omega]

/-- Every admissible exponent has a normalized lattice return law whose mass
agrees *exactly* with n^(-1-α) from some index onward. The proposed estimate
fails even for this unit tail and minimum duration two. -/
theorem exists_exact_tail_counterexample (α : ℝ) (hα₀ : 0 < α) (hα₁ : α < 1) :
    ∃ (P : Lattice 1 → PMF (Lattice 1)) (N : ℕ), 3 ≤ N ∧
      HasSum (returnFor P) 1 ∧ returnFor P 1 = 0 ∧
      (∀ n, N ≤ n → returnFor P n = (n : ℝ) ^ (-(1+α))) ∧
      ¬ LargeRegime (returnFor P) α := by
  let q (n : ℕ) := (n : ℝ) ^ (-(1+α))
  have hs : Summable q := Real.summable_nat_rpow.mpr (by linarith)
  obtain ⟨P,N,hN,hp,h₁,ht⟩ :=
    exists_walk_with_tail q (fun n => Real.rpow_nonneg (Nat.cast_nonneg _) _) hs
  refine ⟨P,N,hN,hp,h₁,ht,powerTail_not_largeRegime hα₁ (return_nonneg P) hp ?_⟩
  refine ⟨1,1,zero_lt_one,zero_lt_one,N,by omega, fun n hn => ?_⟩
  simp [ht n hn, q]

end
end OMA.S_mo_92417.Countdown

#check OMA.S_mo_92417.Countdown.exists_exact_tail_counterexample
#print axioms OMA.S_mo_92417.Countdown.exists_exact_tail_counterexample
