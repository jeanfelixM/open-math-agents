import ReturnRefutation

/-! Any distribution of strictly positive waiting times can be the first-return
law of a time-homogeneous, site-dependent integer walk. The index of the input
PMF is the waiting time minus one. -/

namespace OMA.S_mo_92417.Countdown

open LazyLattice (point point_eq point_coord point_sub)

noncomputable section

/-- At the origin sample the initial height. At any other site take one step down.
Only nonnegative sites are reached from zero. -/
def kernel (ρ : PMF ℕ) (z : Lattice 1) : PMF (Lattice 1) :=
  if z = point 0 then ρ.map (fun h : ℕ => point (h : ℤ)) else PMF.pure (point (-1))

private theorem jump_mass (ρ : PMF ℕ) (h : ℕ) :
    kernel ρ (point 0) (point (h : ℤ)) = ρ h := by
  classical
  unfold kernel
  rw [if_pos rfl, PMF.map_apply, tsum_eq_single h]
  · simp
  · intro j hj
    have hne : point (h : ℤ) ≠ point (j : ℤ) := by
      rw [ne_eq, point_eq]
      omega
    exact if_neg hne

private theorem initial_transition (ρ : PMF ℕ) (h : ℕ) :
    (∑' z : Lattice 1, killedFor (kernel ρ) 0 z *
      ((kernel ρ z) (point (h : ℤ) - z)).toReal) = (ρ h).toReal := by
  classical
  rw [tsum_eq_single (0 : Lattice 1)]
  · rw [killedFor, if_pos rfl, one_mul, sub_zero]
    exact congrArg ENNReal.toReal (jump_mass ρ h)
  · intro z hz
    rw [killedFor, if_neg hz, zero_mul]

private theorem countdown_transition (ρ : PMF ℕ) (F : Lattice 1 → ℝ)
    (hzero : F (point 0) = 0) (h : ℕ) :
    (∑' z : Lattice 1, F z * ((kernel ρ z) (point (h : ℤ) - z)).toReal) =
      F (point ((h : ℤ) + 1)) := by
  classical
  have hn : point ((h : ℤ) + 1) ≠ point 0 := by simp only [ne_eq, point_eq]; omega
  rw [tsum_eq_single (point ((h : ℤ) + 1))]
  · have hs : (h : ℤ) - (h + 1 : ℤ) = -1 := by omega
    simp [kernel, hn, point_sub, hs, PMF.pure_apply]
  · intro z hz
    by_cases hz0 : z = point 0
    · simp [hz0, hzero]
    · have hne : point (h : ℤ) - z ≠ point (-1) := by
        intro he
        apply hz
        rw [← point_coord z] at he ⊢
        apply (point_eq _ _).mpr
        rw [point_sub, point_eq] at he
        omega
      simp [kernel, hz0, PMF.pure_apply, hne]

/-- At positive time n+1 and positive height h+1, the initial height had to
be n+h+1. -/
theorem killed_positive (ρ : PMF ℕ) (n h : ℕ) :
    killedFor (kernel ρ) (n+1) (point ((h+1 : ℕ) : ℤ)) =
      (ρ (n+h+1)).toReal := by
  have hn (i : ℕ) : point (((i+1 : ℕ) : ℤ)) ≠ (0 : Lattice 1) := by
    simp only [LazyLattice.zero_eq_point, ne_eq, point_eq]
    omega
  induction n generalizing h with
  | zero =>
    rw [killedFor, if_neg (hn h)]
    simpa using initial_transition ρ (h+1)
  | succ n ih =>
    rw [killedFor, if_neg (hn h), countdown_transition ρ _ _ (h+1)]
    · convert ih (h+1) using 2 <;> push_cast
      all_goals congr 1
      all_goals omega
    · simp [killedFor]

/-- Every law on positive integers is a first-return law on the whole
integer lattice for a site-dependent kernel. Its waiting time is h+1 with
the prescribed probability ρ(h), including h=0. -/
theorem first_return_succ (ρ : PMF ℕ) (h : ℕ) :
    returnFor (kernel ρ) (h+1) = (ρ h).toReal := by
  cases h with
  | zero =>
    simpa only [returnFor, Nat.cast_zero, ← LazyLattice.zero_eq_point, zero_sub] using
      initial_transition ρ 0
  | succ n =>
    rw [returnFor]
    simp_rw [← zero_sub (G := Lattice 1)]
    change (∑' z : Lattice 1, _ * ((kernel ρ z) (point (0 : ℕ) - z)).toReal) = _
    rw [countdown_transition ρ _ _ 0]
    · simpa using killed_positive ρ n 0
    · simp [killedFor]

/-- Real-valued formulation using the exact normalization and first-return
convention of the source. -/
theorem exists_return_law (f : ℕ → ℝ) (hf₀ : f 0 = 0)
    (hf : ∀ n, 0 ≤ f n) (hp : HasSum f 1) :
    ∃ P : Lattice 1 → PMF (Lattice 1), returnFor P = f := by
  have hs : HasSum (fun n => f (n+1)) 1 := by
    simpa [hf₀] using (hasSum_nat_add_iff' 1).mpr hp
  let ρ : PMF ℕ := ⟨fun n => ENNReal.ofReal (f (n+1)), by
    apply ENNReal.summable.hasSum_iff.mpr
    rw [← ENNReal.ofReal_tsum_of_nonneg (fun n => hf (n+1)) hs.summable, hs.tsum_eq]
    exact ENNReal.ofReal_one⟩
  refine ⟨kernel ρ, funext fun n => ?_⟩
  cases n with
  | zero => exact hf₀.symm
  | succ n =>
    rw [first_return_succ]
    exact ENNReal.toReal_ofReal (hf (n+1))

private theorem killed_nonneg {d : ℕ} (P : Lattice d → PMF (Lattice d))
    (n : ℕ) (y : Lattice d) : 0 ≤ killedFor P n y := by
  induction n generalizing y with
  | zero => simp only [killedFor]; split <;> norm_num
  | succ n ih =>
    rw [killedFor]
    split
    · exact le_rfl
    · exact tsum_nonneg fun z => mul_nonneg (ih z) ENNReal.toReal_nonneg

/-- Nonnegativity of the first-return mass for any lattice kernel. -/
theorem return_nonneg {d : ℕ} (P : Lattice d → PMF (Lattice d))
    (n : ℕ) : 0 ≤ returnFor P n := by
  cases n with
  | zero => exact le_rfl
  | succ n => exact tsum_nonneg fun z => mul_nonneg (killed_nonneg P n z) ENNReal.toReal_nonneg

/-- A property of recurrent first-return laws on positive-dimensional lattices
holds universally exactly when it holds for every probability distribution
on strictly positive integers. Kernels may depend on the site. -/
theorem forall_walks_iff_forall_laws (Q : (ℕ → ℝ) → Prop) :
    (∀ (d : ℕ), 0 < d → ∀ P : Lattice d → PMF (Lattice d),
      HasSum (returnFor P) 1 → Q (returnFor P)) ↔
    (∀ f : ℕ → ℝ, f 0 = 0 → (∀ n, 0 ≤ f n) → HasSum f 1 → Q f) := by
  constructor
  · intro walked f hf₀ hf hp
    obtain ⟨P, heq⟩ := exists_return_law f hf₀ hf hp
    subst f
    exact walked 1 (by decide) P hp
  · intro laws d _ P hp
    exact laws (returnFor P) rfl (return_nonneg P) hp

end
end OMA.S_mo_92417.Countdown

#check OMA.S_mo_92417.Countdown.first_return_succ
#print axioms OMA.S_mo_92417.Countdown.first_return_succ

#check OMA.S_mo_92417.Countdown.exists_return_law
#print axioms OMA.S_mo_92417.Countdown.exists_return_law

#check OMA.S_mo_92417.Countdown.forall_walks_iff_forall_laws
#print axioms OMA.S_mo_92417.Countdown.forall_walks_iff_forall_laws
