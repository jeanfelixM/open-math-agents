import Mathlib.Data.Int.GCD

/- The namespace and definition below are quoted from the merged reduction under
   the repository's Apache 2.0 license. The proof uses the defining values only. -/
namespace OMA.R_BealConjecture_beal_conjecture_R2_H3_R1_H2_R1_H2_R2_H1_R1

def H1 : Prop := ∀ x y b : ℤ, Nat.Coprime x.natAbs y.natAbs →
    x^4 - x^3*y + x^2*y^2 - x*y^3 + y^4 = b^3 →
    (x = 0 ∧ y = 0) ∨ (x = 1 ∧ y = 0) ∨ (x = -1 ∧ y = 0) ∨
      (x = 0 ∧ y = 1) ∨ (x = 0 ∧ y = -1)

end OMA.R_BealConjecture_beal_conjecture_R2_H3_R1_H2_R1_H2_R2_H1_R1

theorem OMA.disproof : ¬ (OMA.R_BealConjecture_beal_conjecture_R2_H3_R1_H2_R1_H2_R2_H1_R1.H1) := by
  intro h
  exact (by decide : ¬ ((1 : ℤ) = 0 ∧ (1 : ℤ) = 0 ∨
    (1 : ℤ) = 1 ∧ (1 : ℤ) = 0 ∨ (1 : ℤ) = -1 ∧ (1 : ℤ) = 0 ∨
    (1 : ℤ) = 0 ∧ (1 : ℤ) = 1 ∨ (1 : ℤ) = 0 ∧ (1 : ℤ) = -1))
    (h 1 1 1 (by decide) (by decide))

#print axioms OMA.disproof
