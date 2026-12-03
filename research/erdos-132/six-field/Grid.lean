import Mathlib.Tactic

/- The modular obstruction for nine sites in an affine grid. -/
namespace NineGrid

def isUnitResidue (t : ℝ) : Prop :=
  ∃ k : ℤ, t = k ∧ (k : ZMod 3) ≠ 0

private theorem zero_on_grid : ∀ a b c : ZMod 3, ∃ i j : Fin 3,
    (i.val : ZMod 3)^2 + (j.val : ZMod 3)^2 +
      a*i.val + b*j.val + c = 0 := by decide

theorem some_projected_distance (a b c : ℝ) :
    ¬ ∀ i j : Fin 3, isUnitResidue
      ((i.val : ℝ)^2 + (j.val : ℝ)^2 + a*i.val + b*j.val + c) := by
  intro h
  obtain ⟨k, hk, _⟩ := h 0 0
  obtain ⟨l, hl, _⟩ := h 1 0
  obtain ⟨m, hm, _⟩ := h 0 1
  norm_num at hk hl hm
  let A : ℤ := l-k-1
  let B : ℤ := m-k-1
  have ha : a = (A : ℝ) := by dsimp [A]; push_cast; linarith
  have hb : b = (B : ℝ) := by dsimp [B]; push_cast; linarith
  obtain ⟨i, j, hij⟩ := zero_on_grid (A : ZMod 3) (B : ZMod 3) (k : ZMod 3)
  obtain ⟨z, hz, hunit⟩ := h i j
  rw [ha, hb, hk] at hz
  have zeq : (i.val : ℤ)^2 + (j.val : ℤ)^2 + A*i.val + B*j.val + k = z := by
    exact_mod_cast hz
  have red := congrArg (fun x : ℤ => (x : ZMod 3)) zeq
  push_cast at red
  exact hunit (red.symm.trans hij)

theorem linear_specialization (φ : ℝ →ₗ[ℚ] ℝ) (u v X Y C : ℝ)
    (hu : φ u = 1) (hv : φ v = 1) :
    ¬ ∀ i j : Fin 3, isUnitResidue (φ
      (i.val^2 • u + j.val^2 • v + i.val • X + j.val • Y + C)) := by
  intro h
  apply some_projected_distance (φ X) (φ Y) (φ C)
  intro i j
  have hij := h i j
  simp only [map_add, map_nsmul, hu, hv] at hij
  simpa [nsmul_eq_mul, mul_comm] using hij

#print axioms some_projected_distance
#print axioms linear_specialization
end NineGrid
