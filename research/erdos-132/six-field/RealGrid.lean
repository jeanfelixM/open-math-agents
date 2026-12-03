import Grid
import Mathlib.LinearAlgebra.Basis.VectorSpace
import Mathlib.NumberTheory.Real.Irrational

/- Real planar versions of the nine-site obstruction. Compile Grid.lean first. -/
namespace NineGrid

abbrev Point := ℝ × ℝ
def dot (p q : Point) : ℝ := p.1*q.1 + p.2*q.2
def site (u v : Point) (i j : ℤ) : Point :=
  (i*u.1+j*v.1,i*u.2+j*v.2)
def sqDistance (p q : Point) : ℝ := (p.1-q.1)^2+(p.2-q.2)^2

def oldSquare (u v : Point) (s : ℝ) : Prop :=
  ∃ k l : ℤ, -2 ≤ k ∧ k ≤ 2 ∧ -2 ≤ l ∧ l ≤ 2 ∧ (k ≠ 0 ∨ l ≠ 0) ∧
    s = sqDistance (site u v k l) (0,0)

private theorem specialize_irrational {r : ℝ} (hr : Irrational r) (target : ℝ) :
    ∃ φ : ℝ →ₗ[ℚ] ℝ, φ 1 = 1 ∧ φ r = target := by
  let P := Submodule.span ℚ ({1} : Set ℝ)
  have hr' : r ∉ P := by
    intro hx
    obtain ⟨q, hq⟩ := Submodule.mem_span_singleton.mp hx
    exact hr ⟨q, by simpa [Algebra.smul_def] using hq⟩
  obtain ⟨φ, hφ, htarget⟩ :=
    LinearMap.exists_extend_of_notMem P.subtype hr' target
  have hone : (1 : ℝ) ∈ P := Submodule.mem_span_singleton_self _
  exact ⟨φ, DFunLike.congr_fun hφ ⟨1, hone⟩, htarget⟩

private theorem old_projects_to_unit (u v : Point) (φ : ℝ →ₗ[ℚ] ℝ)
    (hu : φ (dot u u) = 1) (hv : φ (dot v v) = 1) (huv : φ (dot u v) = 0)
    {s : ℝ} (hs : oldSquare u v s) : isUnitResidue (φ s) := by
  obtain ⟨k,l,ka,kb,la,lb,hkl,rfl⟩ := hs
  have hexp : sqDistance (site u v k l) (0,0) =
      k^2 • dot u u + l^2 • dot v v + (2*k*l) • dot u v := by
    simp [sqDistance, site, dot, zsmul_eq_mul]; ring
  rw [hexp, map_add, map_add, map_zsmul, map_zsmul, map_zsmul, hu, hv, huv]
  refine ⟨k^2+l^2, ?_, ?_⟩
  · simp [zsmul_eq_mul]
  · interval_cases k <;> interval_cases l <;> norm_num at * <;> decide

theorem euclidean_grid_obstruction (u v p : Point) (φ : ℝ →ₗ[ℚ] ℝ)
    (hu : φ (dot u u) = 1) (hv : φ (dot v v) = 1) (huv : φ (dot u v) = 0) :
    ∃ i j : Fin 3, ¬ oldSquare u v (sqDistance p (site u v i.val j.val)) := by
  by_contra! h
  apply linear_specialization φ (dot u u) (dot v v) (-2*dot p u)
    (-2*dot p v) (dot p p) hu hv
  intro i j
  have hh := old_projects_to_unit u v φ hu hv huv (h i j)
  have hexp : sqDistance p (site u v i.val j.val) =
      (i.val^2 • dot u u + j.val^2 • dot v v + i.val • (-2*dot p u) +
        j.val • (-2*dot p v) + dot p p) + (2*i.val*j.val) • dot u v := by
    simp [sqDistance, site, dot, nsmul_eq_mul]; ring
  simpa only [hexp, map_add, map_nsmul, huv, smul_zero, add_zero] using hh

theorem irrational_rectangle {h : ℝ} (hirr : Irrational (h^2)) (p : Point) :
    ∃ i j : Fin 3, ¬ oldSquare (1,0) (0,h)
      (sqDistance p (site (1,0) (0,h) i.val j.val)) := by
  obtain ⟨φ, hone, hh⟩ := specialize_irrational hirr 1
  apply euclidean_grid_obstruction _ _ p φ
  · simpa [dot] using hone
  · simpa [dot, ← sq] using hh
  · simp [dot]

theorem irrational_rhombus {b h : ℝ} (hlen : b^2+h^2=1) (hirr : Irrational b)
    (p : Point) : ∃ i j : Fin 3, ¬ oldSquare (1,0) (b,h)
      (sqDistance p (site (1,0) (b,h) i.val j.val)) := by
  obtain ⟨φ, hone, hb⟩ := specialize_irrational hirr 0
  apply euclidean_grid_obstruction _ _ p φ
  · simpa [dot] using hone
  · simpa [dot, ← sq, hlen] using hone
  · simpa [dot] using hb

#print axioms irrational_rectangle
#print axioms irrational_rhombus
end NineGrid
