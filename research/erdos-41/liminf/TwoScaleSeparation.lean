import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.GroupWithZero.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Arithmetic separation in the continuum model for Erdős problem 41. The
tree coding supplies the digit/noise/tail bounds in first_disagreement. -/

namespace TwoScaleSeparation

noncomputable abbrev scale (i : ℤ) : ℝ := (1000 : ℝ) ^ i

private theorem scale_pos (i : ℤ) : 0 < scale i :=
  zpow_pos (by norm_num : (0 : ℝ) < 1000) i

private theorem scale_mono {i j : ℤ} (h : i ≤ j) : scale i ≤ scale j :=
  zpow_le_zpow_right₀ (by norm_num) h

private theorem scale_next (i : ℤ) : scale (i + 1) = scale i * 1000 := by
  simp [scale, zpow_add₀]

/-- In units of the first differing position, the digit gap dominates both
the difference of the perturbations and the difference of the suffixes. -/
theorem first_disagreement {d e s : ℝ} (hd : 1 ≤ |d|) (hD : |d| ≤ 199)
    (he : |e| ≤ 2 / 25) (hs : |s| ≤ 1 / 5) :
    18 / 25 ≤ |d + e + s| ∧ |d + e + s| ≤ 200 := by
  obtain ⟨he₁, he₂⟩ := abs_le.mp he
  obtain ⟨hs₁, hs₂⟩ := abs_le.mp hs
  obtain ⟨hd₁, hd₂⟩ := abs_le.mp hD
  constructor
  · by_contra hn
    obtain ⟨h₁, h₂⟩ := abs_lt.mp (lt_of_not_ge hn)
    rcases le_abs.mp hd with h | h <;> linarith
  · apply abs_le.mpr
    constructor <;> linarith

/-- A nonzero difference from the top shell falls either below 0.2 or
above 0.72 in the units of any lower shell. The exponent is arbitrary. -/
theorem different_shell_gap {e p : ℤ} {w : ℝ}
    (hl : (18 / 25) * scale e ≤ |w|) (hu : |w| ≤ 200 * scale e) :
    |w| ≤ (1 / 5) * scale p ∨ (18 / 25) * scale p ≤ |w| := by
  by_cases h : p ≤ e
  · right
    linarith [scale_mono h]
  · left
    have h' : e + 1 ≤ p := by omega
    have hscale := scale_mono h'
    rw [scale_next] at hscale
    linarith

private theorem triangle_back (x y : ℝ) : |x| ≤ |x + y| + |y| := by
  calc
    |x| = |(x + y) + (-y)| := by congr 1; ring
    _ ≤ |x + y| + |-y| := abs_add_le _ _
    _ = _ := by rw [abs_neg]

private theorem avoid_middle {w y L : ℝ} (hL : 0 < L)
    (hy₁ : (2 / 5) * L ≤ |y|) (hy₂ : |y| ≤ (3 / 5) * L)
    (hw : |w| ≤ (1 / 5) * L ∨ (18 / 25) * L ≤ |w|) :
    (1 / 10) * L ≤ |w + y| := by
  rcases hw with small | large
  · have h := triangle_back y w
    rw [add_comm y w] at h
    linarith
  · linarith [triangle_back w y]

private theorem same_scale_gap {x y L : ℝ}
    (hxl : (2 / 5) * L ≤ |x|) (hxu : |x| ≤ (3 / 5) * L)
    (hyl : (2 / 5) * L ≤ |y|) (hyu : |y| ≤ (3 / 5) * L) :
    |x + y| ≤ (1 / 5) * L ∨ (4 / 5) * L ≤ |x + y| := by
  rcases le_total 0 x with hx | hx <;> rcases le_total 0 y with hy | hy
  · right
    simp only [abs_of_nonneg hx, abs_of_nonneg hy, abs_of_nonneg (add_nonneg hx hy)] at *
    linarith
  · left
    simp only [abs_of_nonneg hx, abs_of_nonpos hy] at *
    apply abs_le.mpr
    constructor <;> linarith
  · left
    simp only [abs_of_nonpos hx, abs_of_nonneg hy] at *
    apply abs_le.mpr
    constructor <;> linarith
  · right
    simp only [abs_of_nonpos hx, abs_of_nonpos hy, abs_of_nonpos (add_nonpos hx hy)] at *
    linarith

/-- The two equal highest-index points have either the same sign (their
sum has magnitude at least 0.8 times their scale), cancel exactly, or
differ at a first digit. These are precisely the hypotheses supplied by
the random-shell coding. The conclusion holds for arbitrary term signs. -/
theorem signed_three {i j p : ℤ} {x y z : ℝ} (hpj : p ≤ j) (hji : j ≤ i)
    (hxl : (2 / 5) * scale i ≤ |x|) (hxu : |x| ≤ (3 / 5) * scale i)
    (hyl : (2 / 5) * scale j ≤ |y|) (hyu : |y| ≤ (3 / 5) * scale j)
    (hzl : (2 / 5) * scale p ≤ |z|) (hzu : |z| ≤ (3 / 5) * scale p)
    (hpair : i = j → p < i →
      (4 / 5) * scale i ≤ |x + y| ∨ x + y = 0 ∨
      ∃ e : ℤ, (18 / 25) * scale e ≤ |x + y| ∧ |x + y| ≤ 200 * scale e) :
    (1 / 10) * scale p ≤ |x + y + z| ∧ |x + y + z| ≤ 2 * scale i := by
  have hp := scale_pos p
  have hpi := scale_mono (hpj.trans hji)
  have hpj' := scale_mono hpj
  have hji' := scale_mono hji
  constructor
  · by_cases highest : j < i
    · have hstep := scale_mono (show j + 1 ≤ i by omega)
      rw [scale_next] at hstep
      linarith [triangle_back x y, triangle_back (x + y) z]
    · have hij : i = j := by omega
      by_cases allsame : p = i
      · subst j
        subst p
        apply avoid_middle hp hzl hzu
        rcases same_scale_gap hxl hxu hyl hyu with small | large
        · exact Or.inl small
        · right; linarith
      · apply avoid_middle hp hzl hzu
        rcases hpair hij (by omega) with sameSign | zero | ⟨e, he₁, he₂⟩
        · right; linarith
        · left; rw [zero, abs_zero]; linarith
        · exact different_shell_gap he₁ he₂
  · linarith [abs_add_le x y, abs_add_le (x + y) z, scale_pos i]

#print axioms first_disagreement
#print axioms different_shell_gap
#print axioms signed_three

end TwoScaleSeparation
