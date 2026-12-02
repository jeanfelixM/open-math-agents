import Mathlib

namespace FishburnDistances

/-- At the even terminal coincidence the inner radius is strictly between
the midpoint radius and the outer radius. -/
theorem even_terminal_radius {c : ℝ} (hc : 0 < c) (hc1 : c < 1) :
    ∃ x : ℝ, c < x ∧ x < 1 ∧ 1 + x^2 + 2*x*c = (2*x)^2 := by
  let a := Real.sqrt (c^2 + 3)
  have ha : 0 ≤ a := Real.sqrt_nonneg _
  have hs : a^2 = c^2 + 3 := Real.sq_sqrt (by positivity)
  have h1 : c^2 < 1 := by nlinarith [mul_pos (sub_pos.mpr hc1) (show 0 < 1+c by linarith)]
  have hlo : 2*c < a := by
    by_contra! h
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ 2*c+a by linarith)]
  have hhi : a < 3-c := by
    by_contra! h
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ a+(3-c) by linarith)]
  refine ⟨(c+a)/3, by linarith, by linarith, ?_⟩
  nlinarith [hs]

/-- At the odd terminal coincidence use u = cos(π/(2N)).
Then cos(π/N) = 2*u^2-1. -/
theorem odd_terminal_radius {u : ℝ} (hu : 0 < u) (hu1 : u < 1) :
    2*u^2-1 < 2*u-1 ∧ 2*u-1 < 1 ∧ 1+(2*u-1) = 2*u := by
  constructor
  · nlinarith [mul_pos hu (sub_pos.mpr hu1)]
  · constructor <;> linarith

/-- The nonterminal inner-chord gap in the middle angular range.
Here t = sin θ, u = sin ψ and z is the squared outer chord. -/
theorem middle_gap {c t u z : ℝ} (hc : 3 < 4*c) (ht : 0 < t)
    (hu : 2*t*c ≤ u) (hz : z ≤ 4) :
    0 < 2*u*t + t^2*(1-z) := by
  have h₁ := mul_nonneg (sub_nonneg.mpr hu) ht.le
  have h₂ := mul_nonneg (sub_nonneg.mpr hz) (sq_nonneg t)
  have h₃ := mul_pos (sub_pos.mpr hc) (sq_pos_of_pos ht)
  nlinarith [h₁, h₂, h₃]

#print axioms even_terminal_radius
#print axioms odd_terminal_radius
#print axioms middle_gap
end FishburnDistances
