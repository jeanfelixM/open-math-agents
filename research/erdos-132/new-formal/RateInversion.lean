import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

namespace RareDistanceRate

/-- Invert a natural polynomial counting inequality; positivity of the count
absorbs its additive shift without adjusting the exponent. -/
theorem root_lower {d r n C : ℕ} (hC : 0 < C) (hd : 0 < d) (hr : 0 < r)
    (hn : n < C * (r+2)^d) :
    (1 / (3 * C : ℝ)) * (n : ℝ)^((d : ℝ)⁻¹) ≤ r := by
  have hpow : n ≤ (C * (r+2))^d := by
    rw [mul_pow]
    exact hn.le.trans (Nat.mul_le_mul_right _ (Nat.le_self_pow hd.ne' C))
  have hreal : (n : ℝ) ≤ ((C : ℝ) * ((r : ℝ)+2))^d := by exact_mod_cast hpow
  have hroot := Real.rpow_le_rpow (by positivity : 0 ≤ (n : ℝ)) hreal
    (by positivity : 0 ≤ (d : ℝ)⁻¹)
  rw [Real.pow_rpow_inv_natCast (by positivity) hd.ne'] at hroot
  have hscalar : (0 : ℝ) < 3 * C := by positivity
  rw [one_div, inv_mul_le_iff₀ hscalar]
  have hr' : (1 : ℝ) ≤ r := by exact_mod_cast hr
  have hmul := mul_nonneg (show (0 : ℝ) ≤ C by positivity) (sub_nonneg.mpr hr')
  nlinarith only [hroot, hmul]

end RareDistanceRate
