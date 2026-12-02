import Mathlib

namespace RarePlanarDistances

/-- Two unequal affine maps of the complex line cannot agree on two
distinct inputs. Applied here to direct Euclidean motions. -/
theorem affine_meeting_unique {a b c d z w : ℂ}
    (hne : (a, b) ≠ (c, d)) (hz : a * z + b = c * z + d)
    (hw : a * w + b = c * w + d) : w = z := by
  have hac : a ≠ c := by
    intro he
    subst c
    exact hne (Prod.ext rfl (add_left_cancel hz))
  have h : (a-c)*(w-z) = 0 := by linear_combination hw-hz
  exact sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_left (sub_ne_zero.mpr hac))

/-- If the forward evaluations collide, their inverse evaluations at any
different image are distinct. Disjoint blocks guarantee that difference. -/
theorem reverse_regular {a b c d z x u v : ℂ}
    (hne : (a,b) ≠ (c,d)) (hz : a*z+b = c*z+d)
    (hx : x ≠ a*z+b) (hu : a*u+b = x) (hv : c*v+d = x) : u ≠ v := by
  intro huv
  subst v
  have he := affine_meeting_unique hne hz (hu.trans hv.symm)
  exact hx (he ▸ hu.symm)

#print axioms reverse_regular
end RarePlanarDistances
