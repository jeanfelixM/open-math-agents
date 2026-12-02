import Mathlib.Probability.ProbabilityMassFunction.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-!
# Poisson-weighted returns of a random walk on the integer lattice

Source: https://mathoverflow.net/questions/92417/n-th-return-of-a-random-walk-on-bbb-zd

At site z, P z is the law of the next increment. This permits the
site-dependent transitions specified in the author's comment. The kernel is
time homogeneous so that successive return durations are identically
distributed. We start at the origin and use the first strictly positive
return. The sum retains the source's lower cutoff n ≥ 2k.

We read the author's unnamed g as g₁ and the approximation of positive
quantities as comparability up to constants. The large-return claim asks
for one positive exponential rate uniform in both x and k as x tends
to infinity. The constants may depend on the walk and the tail exponent.
-/

namespace OMA.S_mo_92417

noncomputable section

abbrev Lattice (d : ℕ) := Fin d → ℤ

/-- P z is the increment law at the current site z. -/
def killedFor {d : ℕ} (P : Lattice d → PMF (Lattice d)) : ℕ → Lattice d → ℝ
  | 0, y => if y = 0 then 1 else 0
  | n+1, y => if y = 0 then 0 else
      ∑' z : Lattice d, killedFor P n z * ((P z) (y-z)).toReal

def returnFor {d : ℕ} (P : Lattice d → PMF (Lattice d)) : ℕ → ℝ
  | 0 => 0
  | n+1 => ∑' z : Lattice d, killedFor P n z * ((P z) (-z)).toReal

/-- Mass at n in the k-fold convolution, with zeroth power the point mass at zero. -/
def convPower (f : ℕ → ℝ) : ℕ → ℕ → ℝ
  | 0, n => if n = 0 then 1 else 0
  | k + 1, n => ∑ j ∈ Finset.range (n + 1), f j * convPower f k (n - j)

def poissonAtom (x : ℝ) (n : ℕ) : ℝ :=
  Real.exp (-x) * x ^ n / (n.factorial : ℝ)

def poissonized (f : ℕ → ℝ) (k : ℕ) (x : ℝ) : ℝ :=
  ∑' r : ℕ, convPower f k (2 * k + r) * poissonAtom x (2 * k + r)

def PowerTail (f : ℕ → ℝ) (α : ℝ) : Prop :=
  ∃ c C : ℝ, 0 < c ∧ 0 < C ∧ ∃ N : ℕ, 1 ≤ N ∧
    ∀ n : ℕ, N ≤ n →
      c * (n : ℝ) ^ (-(1 + α)) ≤ f n ∧
      f n ≤ C * (n : ℝ) ^ (-(1 + α))

def SmallRegime (f : ℕ → ℝ) (α : ℝ) : Prop :=
  ∃ c C x₀ : ℝ, 0 < c ∧ 0 < C ∧ 0 < x₀ ∧
    ∀ (x : ℝ) (k : ℕ), x₀ ≤ x → 1 ≤ k → (k : ℝ) < x ^ α →
      c * (k : ℝ) * poissonized f 1 x ≤ poissonized f k x ∧
      poissonized f k x ≤ C * (k : ℝ) * poissonized f 1 x

def LargeRegime (f : ℕ → ℝ) (α : ℝ) : Prop :=
  ∃ a C x₀ : ℝ, 0 < a ∧ 0 < C ∧ 0 < x₀ ∧
    ∀ (x : ℝ) (k : ℕ), x₀ ≤ x → 1 ≤ k → x ^ α < (k : ℝ) →
      poissonized f k x ≤ C * Real.exp (-(a * x))

theorem main :
  ∀ (d : ℕ) (_hd : 0 < d) (P : Lattice d → PMF (Lattice d)) (α : ℝ),
    0 < α → α < 1 → HasSum (returnFor P) 1 → PowerTail (returnFor P) α →
      SmallRegime (returnFor P) α ∧ LargeRegime (returnFor P) α := by
  sorry

end
end OMA.S_mo_92417
