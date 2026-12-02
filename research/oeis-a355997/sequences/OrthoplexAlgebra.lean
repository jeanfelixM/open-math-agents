import Mathlib.Tactic.Ring

/-!
# Fourth diagonal of fixed orthoplex polyominoes: algebra certificate

The coordinate-contraction proof and the enumeration of the graph weights are
outside Lean. This file checks the resulting polynomial identity for every
rational n, and its normalized form for every nonzero rational n.

The table in groups 1 through 3 consists of the exact rational values
C(r,s,e) from orthoplex.py. A group fixes r, its rows fix s, and a monomial
with exponent q has e = 6 - r - q. Its signed scalar is C(r,s,e).
Missing entries are zero. The exponent is 6-r-e because we first multiply
the normalized counting formula by n squared to clear negative powers.

Regenerate or compare the table with make_algebra_certificate.py.
-/

namespace OrthoplexFourthDiagonal

def falling (x : ℚ) : ℕ → ℚ
  | 0 => 1
  | k + 1 => falling x k * (x - (k : ℚ))

def group1 (n : ℚ) : ℚ :=
  -- s = 4. The monomials are ordered by increasing e.
  falling (n - 5) 3 * ((1 / 24) * n ^ 5 - (3 / 4) * n ^ 4 + (181 / 40) * n ^ 3 - (25937 / 2835) * n ^ 2)

def group2 (n : ℚ) : ℚ :=
  -- s = 2. The monomials are ordered by increasing e.
  falling (n - 6) 1 * (3 * n ^ 4 - (483 / 25) * n ^ 3)
  -- s = 3. The monomials are ordered by increasing e.
  + falling (n - 6) 2 * ((21 / 2) * n ^ 4 - (209 / 2) * n ^ 3 + (5448736 / 21735) * n ^ 2)
  -- s = 4. The monomials are ordered by increasing e.
  + falling (n - 6) 3 * (3 * n ^ 4 - (63 / 2) * n ^ 3 + (508 / 5) * n ^ 2 - (459 / 5) * n ^ 1)
  -- s = 5. The monomials are ordered by increasing e.
  + falling (n - 6) 4 * ((1 / 6) * n ^ 4 - 2 * n ^ 3 + (79 / 10) * n ^ 2 - (51 / 5) * n ^ 1)

def group3 (n : ℚ) : ℚ :=
  -- s = 1. The monomials are ordered by increasing e.
  falling (n - 7) 0 * ((49 / 25) * n ^ 3)
  -- s = 2. The monomials are ordered by increasing e.
  + falling (n - 7) 1 * ((4747 / 20) * n ^ 3 - (29998111 / 21735) * n ^ 2)
  -- s = 3. The monomials are ordered by increasing e.
  + falling (n - 7) 2 * (210 * n ^ 3 - (6459 / 5) * n ^ 2 + (32643 / 20) * n ^ 1)
  -- s = 4. The monomials are ordered by increasing e.
  + falling (n - 7) 3 * ((205 / 4) * n ^ 3 - (7239 / 20) * n ^ 2 + (14427 / 20) * n ^ 1 - (675 / 2) * n ^ 0)
  -- s = 5. The monomials are ordered by increasing e.
  + falling (n - 7) 4 * ((9 / 2) * n ^ 3 - 36 * n ^ 2 + (729 / 8) * n ^ 1 - (567 / 8) * n ^ 0)
  -- s = 6. The monomials are ordered by increasing e.
  + falling (n - 7) 5 * ((1 / 8) * n ^ 3 - (9 / 8) * n ^ 2 + (27 / 8) * n ^ 1 - (27 / 8) * n ^ 0)

/-- Multiply each r-group by choose(n-4,r), interpreted polynomially. -/
def clearedSum (n : ℚ) : ℚ :=
  (n - 4) * group1 n
  + (n - 4) * (n - 5) / 2 * group2 n
  + (n - 4) * (n - 5) * (n - 6) / 6 * group3 n

/-- The conjectured count divided by 2^(n-4) * n^(n-9). -/
def russellPolynomial (n : ℚ) : ℚ :=
  (n - 4) * (n - 5) * (n - 6) *
  (n^6 - 14*n^5 + 65*n^4 - 189*n^3 + 594*n^2 - 1305*n + 6832) / 48

theorem cleared_identity (n : ℚ) :
    clearedSum n = russellPolynomial n * n^2 := by
  unfold clearedSum russellPolynomial group1 group2 group3
  simp only [falling, Nat.cast_zero, Nat.cast_succ]
  ring

theorem normalized_identity (n : ℚ) (hn : n ≠ 0) :
    clearedSum n / n^2 = russellPolynomial n :=
  (div_eq_iff (pow_ne_zero 2 hn)).2 (cleared_identity n)

end OrthoplexFourthDiagonal

#print axioms OrthoplexFourthDiagonal.normalized_identity
