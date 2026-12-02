"""Reproduce the algebra-only Lean certificate directly from the exact graph enumerator."""

import argparse
from itertools import groupby
from pathlib import Path

from orthoplex import coefficients


def fraction_term(c, exponent):
    sign = '-' if c < 0 else '+'
    magnitude = abs(c)
    if magnitude.denominator == 1:
        scalar = str(magnitude.numerator)
    else:
        scalar = f'({magnitude.numerator} / {magnitude.denominator})'
    return sign, f'{scalar} * n ^ {exponent}'


def make_block(r):
    table, _ = coefficients(r)
    rows = sorted((s, e, c) for (s, e), c in table.items() if c)
    lines = [f'def group{r} (n : ℚ) : ℚ :=']
    terms = []
    for s, row in groupby(rows, key=lambda x: x[0]):
        monomials = []
        for _, e, c in row:
            sign, term = fraction_term(c, 6 - r - e)
            monomials.append(('' if not monomials and sign == '+' else sign + ' ') + term)
        line = f'falling (n - {r + 4}) {s - 1} * (' + ' '.join(monomials) + ')'
        terms.append((s, line))
    for idx, (s, line) in enumerate(terms):
        prefix = '  ' if idx == 0 else '  + '
        lines += [f'  -- s = {s}. The monomials are ordered by increasing e.', prefix + line]
    return '\n'.join(lines)


def render():
    groups = '\n\n'.join(make_block(r) for r in (1, 2, 3))
    return '''import Mathlib.Tactic.Ring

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

''' + groups + '''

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
'''


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='Compare with the saved file.')
    args = parser.parse_args()
    path = Path(__file__).with_name('OrthoplexAlgebra.lean')
    source = render()
    if args.check:
        if path.read_text(encoding='utf-8') != source:
            raise SystemExit('Saved Lean file differs from the computed certificate.')
        print('Lean source matches the exact enumerator output.')
    else:
        path.write_text(source, encoding='utf-8')
