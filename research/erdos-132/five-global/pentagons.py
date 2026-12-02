"""Exact elimination for a pin and two unmerged regular pentagons.

Run with Python and SymPy. All polynomial gcds are over Q(zeta_5).
"""

from itertools import combinations, permutations
from sympy import QQ
from sympy.polys.rings import ring


FIELD = QQ.cyclotomic_field(5)
RING, z = ring("z", FIELD)
root = FIELD.unit
one = RING.one


def projection(power, phase):
    """z^2 times w+w^-1, with w=z^power*zeta_5^phase."""
    return z**(2+power) * root**(phase % 5) + z**(2-power) * root**(-phase % 5)


def data(mixed):
    own = [projection(0, i) for i in range(3)]
    moving = [projection(1, i) for i in range(5)]
    projections = moving if mixed else own + moving
    cross = [projection(2 if mixed else 1, i) for i in range(5)]
    lengths = [2*z**2-p for p in own[1:] + cross]
    return projections, lengths


def checked_shape(mixed):
    projections, labels = data(mixed)
    stats = {'branches': 0, 'admissible branches': 0}
    for i, j in combinations(range(3), 2):
        den = projections[i] - projections[j]
        for a, b in permutations(range(7), 2):
            stats['branches'] += 1
            num = labels[b] - labels[a]
            if not num or num == den or num == -den:
                continue
            quad = z**2*(num**2+den**2) - num*den*projections[i] - labels[a]*den**2
            assert quad, (mixed,i,j,a,b)
            candidate = quad.exquo(quad.gcd(quad.diff(z))).monic()
            excluded = z * (z**(20 if mixed else 10)-1) * num * den * (num-den) * (num+den)
            candidate = candidate.exquo(candidate.gcd(excluded))
            if candidate.degree() < 1:
                continue
            # At most one distinct pin label can be absent from the old seven.
            states = [(candidate, 0)]
            for h, proj in enumerate(projections):
                if h in (i, j):
                    continue
                updated = []
                for factor, misses in states:
                    rem = one
                    for label in labels:
                        equation = (label-labels[a])*den-num*(projections[i]-proj)
                        rem = (rem*(equation % factor)) % factor
                        if not rem:
                            break
                    good = factor.gcd(rem)
                    if good.degree() > 0:
                        updated.append((good, misses))
                    if misses == 0:
                        bad = factor.exquo(good)
                        if bad.degree() > 0:
                            updated.append((bad, 1))
                states = updated
                if not states:
                    break
            if states:
                stats['admissible branches'] += 1
                for factor, misses in states:
                    print('survivor', mixed, i, j, a, b, misses, factor.as_expr(), flush=True)
    return stats


if __name__ == '__main__':
    for kind in (False, True):
        print('mixed axis' if kind else 'pentagon axis', checked_shape(kind), flush=True)
