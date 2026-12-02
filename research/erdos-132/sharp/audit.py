"""Check threshold degrees and exact exceptional extremizers."""
from fractions import Fraction
from itertools import combinations


def regular(m, center):
    counts = {}
    for i, j in combinations(range(m), 2):
        step = min(j - i, m + i - j)
        counts[step] = counts.get(step, 0) + 1
    if center:
        label = m // 6 if m % 6 == 0 else "radius"
        counts[label] = counts.get(label, 0) + m
    n = m + int(center)
    return sum(v <= n for v in counts.values())


def extremizers():
    for m in range(5, 401):
        assert regular(m, False) == m // 2
        if m % 6 == 0:
            assert regular(m, True) == (m + 1) // 2 - 1
    cases = 0
    for order in range(4, 17):
        for mask in range(1, 1 << (order - 1)):
            phases = [0] + [j for j in range(1, order) if mask & (1 << (j-1))]
            m = len(phases)
            if m < 3:
                continue
            counts = {}
            for i, j in combinations(phases, 2):
                k = min(j-i, order+i-j)
                counts[k] = counts.get(k, 0) + 1
            r = order // 6 if order % 6 == 0 else "radius"
            counts[r] = counts.get(r, 0) + m
            assert sum(v <= m + 1 for v in counts.values()) >= (m+1)//2-1
            cases += 1
    return cases


def degrees():
    # m is the convex sample size. Each budget is m**a >= const*k**b.
    budgets = {
        "relative motions": (1, 15*3+2),
        "rotation conflicts": (1, 15*2+5),
        "small conics": (Fraction(1,4), 6+Fraction(3,4)),
        "exceptional circle union": (Fraction(1,8), 4+Fraction(7,8)),
        "dyadic occupancy": (Fraction(1,8), 1+Fraction(7,8)),
        "radial energy main term": (Fraction(1,6), 1+Fraction(1,6)),
        "radial energy linear term": (Fraction(3,4), 1+Fraction(1,4)),
    }
    required = {name: Fraction(b,a) for name,(a,b) in budgets.items()}
    assert max(required.values()) == 47
    assert 2*(1+max(required.values())) == 96
    assert Fraction(1,96)-Fraction(1,396) == Fraction(25,3168)
    return required


if __name__ == "__main__":
    for label, exponent in degrees().items():
        print(f"{label}: {exponent}")
    print(f"Checked {extremizers()} cyclic subsets plus centre and regular extremizers through 400")
