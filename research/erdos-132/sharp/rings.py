"""High-precision check of Fishburn's examples against the exact formula.

The analytic list ordering and attainment proof are in fishburn-exact.md.
This numerical check uses mpmath and explicitly counts pair distances.
"""
from itertools import combinations
from mpmath import mp

mp.dps = 65


def test_order(n):
    k = (n + 1) // 2
    theta = mp.pi / k
    c = mp.cos(theta)
    inner = (c + mp.sqrt(c*c + 3)) / 3 if k % 2 == 0 else 2*mp.cos(theta/2)-1
    assert c < inner < 1
    # Delete the last site at odd orders. All remaining vertices are extreme.
    sites = [(1 if j % 2 == 0 else inner) * mp.expj(j*theta) for j in range(n)]
    # Sixty-five-digit arithmetic; distinguish values at forty decimals.
    labels = {int(mp.nint((abs(p-q)**2) * 10**40)) for p,q in combinations(sites,2)}
    expected = k + k//2 - 1
    assert len(labels) == expected, (n, len(labels), expected)


if __name__ == "__main__":
    for n in list(range(14, 89)) + [100, 101, 182, 183, 200, 201]:
        test_order(n)
    print("81 extremal polygons passed the 65-digit pair-distance check.")
