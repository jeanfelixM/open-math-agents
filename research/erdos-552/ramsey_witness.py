"""Reconstruct the 994-vertex Ramsey coloring and check every pair of vertices."""

import itertools
from collections import Counter


def gf32_product(a, b):
    # GF(2)[t]/(t^5+t^2+1).
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & 32:
            a ^= 0b100101
    return result


def main():
    q = 32
    products = [[gf32_product(i, j) for j in range(q)] for i in range(q)]
    assert all(len(set(row)) == q for row in products[1:])
    plane = [(1, a, b) for a, b in itertools.product(range(q), repeat=2)]
    plane += [(0, 1, a) for a in range(q)] + [(0, 0, 1)]
    lines = [p for p in plane if p[0] == p[1] or p[0] == p[2]]
    poles = {(1, 1, 0), (1, 0, 1)}
    retained = set(p for p in lines if p not in poles)
    removed = set(lines) - set(sorted(retained)[:2])
    assert len(removed) == 2 * q - 1 and poles <= removed
    vertices = [p for p in plane if p not in removed]
    neighbors = [0] * len(vertices)
    for i, (a, b, c) in enumerate(vertices):
        for j in range(i):
            x, y, z = vertices[j]
            if products[a][x] ^ products[b][y] ^ products[c][z] == 0:
                neighbors[i] |= 1 << j
                neighbors[j] |= 1 << i
    common = max((neighbors[i] & neighbors[j]).bit_count()
                 for i in range(len(vertices)) for j in range(i))
    degrees = Counter(mask.bit_count() for mask in neighbors)
    assert len(vertices) == 994 and min(degrees) == 31 and common == 1
    print({"vertices": len(vertices), "degree_histogram": dict(sorted(degrees.items())),
           "max_common_neighbors": common,
           "max_blue_degree": len(vertices) - 1 - min(degrees)})


if __name__ == "__main__":
    main()
