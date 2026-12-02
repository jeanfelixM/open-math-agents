"""Verify one near-Moore regular graph and its disjoint characteristic obstructions."""

from array import array
from itertools import product
from math import comb

import numpy as np


def add_edge(graph, u, v):
    assert u != v
    graph[u].append(v)
    graph[v].append(u)


def projective_flags(p):
    vectors = []
    for v in product(range(p), repeat=3):
        nonzero = [a for a in v if a]
        if nonzero and nonzero[0] == 1:
            vectors.append(v)
    flags = [[i for i, v in enumerate(vectors)
              if sum(a * b for a, b in zip(u, v)) % p == 0] for u in vectors]
    assert len(vectors) == p**2 + p + 1
    assert all(len(lines) == p + 1 for lines in flags)
    return flags


def nonincident_matching(flags):
    n = len(flags)
    owner = [-1] * n

    def assign(point, used):
        for line in range(n):
            if line in flags[point] or line in used:
                continue
            used.add(line)
            if owner[line] < 0 or assign(owner[line], used):
                owner[line] = point
                return True
        return False

    for point in range(n):
        assert assign(point, set())
    return [(u, line) for line, u in enumerate(owner)]


def column_graphs(m, h):
    half = m // 2
    blocks = (half - h) // 40
    filler = half - 40 * blocks
    template = [[] for _ in range(m)]
    forbidden = [[] for _ in range(m)]
    gadgets = []

    for offset in (0, half):
        for index in range(blocks):
            base = offset + 40 * index
            for p in (2, 3):
                flags = projective_flags(p)
                n = len(flags)
                for u, lines in enumerate(flags):
                    for line in lines:
                        add_edge(template, base + u, base + n + line)
                        add_edge(forbidden, base + u, base + n + line)
                if p == 2:
                    for side in (base, base + n):
                        for u in range(n):
                            add_edge(forbidden, side + u, side + (u + 1) % n)
                else:
                    for u, line in nonincident_matching(flags):
                        add_edge(forbidden, base + u, base + n + line)
                gadgets.append((base, p))
                base += 2 * n

        base = offset + 40 * blocks
        for i in range(filler):
            for step in (1, 2):
                add_edge(forbidden, base + i, base + (i + step) % filler)

    base = 40 * blocks
    for i in range(filler):
        add_edge(forbidden, base + i, half + base + (i + 1) % filler)
    omit = {offset + base + i for offset in (0, half) for i in range(h)}
    for u, row in enumerate(forbidden):
        assert len(row) == len(set(row)) == 5
        assert (u + half) % m not in row
        assert set(template[u]) <= set(row)
    return template, forbidden, gadgets, omit


def graph_instance(q=137, a=14):
    assert all(q % i for i in range(2, int(q**0.5) + 1))
    k = q - a + 7
    m = k + 6
    assert k % 2 == 0 and m <= q
    half = m // 2
    template, forbidden, gadgets, omit = column_graphs(m, 3 * a - 18)
    retained = [u for u in range(m) if u not in omit]
    marker = {u: m * q + i for i, u in enumerate(retained)}
    order = m * q + len(retained)
    assert order == k*k + a*k
    adj = [array("I") for _ in range(order)]

    supported = [set() for _ in range(m)]
    for u in range(half):
        if u in omit:
            continue
        twin = u + half
        supported[u] = set(range(k - len(template[u])))
        supported[twin] = {(u * twin - y) % q for y in supported[u]}

    for u in range(m):
        for w in range(u + 1, m):
            if w in forbidden[u]:
                continue
            for y in range(q):
                if w == u + half and y in supported[u]:
                    continue
                z = (u * w - y) % q
                add_edge(adj, q*u + y, q*w + z)
    for u in retained:
        for y in supported[u]:
            add_edge(adj, marker[u], q*u + y)
        for w in template[u]:
            if w > u:
                add_edge(adj, marker[u], marker[w])
    return adj, marker, gadgets, k


def verify(adj, marker, gadgets, k):
    order = len(adj)
    assert all(len(row) == len(set(row)) == k for row in adj)
    neighbors = np.asarray(adj, dtype=np.int32)
    assert neighbors.shape == (order, k)
    seen_vertices = set()
    for base, p in gadgets:
        flags = projective_flags(p)
        n = len(flags)
        vertices = {marker[base + i] for i in range(2*n)}
        assert not vertices & seen_vertices
        seen_vertices |= vertices
        for i, required in enumerate(flags):
            target = {marker[base+n+j] for j in required}
            actual = set(adj[marker[base+i]]) & vertices
            assert actual == target

    # For every source, count all endpoints of two-edge walks. Having k
    # returns to the source checks that its k incident arcs are reciprocated.
    # Repeated endpoints elsewhere are precisely the obstruction to C4-freeness.
    for u, first_neighbors in enumerate(neighbors):
        assert u not in first_neighbors
        counts = np.bincount(neighbors[first_neighbors].ravel(), minlength=order)
        assert counts[u] == k
        counts[u] = 0
        assert counts.max() <= 1
    print(f"{order:,} vertices, {order*k//2:,} edges, degree {k}")
    print(f"Checked {comb(order, 2):,} distinct unordered vertex pairs")
    print(f"Checked {len(gadgets)//2} disjoint pairs of projective-plane incidence graphs")


if __name__ == "__main__":
    verify(*graph_instance())
