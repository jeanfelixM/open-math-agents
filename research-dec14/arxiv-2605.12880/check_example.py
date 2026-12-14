"""Verify the (1,2,1) calculation using labelled linear extensions and SSYT."""
from collections import Counter
from itertools import permutations, product


def points(up):
    a = (1, 2)
    b = (2, 3)
    return [
        [(1,), (2,), (2,), (3,)],
        [a, (2,), (3,)],
        [b, (1,), (2,)],
        [(1, 2, 3), (2,)] if up else [a, b],
        [a, b] if up else [(1, 2, 3), (2,)],
    ]


def flag_and_filling(intervals, up):
    word = sum(intervals, ())
    arrows = []
    start = 0
    for interval in intervals:
        for i in range(len(interval) - 1):
            arrows.append((start + i, start + i + 1, up and interval[i] == 2))
        start += len(interval)
    flags = Counter()
    fillings = Counter()
    for order in permutations(range(4)):
        if all((order.index(i) > order.index(j)) == back for i, j, back in arrows):
            flags[tuple(word[i] for i in order)] += 1
    for val in product(range(4), repeat=4):
        if all((val[i] > val[j]) == back for i, j, back in arrows):
            fillings[tuple(sorted(val))] += 1
    return flags, fillings


def solve(rows):
    ic = [[1, 1, 1, 2, 1], [0, 1, 0, 1, 1], [0, 0, 1, 1, 1],
          [0, 0, 0, 1, 1], [0, 0, 0, 0, 1]]
    out = [None] * 5
    for i in reversed(range(5)):
        v = rows[i].copy()
        for j in range(i + 1, 5):
            for _ in range(ic[i][j]):
                v.subtract(out[j])
        assert all(multiplicity >= 0 for multiplicity in v.values())
        out[i] = +v
    return out


def schur(shape):
    cells = [(i, j) for i, length in enumerate(shape) for j in range(length)]
    result = Counter()
    for labels in product(range(4), repeat=4):
        t = dict(zip(cells, labels))
        if all(t.get((i, j-1), -1) <= t[i, j] and t.get((i-1, j), -1) < t[i, j]
               for i, j in cells):
            result[tuple(sorted(labels))] += 1
    return result


if __name__ == "__main__":
    H = schur((4,)) + schur((3, 1))
    E = schur((2, 1, 1)) + schur((1, 1, 1, 1))
    B = schur((3, 1)) + schur((2, 1, 1))
    J = schur((2, 2))
    vectors = []
    for up in (False, True):
        flags, fillings = zip(*(flag_and_filling(m, up) for m in points(up)))
        vectors.append(solve(flags))
        assert solve(fillings) == ([B, H, E, J, B] if up else [E, B, B, J, H])
    index = [vectors[1].index(value) for value in vectors[0]]
    assert sorted(index) == list(range(5))
    print("All checks passed. Equioriented to mixed, zero-based indices:", index)
