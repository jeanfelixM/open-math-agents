"""Enumerate six distinct tangent sites with at most eight unsigned differences."""

from fractions import Fraction
from itertools import combinations, permutations
from math import gcd


def primitive(row):
    div = gcd(*row)
    if not div:
        return tuple(row)
    if next(x for x in row if x) < 0:
        div = -div
    return tuple(x // div for x in row)


def normal_rows(rows, width):
    rows = [tuple(row) for row in rows]
    head = 0
    for column in range(width):
        pivot = next((i for i in range(head, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[head], rows[pivot] = rows[pivot], rows[head]
        top = rows[head]
        for i, row in enumerate(rows):
            if i != head and row[column]:
                rows[i] = primitive([top[column] * x - row[column] * y
                                     for x, y in zip(row, top)])
        head += 1
        if head == len(rows):
            break
    return tuple(primitive(row) for row in rows[:head])


def equation(i, j, k, l, n):
    return tuple((a == i) + (a == l) - (a == j) - (a == k) for a in range(1, n))


def projected_points(rows, n):
    pivots = [next(i for i, x in enumerate(row) if x) for row in rows]
    free = [i for i in range(n - 1) if i not in pivots]
    points = [(0,) * len(free)]
    for i in range(n - 1):
        if i in free:
            points.append(tuple(int(i == j) for j in free))
        else:
            row = rows[pivots.index(i)]
            points.append(tuple(Fraction(-row[j], row[i]) for j in free))
    return points


def capacities(points, weights):
    result = {}
    for x, u in zip(points, weights):
        for y, v in zip(points, weights):
            delta = tuple(b - a for a, b in zip(x, y))
            result[delta] = max(result.get(delta, 0), u, v)
    return sum(result.values())


def det(u, v):
    return u[0]*v[1] - u[1]*v[0]


def affine_name(points, weights):
    names = []
    for origin, x, y in permutations(points, 3):
        pts = [(u - origin[0], v - origin[1]) for u, v in points]
        a = (x[0] - origin[0], x[1] - origin[1])
        b = (y[0] - origin[0], y[1] - origin[1])
        area = det(a, b)
        if area:
            names.append(tuple(sorted((Fraction(det(p,b), area),
                                       Fraction(det(a,p), area), w)
                                      for p,w in zip(pts,weights))))
    return min(names)


def catalogue(n):
    relations = [equation(i,j,j,k,n) for i,j,k in combinations(range(n), 3)]
    relations += [equation(*indices,n) for indices in combinations(range(n), 4)]
    possible = set()
    for rank in range(n-2):
        for basis in combinations(relations, rank):
            rows = normal_rows(basis,n-1)
            if len(rows) == rank:
                possible.add(rows)
    names = {}
    for rows in possible:
        pts = projected_points(rows,n)
        if len(set(pts)) != n:
            continue
        for cuts in combinations(range(1,6),n-1):
            stops = (0,) + cuts + (6,)
            weights = tuple(b-a for a,b in zip(stops,stops[1:]))
            lower = capacities(pts,weights)
            if lower <= 17:
                assert len(pts[0]) == 2
                names[affine_name(pts,weights)] = lower
    print(f"{n} positions: {len(possible)} relation spaces, {len(names)} weighted models")
    return names


def main():
    known = {
        3: [([(0,0),(1,0),(0,1)], [2,2,2], 14)],
        4: [([(0,0),(1,0),(0,1),(1,1)], [2,1,1,2], 16)],
        5: [],
        6: [(points, [1]*6, count) for points,count in [
            ([(i,j) for i in range(3) for j in range(2)],15),
            ([(i,0) for i in range(4)]+[(i,1) for i in range(2)],17),
            ([(0,0),(0,1),(1,0),(1,1),(1,2),(2,1)],17),
            ([(0,0),(0,1),(1,1),(2,1),(3,1),(3,2)],17)]]
    }
    for n in range(3,7):
        models = catalogue(n)
        expected = {affine_name(p,w):c for p,w,c in known[n]}
        if models != expected:
            for name,count in models.items():
                print(count, " ".join(f"({x},{y};{w})" for x,y,w in name))
        assert models == expected


if __name__ == "__main__":
    main()
