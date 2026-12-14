"""Independent object-level and coefficient checks for the Narayana recurrence.

Run with Python 3.10+ and assertions enabled. No third-party packages.
Indices in a path count letters to the left of the gap. A word stores the
positive integer letter labels. Polynomial dictionaries map degrees to counts.
"""
from argparse import ArgumentParser
from collections import Counter
from functools import cache, lru_cache, partial
from itertools import combinations as choose, combinations_with_replacement as weak, product, permutations
from math import comb


def asc(word):
    return tuple(i for i in range(1, len(word)) if word[i - 1] < word[i])


def comaj(word):
    return sum(len(word) - i for i in asc(word))


def paths(d, n):
    def extend(prefix, counts):
        if len(prefix) == n * d:
            yield prefix
        else:
            for i, count in enumerate(counts):
                if count < (counts[i + 1] if i + 1 < d else n):
                    yield from extend(prefix + (i + 1,), counts[:i] + (count + 1,) + counts[i + 1:])
    yield from extend((), (0,) * d)


@cache
def path_poly(d, n):
    """Direct prefix DP. Do not use any recurrence for Narayana numbers."""
    @cache
    def complete(counts, prev):
        left = d * n - sum(counts)
        if not left:
            return {(0, 0): 1}
        out = Counter()
        for i in range(d):
            if counts[i] == (counts[i + 1] if i + 1 < d else n):
                continue
            is_asc = int(prev < i)
            nxt = counts[:i] + (counts[i] + 1,) + counts[i + 1:]
            for (k, g), mult in complete(nxt, i).items():
                out[k + is_asc, g + is_asc * left] += mult
        return out
    table = complete((0,) * d, d)
    complete.cache_clear()
    out = {}
    for (k, g), mult in table.items():
        out.setdefault(k, Counter())[g] += mult
    return out


@cache
def gaussian(m, h):
    if h < 0 or h > m:
        return Counter()
    if not h or h == m:
        return Counter({0: 1})
    return gaussian(m - 1, h) + Counter({g + m - h: v for g, v in gaussian(m - 1, h - 1).items()})


def mul(a, b, delta=0):
    out = Counter()
    for i, x in a.items():
        for j, y in b.items():
            out[i + j + delta] += x * y
    return out


def check_recurrence():
    cases = 0
    for d, length in [(2, 14), (3, 10), (4, 7), (5, 6), (6, 5), (7, 4), (8, 3)]:
        for n in range(1, length + 1):
            a, b = path_poly(d, n), path_poly(d, n - 1)
            bound = (n - 1) * (d - 1)
            assert max(a) == bound
            for k in range(bound + 1):
                assert a[k] == Counter({k * d * n - t: v for t, v in a[k].items()})
                lhs = mul(a[k], gaussian(n + d - 1, d))
                rhs, scalar = Counter(), 0
                for h in range(min(k, d) + 1):
                    m, j = bound - k + h, n + k + d - h - 1
                    coeff = mul(gaussian(m, h), gaussian(j, d - h), h * (n + k - 1))
                    rhs += mul(coeff, b.get(k - h, {}))
                    scalar += comb(m, h) * comb(j, d - h) * sum(b.get(k - h, {}).values())
                assert lhs == rhs, (d, n, k, lhs - rhs, rhs - lhs)
                assert sum(lhs.values()) == comb(n + d - 1, d) * sum(a[k].values()) == scalar
                cases += 1
    print("q-polynomial equalities and q=1 checks:", cases, flush=True)


def bars(size, count):
    for places in weak(range(size), count):
        yield tuple(places.count(i) for i in range(size))


def special(d, q):
    return {0, *asc(q), *(i for i, x in enumerate(q, 1) if x == d)}


def ordinary(d, q):
    return tuple(sorted(set(range(len(q) + 1)) - special(d, q)))


def long_grade(obj):
    w, u = obj
    return comaj(w) + sum(u)


def short_grade(d, n, obj):
    q, marked, u = obj
    h, k = len(marked), len(asc(q)) + len(marked)
    rev = ordinary(d, q)[::-1]
    return comaj(q) + sum(u) + h * (n + k - 1) + sum(rev.index(i) for i in marked) - comb(h, 2)


def bar_grade(vec):
    return sum(i * count for i, count in enumerate(reversed(vec)))


def move_stars(d, q, vec, u):
    """Write all stars before bars or in the last slot of a special gap."""
    specials = special(d, q)
    strings, marks, slot = [], [], 0
    for i, count in enumerate(vec):
        start = slot
        chars = ''
        for _ in range(count):
            chars += '*' * u.count(slot) + '|'
            slot += 1
        if i in specials:
            chars += '*' * u.count(slot)
            slot += 1
        elif '*' in chars:
            assert chars[-1] == '|'
            marks.append(i)
            chars = chars[:-1]
        # Audit the alternative version with an initial special slot, slots
        # after each bar, and first-bar deletion in marked ordinary gaps.
        original = '*' * u.count(start) if i in specials else ''
        for rank in range(start + (i in specials), slot):
            original += '|' + '*' * u.count(rank)
        if i not in specials and '*' in original:
            assert original[0] == '|'
            original = original[1:]
        assert chars == original
        strings.append(chars)
    assert all(0 <= j < slot for j in u)
    residual = []
    for rank, i in enumerate(sorted(specials.union(marks))):
        residual.extend([rank] * (strings[i].count('*') - (i in marks)))
    free = tuple(len(run) for run in '*'.join(strings).split('*'))
    assert len(free) == len(q) + d + 1 and sum(free) == sum(vec) - len(marks)
    return (q, tuple(marks), tuple(residual)), free


def restore_stars(d, short, free):
    q, marks, residual = short
    specials = special(d, q)
    stars = [0] * (len(q) + 1)
    for rank, i in enumerate(sorted(specials.union(marks))):
        stars[i] = residual.count(rank) + (i in marks)
    obj, vec, j, slot = [], [], 0, 0
    for i, m in enumerate(stars):
        slot += free[j]
        count = free[j]
        for _ in range(m):
            obj.append(slot)
            j += 1
            count += free[j]
            slot += free[j]
        count += i in marks
        slot += (i in marks) or (i in specials)
        vec.append(count)
        j += 1
    assert j == len(free)
    return q, tuple(vec), tuple(obj)


def rights(d, n, k):
    for q in paths(d, n - 1):
        h = k - len(asc(q))
        if not 0 <= h <= d:
            continue
        for subset in choose(ordinary(d, q), h):
            for residual in weak(range(n + k), d - h):
                yield q, subset, residual


def check_stars():
    count = 0
    for d, n, max_s in [(2, 1, 4), (2, 4, 4), (3, 3, 4), (4, 2, 4), (5, 2, 3)]:
        for s in range(max_s + 1):
            for q in paths(d, n - 1):
                for vec in bars(len(q) + 1, s - len(asc(q))) if len(asc(q)) <= s else ():
                    for u in weak(range(n + s), d):
                        obj, free = move_stars(d, q, vec, u)
                        assert restore_stars(d, obj, free) == (q, vec, u)
                        assert comaj(q) + bar_grade(vec) + sum(u) == short_grade(d, n, obj) + bar_grade(free)
                        count += 1
    reverse = 0
    for d, n, max_s in [(2, 1, 4), (2, 4, 4), (3, 3, 4), (4, 2, 4), (5, 2, 3)]:
        for s in range(max_s + 1):
            for k in range(s + 1):
                for obj in rights(d, n, k):
                    for free in bars(d * n + 1, s - k):
                        assert move_stars(d, *restore_stars(d, obj, free)) == (obj, free)
                        reverse += 1
    assert reverse == count
    print("Star/bar pairs checked from each side:", count, flush=True)


def compose(chain, side, obj):
    """Follow alternating edges. Distinguish the two edges meeting an interior node."""
    i = len(chain) - 1 if side else 0
    seen = set()
    while True:
        key = i, side, obj
        assert key not in seen, "a walk from an endpoint cycled"
        seen.add(key)
        side, obj = chain[i](side, obj)
        i += 1 if side else -1
        if not 0 <= i < len(chain):
            return side, obj
        side = 1 - side


def reversed_match(match, side, obj):
    side, obj = match(1 - side, obj)
    return 1 - side, obj


@cache
def edges(r):
    return tuple((i, j) for j in range(1, r) for i in reversed(range(j)))


def tri_grade(x, obj):
    rows, bits = obj
    r = len(x)
    assert len(rows) == r - 1 and len(bits) == comb(r, 2)
    row = x
    for lower in rows:
        assert len(lower) + 1 == len(row)
        assert all(row[i] <= y < row[i + 1] for i, y in enumerate(lower))
        row = lower
    return sum(map(sum, rows)) + sum((j - i) * b for (i, j), b in zip(edges(r), bits))


def d_grade(x, perm):
    assert sorted(perm) == list(range(len(x)))
    return sum(a * b for a, b in zip(x, perm))


def d_parity(perm):
    return sum(perm[i] < perm[j] for i, j in edges(len(perm))) % 2


def tour_grade(x, bits):
    assert len(bits) == len(edges(len(x)))
    return sum(x[edge[b]] for edge, b in zip(edges(len(x)), bits))


def tour_to_perm(x, side, obj):
    """Matching on tournament + negative exponents."""
    r = len(x)
    if side:
        return 0, tuple(int(obj[i] < obj[j]) for i, j in edges(r))
    winners = {pair: pair[b] for pair, b in zip(edges(r), obj)}
    degree = Counter(winners.values())
    for i, j in choose(range(r), 2):
        if degree[i] == degree[j]:
            swap = {i: j, j: i}
            relabel = lambda t: swap.get(t, t)
            new = {}
            for pair, w in winners.items():
                new[tuple(sorted(map(relabel, pair)))] = relabel(w)
            return 0, tuple(int(new[pair] == pair[1]) for pair in edges(r))
    return 1, tuple(degree[i] for i in range(r))


def lower_pair(x, side, obj):
    r = len(x)
    if not side:
        rows, bits = obj
        y, extra = rows[0], bits[-(r - 1):]
        payload = rows[1:], bits[:-(r - 1)]
    else:
        y, payload, extra = obj
    side, payload = triangle_to_perm(y, side, payload)
    if side:
        return 1, (y, payload, extra)
    rows, bits = payload
    return 0, ((y,) + rows, bits + extra)


def endpoint_pair(x, side, obj):
    r = len(x)
    if side:
        j = obj.index(0)
        a = obj[:j] + obj[j + 1:]
        y = tuple(x[i] if i < j else x[i + 1] - 1 for i in range(r - 1))
        eps = tuple(int(i >= j) for i in range(r - 1))
    else:
        y, perm, extra = obj
        a = tuple(p + 1 for p in perm)
        eps = tuple(extra[p] for p in perm)
        z = tuple(p + b for p, b in zip(y, eps))
        for i, value in enumerate(z):
            if x[i] < value < x[i + 1]:
                eps = eps[:i] + (1 - eps[i],) + eps[i + 1:]
                y = y[:i] + (value - eps[i],) + y[i + 1:]
                break
        else:
            for i in range(r - 2):
                if z[i] == z[i + 1]:
                    a = a[:i] + (a[i + 1], a[i]) + a[i + 2:]
                    break
            else:
                j, = (i for i in range(r) if x[i] not in z)
                return 1, a[:j] + (0,) + a[j:]
    # Bits stay fixed by position on a collision. Rebuild the labelled factors.
    by_label = tuple(eps[a.index(label)] for label in range(1, r))
    return 0, (y, tuple(v - 1 for v in a), by_label)


@lru_cache(maxsize=60000)
def triangle_to_perm(x, side, obj):
    if len(x) == 1:
        return (0, ((), ())) if side else (1, (0,))
    return compose([partial(lower_pair, x), partial(endpoint_pair, x)], side, obj)


@lru_cache(maxsize=60000)
def signed_triangle(x, side, obj):
    return compose([partial(triangle_to_perm, x),
                    partial(reversed_match, partial(tour_to_perm, x))], side, obj)


def triangles(x):
    if len(x) == 1:
        yield ()
    else:
        for row in product(*(range(a, b) for a, b in zip(x, x[1:]))):
            for sub in triangles(row):
                yield (row,) + sub


def check_triangles():
    count = Counter()
    tops = [x for r in range(1, 5) for x in choose(range(6), r)]
    tops.extend([(0, 1, 2, 3, 4), (0, 1, 3, 4, 5)])
    for x in tops:
        r = len(x)
        for bits in product(range(2), repeat=comb(r, 2)):
            for p in (None, *triangles(x)):
                a = int(p is None)
                obj = bits if a else (p, bits)
                grade = (tour_grade if a else tri_grade)(x, obj)
                parity = sum(bits) % 2
                direct = tour_to_perm if a else triangle_to_perm
                b, other = direct(x, 0, obj)
                assert direct(x, b, other) == (0, obj)
                if b:
                    assert grade == d_grade(x, other) and parity == d_parity(other)
                else:
                    assert grade == (tour_grade if a else tri_grade)(x, other)
                    assert parity != sum(other if a else other[1]) % 2
                b, other = signed_triangle(x, a, obj)
                assert signed_triangle(x, b, other) == (a, obj)
                assert grade == (tour_grade if b else tri_grade)(x, other)
                assert (a + parity + b + sum(other if b else other[1])) % 2 == 1
                count[a, b] += 1
    print("Signed endpoints for (2) by starting/ending side:", dict(count), flush=True)


def check_intermediate():
    """Include moves that may never lie on the walk from an outer endpoint."""
    def row_grade(u):
        y, p, bits = u
        return sum(y) + d_grade(y, p) + sum(a * b for a, b in enumerate(bits, 1))
    counts = Counter()
    for x in ((0, 2, 4, 6, 8), (1, 2, 4, 5, 6, 8), tuple(range(7))):
        r = len(x)
        reached = set()
        for y in product(*(range(a, b) for a, b in zip(x, x[1:]))):
            for p in permutations(range(r - 1)):
                for bits in product(range(2), repeat=r - 1):
                    u = y, p, bits
                    side, v = endpoint_pair(x, 0, u)
                    assert endpoint_pair(x, side, v) == (0, u)
                    parity = (d_parity(p) + sum(bits)) % 2
                    if side:
                        assert row_grade(u) == d_grade(x, v) and parity == d_parity(v)
                        assert v not in reached
                        reached.add(v)
                        counts["survive"] += 1
                    else:
                        assert all(a <= b < c for a, b, c in zip(x, v[0], x[1:]))
                        assert row_grade(u) == row_grade(v)
                        assert parity != (d_parity(v[1]) + sum(v[2])) % 2
                        counts["collision" if v[0] == y else "interior"] += 1
        assert reached == set(permutations(range(r)))
    print("Intermediate row inputs:", dict(counts), flush=True)
    x = (0, 2, 5, 8, 9, 15)
    reached = set()
    for bits in product(range(2), repeat=comb(len(x), 2)):
        side, v = tour_to_perm(x, 0, bits)
        assert tour_to_perm(x, side, v) == (0, bits)
        if side:
            assert tour_grade(x, bits) == d_grade(x, v) and sum(bits) % 2 == d_parity(v)
            assert v not in reached
            reached.add(v)
        else:
            assert tour_grade(x, bits) == tour_grade(x, v) and (sum(bits) + sum(v)) % 2
    assert reached == set(permutations(range(len(x))))
    print("Tournaments on six vertices:", 2 ** comb(len(x), 2), flush=True)


def top(d, s, n):
    return tuple(i + n * (i >= d) for i in range(d + s))


@lru_cache(maxsize=24000)
def triangle_from_grid(grid, height):
    d, s = len(grid), len(grid[0])
    def at(t, i):
        j = i + t - d
        if j < 0:
            return i
        if i >= d:
            return i + height
        return i + grid[i][j]
    return tuple(tuple(at(t, i) for i in range(d + s - t)) for t in range(1, d + s))


@lru_cache(maxsize=24000)
def grid_from_triangle(d, s, rows):
    return tuple(tuple(rows[d - i + b - 1][i] - i for b in range(s)) for i in range(d))


@lru_cache(maxsize=24000)
def conjugate(grid, width):
    return tuple(tuple(sum(cell >= threshold for cell in row) for threshold in range(width, 0, -1))
                 for row in grid)


def encode_box(d, n, s, side, obj, bits):
    grid, u = obj
    cross = conjugate(grid, s)
    assert conjugate(cross, n - side) == grid
    big = triangle_from_grid(cross, n - side)
    small = triangle_from_grid(tuple((v,) for v in u), n - 1 + side * s)
    return ((big, bits[0]), (small, bits[1]))


def decode_box(d, n, s, side, obj):
    (big, b), (small, c) = obj
    grid = conjugate(grid_from_triangle(d, s, big), n - side)
    u = tuple(a for (a,) in grid_from_triangle(d, 1, small))
    decoded = (grid, u), (b, c)
    assert encode_box(d, n, s, side, *decoded) == obj
    return decoded


def box_grade(obj):
    return sum(map(sum, obj[0])) + sum(obj[1])


@cache
def box_chain(d, n, s):
    def labels(side, which):
        result = []
        for i, j in edges(d + (1 if which else s)):
            if i < d <= j:
                # Common cross labels b=0,...,s. Within-group labels stay local.
                b = s * side if which else j - d + 1 - side
                result.append((2, i, b))
            else:
                result.append((which, i, j))
        return tuple(result)
    both = [[labels(side, which) for which in range(2)] for side in range(2)]
    merged = [left + right for left, right in both]
    assert set(merged[0]) == set(merged[1]) and len(set(merged[0])) == len(merged[0])
    def rewire(side, obj):
        lookup = dict(zip(merged[side], obj[0] + obj[1]))
        return 1 - side, tuple(tuple(lookup[e] for e in part) for part in both[1 - side])
    def factor(which, x, side, obj):
        newside, other = signed_triangle(x, side, obj[which])
        return newside, ((obj[0], other) if which else (other, obj[1]))
    return (
        partial(factor, 0, top(d, s, n)),
        partial(factor, 1, top(d, 1, n - 1)),
        rewire,
        partial(reversed_match, partial(factor, 1, top(d, 1, n + s - 1))),
        partial(reversed_match, partial(factor, 0, top(d, s, n - 1))),
    )


@lru_cache(maxsize=20000)
def bit_weight(r, bits):
    return sum((j - i) * b for b, (i, j) in zip(bits, edges(r)))


@lru_cache(maxsize=120000)
def reduce_box(d, n, s, side, obj):
    old, value = side, box_grade(obj)
    bits = (0,) * comb(d + s, 2), (0,) * comb(d + 1, 2)
    chain, seen = box_chain(d, n, s), set()
    while True:
        key = side, obj, bits
        assert key not in seen
        seen.add(key)
        parity = (side + sum(map(sum, bits))) % 2
        side, raw = compose(chain, side, encode_box(d, n, s, side, obj, bits))
        obj, bits = decode_box(d, n, s, side, raw)
        assert parity != (side + sum(map(sum, bits))) % 2
        aux = bit_weight(d + s, bits[0]) + bit_weight(d + 1, bits[1])
        assert box_grade(obj) + aux == value
        if not aux:
            assert side != old
            return obj
        assert box_grade(obj) < value
        obj = reduce_box(d, n, s, side, obj)
        side = 1 - side


def from_word(d, w, vec):
    rows = [[] for _ in range(d)]
    value = 0
    for i, x in enumerate(w):
        value += vec[i] + int(i > 0 and w[i - 1] < x)
        rows[d - x].append(value)
    return tuple(map(tuple, rows))


def to_word(d, s, rows):
    cells = sorted((value, i, j) for i, row in enumerate(rows) for j, value in enumerate(row))
    level = (0,) + tuple(v for v, _, _ in cells) + (s,)
    w = tuple(d - i for _, i, _ in cells)
    vec = tuple(b - a - (i in asc(w)) for i, (a, b) in enumerate(zip(level, level[1:])))
    assert min(vec) >= 0 and from_word(d, w, vec) == rows
    return w, vec


def check_rectangles():
    count = 0
    for d, s, n in product(range(2, 5), range(4), range(4)):
        x = top(d, s, n)
        minimum = sum(x[i] for i, j in edges(d + s))
        outputs = set()
        for rows in triangles(x):
            grid = grid_from_triangle(d, s, rows)
            assert triangle_from_grid(grid, n) == rows
            volume = sum(map(sum, rows)) - minimum
            assert volume == sum(map(sum, grid))
            flipped = conjugate(grid, n)
            assert grid == conjugate(flipped, s)
            w, vec = to_word(d, s, flipped)
            assert comaj(w) + bar_grade(vec) == volume
            assert (w, vec) not in outputs
            outputs.add((w, vec))
            count += 1
        assert outputs == {(w, vec) for w in paths(d, n) if len(asc(w)) <= s
                           for vec in bars(d * n + 1, s - len(asc(w)))}
    print("Triangle/grid/decorated word pairs:", count, flush=True)


def decorated_map(d, n, s, side, obj, vec):
    if side:
        w, vec, u = restore_stars(d, obj, vec)
    else:
        w, u = obj
    grid = from_word(d, w, vec)
    assert to_word(d, s, grid) == (w, vec)
    other, new = reduce_box(d, n, s, side, (grid, u))
    w, vec = to_word(d, s, other)
    return ((w, new), vec) if side else move_stars(d, w, vec, new)


@lru_cache(maxsize=30000)
def final_map(d, n, k, side, obj):
    grade = partial(short_grade, d, n) if side else long_grade
    out_grade = long_grade if side else partial(short_grade, d, n)
    value = grade(obj)
    vec, seen = (0,) * (d * n + 1), set()
    while True:
        key = obj, vec
        assert key not in seen
        seen.add(key)
        obj, vec = decorated_map(d, n, k, side, obj, vec)
        assert out_grade(obj) + bar_grade(vec) == value
        if not sum(vec):
            return obj
        assert 0 <= k - sum(vec) < k
        obj = final_map(d, n, k - sum(vec), 1 - side, obj)
        assert grade(obj) + bar_grade(vec) == value


def check_final(d, n, stop=None, reference=None):
    cases = 0
    if stop is None:
        stop = (d - 1) * (n - 1)
    for k in range(stop + 1):
        left = {(w, u) for w in paths(d, n) if len(asc(w)) == k for u in weak(range(n), d)}
        right = set(rights(d, n, k))
        forward = {obj: final_map(d, n, k, 0, obj) for obj in left}
        assert set(forward.values()) == right
        backward = {obj: final_map(d, n, k, 1, obj) for obj in right}
        assert all(backward[v] == w for w, v in forward.items())
        assert set(backward.values()) == left
        if reference is not None:
            for inp, out in forward.items():
                assert reference["forward"](d, n, *inp) == out
                assert reference["backward"](d, n, *out) == inp
        cases += len(left)
    print("Final pairs from both sides:", (d, n), "k up to", stop, "count", cases, flush=True)


if __name__ == "__main__":
    args = ArgumentParser(description=__doc__)
    args.add_argument("--size", type=int, nargs=3, metavar=("D", "N", "K"),
                      help="Run just the end-to-end maps at (D,N) through K. Large sizes can be slow.")
    args.add_argument("--compare", action="store_true",
                      help="Compare with the separately written bijection.py in this directory.")
    options = args.parse_args()
    size, reference = options.size, None
    if options.compare:
        from pathlib import Path
        from runpy import run_path
        other = Path(__file__).resolve().parent / "bijection.py"
        reference = run_path(str(other))
    if size is not None:
        check_final(*size, reference=reference)
        raise SystemExit
    check_recurrence()
    check_stars()
    check_triangles()
    check_intermediate()
    check_rectangles()
    for size in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (2, 4), (3, 3, 2), (4, 2, 2)]:
        check_final(*size, reference=reference)
    sample = ((3, 2, 3, 1, 2, 1), (0, 0, 0))
    expected = ((3, 2, 1), (2, 3), (0,))
    assert final_map(3, 2, 2, 0, sample) == expected
