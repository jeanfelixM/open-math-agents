"""Exhaustive checks of the path encoding and its equal-sum witnesses."""

from collections import Counter, defaultdict
from itertools import product
from math import comb
from random import Random


def audit_language(base, length, mask, digit_positions):
    """Represent each state by the bit mask of its allowed suffixes."""
    words = list(product(range(base), repeat=length))
    accepted = {w for i, w in enumerate(words) if mask >> i & 1}
    value = lambda w: sum(d*base**j for d, j in zip(w, digit_positions))
    representations = Counter(value(x)+value(y) for x in accepted for y in accepted)
    cap = max(representations.values())
    paths = {}
    layers = [set() for _ in range(length+1)]
    for w in accepted:
        path = [mask]
        for i, digit in enumerate(w):
            bits = base**(length-1-i)
            path.append((path[-1] >> (digit*bits)) & ((1 << bits)-1))
        assert path[-1] == 1
        paths[w] = path
        for i, q in enumerate(path):
            layers[i].add(q)
    width = max(map(len,layers))
    codes = set()
    most_marks = 0
    for word, path in paths.items():
        code = []
        pieces = []
        start = 0
        for end in range(1,length+1):
            possible = {w[start:end] for w in accepted
                        if paths[w][start] == path[start] and paths[w][end] == path[end]}
            original = word[start:end]
            assert original in possible
            if len(possible) >= 2:
                other = next(x for x in possible if x != original)
                pieces.append((original, other))
                code.append((end, path[end-1], word[end-1]))
                start = end
        assert len(code) <= cap.bit_length()-1 and tuple(code) not in codes
        codes.add(tuple(code))
        most_marks = max(most_marks, len(code))
        pairs = set()
        totals = set()
        suffix = word[start:]
        for choices in product(range(2),repeat=len(pieces)):
            left = sum((p[i] for p,i in zip(pieces,choices)), ()) + suffix
            right = sum((p[1-i] for p,i in zip(pieces,choices)), ()) + suffix
            assert left in accepted and right in accepted
            pairs.add((left,right))
            totals.add(value(left)+value(right))
        assert len(pairs) == 2**len(code) and len(totals) == 1
        assert representations[totals.pop()] >= len(pairs)
    s = cap.bit_length()-1
    assert len(accepted) <= sum(comb(length,i)*(base*width)**i
                                for i in range(min(s,length)+1))
    return len(accepted), most_marks


def check_constructions():
    cases = []
    for p in (3,5,7,11):
        half = 1 << (2*p-1).bit_length()
        sidon = [half*j + j*j%p for j in range(p)]
        for s in (1,2,3):
            radix = half**2
            elements = [sum(x*radix**i for i,x in enumerate(blocks))
                        for blocks in product(sidon, repeat=s)]
            counts = Counter(x+y for x in elements for y in elements)
            assert len(set(elements)) == p**s and max(counts.values()) == 2**s
            cases.append((p,s,len(elements),max(counts.values())))
    return cases


def audit_adaptive(rng, m):
    """Test variable-length paths with adaptive queries, early exits and merges."""
    root = ((1 << m)-1, 0)
    graph = {}

    def build(q):
        if q in graph:
            return
        available, _ = q
        indices = [i for i in range(m) if available >> i & 1]
        i = rng.choice(indices)
        remaining = available ^ (1 << i)
        next_states = []
        for digit in (0,1):
            keep = remaining
            if keep and rng.randrange(3)==0:
                keep &= rng.randrange(1 << m)
            if not keep or rng.randrange(7)==0:
                target = rng.choice(('T','F'))
            else:
                target = (keep,rng.randrange(2))
                build(target)
            next_states.append(target)
        graph[q] = i,next_states

    build(root)
    fibers = defaultdict(list)
    for x in range(1 << m):
        q = root
        edges = []
        while q not in ('T','F'):
            i, successors = graph[q]
            digit = x >> i & 1
            edges.append((q,digit))
            q = successors[digit]
        if q=='T':
            fibers[tuple(edges)].append(x)
    if not fibers:
        return 0
    inputs = {x for xs in fibers.values() for x in xs}
    cap = max(Counter(x+y for x in inputs for y in inputs).values())
    segments = defaultdict(set)
    for path in fibers:
        nodes = [q for q,d in path]+['T']
        for lo in range(len(path)):
            for hi in range(lo+1,len(path)+1):
                segments[nodes[lo],nodes[hi]].add(path[lo:hi])
    codes = set()
    for path, xs in fibers.items():
        assert len(xs) == 1 << (m-len(path)) and len(xs) <= cap
        nodes = [q for q,d in path]+['T']
        marks, blocks, lo = [], [], 0
        for hi in range(1,len(nodes)):
            routes = segments[nodes[lo],nodes[hi]]
            if len(routes)>1:
                route = path[lo:hi]
                alternate = next(r for r in routes if r!=route)
                marks.append(path[hi-1])
                blocks.append((route,alternate))
                lo=hi
        code = frozenset(marks)
        assert len(code)==len(marks) and code not in codes
        codes.add(code)
        variables = {graph[q][0] for q,d in path[lo:]}
        fixed_suffix = sum(d << graph[q][0] for q,d in path[lo:])
        values = []
        for block in blocks:
            used = {graph[q][0] for route in block for q,d in route}
            assert used.isdisjoint(variables)
            variables |= used
            values.append([sum(d << graph[q][0] for q,d in route) for route in block])
        pairs = {(fixed_suffix+sum(v[i] for v,i in zip(values,bits)),
                  fixed_suffix+sum(v[1-i] for v,i in zip(values,bits)))
                 for bits in product(range(2),repeat=len(values))}
        assert all(x in inputs and y in inputs for x,y in pairs)
        assert len({x+y for x,y in pairs})==1 and len(pairs)==2**len(marks)<=cap
    E=2*len(graph)
    s=cap.bit_length()-1
    assert len(inputs)<=cap*sum(comb(E,j) for j in range(min(s,E)+1))
    return len(fibers)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    rng = Random(28)
    counts = defaultdict(int)
    lengths = ((2,1),(2,2),(2,3),(2,4),(3,2))
    for base,m in lengths:
        for mask in range(1,1 << (base**m)):
            positions = list(range(m))
            rng.shuffle(positions)
            paths, depth = audit_language(base,m,mask,positions)
            counts['languages'] += 1
            counts['paths'] += paths
            counts['max_depth'] = max(depth,counts['max_depth'])
    for _ in range(300):
        base,m = 3,3
        mask = rng.randrange(1,1 << (base**m))
        positions = list(range(m))
        rng.shuffle(positions)
        paths,depth = audit_language(base,m,mask,positions)
        counts['languages'] += 1
        counts['paths'] += paths
        counts['max_depth'] = max(depth,counts['max_depth'])
    print(dict(counts))
    print('Sidon block checks (prime, blocks, size, maximum ordered multiplicity):')
    print(check_constructions())
    print('Adaptive accepting paths checked across 500 read-once programs:',
          sum(audit_adaptive(rng, rng.randrange(5,9)) for _ in range(500)))
