"""Independent exact-arithmetic spot checks for second-order.md. Python 3.10+."""
from fractions import Fraction as Q
from itertools import product
from math import pi, log

BINS = (Q(0), Q(1,4), Q(3,4), Q(1))
TWICE_E = (0, 1, 2, 1)


def optimal_counts(m):
    """Exhaust choices, including ties. No greedy-increment assumption."""
    groups = {}
    for i in range(m + 1):
        for j in range(m - i + 1):
            k = m - i - j
            groups.setdefault(2*i*i + j*j + 2*k*k, []).append((i,j,k))
    energy = min(groups)
    assert 2*energy == m*m + TWICE_E[m%4]
    return groups[energy]


def verify_period(counts, den, trim_mode):
    m = sum(counts)
    a = Q(1, den*den)
    eta = Q(1, den)
    if trim_mode == 'fixed':
        edge, internal, advance = eta, 0, eta / 4
    elif trim_mode == 'scaled':
        # Optional quantitative refinement in the review. The end of
        # each bin is trimmed by a, each resulting piece by a/m.
        edge, internal, advance = a, a / m, a / (4*m)
    else:
        raise ValueError(trim_mode)

    pieces = []
    for i,n in enumerate(counts):
        if not n:
            continue
        lo, hi = BINS[i], BINS[i+1]
        if trim_mode == 'scaled':
            lo,hi = lo+edge, hi-edge
            pad = internal
        else:
            pad = edge
        length = (hi-lo) / n
        pieces.extend((lo + j*length + pad, lo + (j+1)*length - pad)
                      for j in range(n))

    chords = [((r-a/2,lo), (r+a/2,hi)) for r,(lo,hi) in enumerate(pieces)]
    chords.append(((m-1+BINS[1]+edge,1-a/2), (m-1+BINS[2]-edge,1+a/2)))
    start = chords[0][0]
    last = start[0]+m, start[1]+1
    assert all(x < X and y < Y for (x,y),(X,Y) in chords)
    secondary = [[],[]]
    for axis, reps in enumerate((m,1)):
        for period, center in product(range(-1,reps+2), ((1+a)/4,(3-a)/4)):
            l = period + center - a*a/2
            h = l + a*a
            assert not (l <= start[axis] <= h or l <= last[axis] <= h)
            if start[axis] < l < h < last[axis]:
                secondary[axis].append((l,h))
        assert len(secondary[axis]) == 2*reps

    index = [0,0]
    for (_,end), dest in zip(chords, [A for A,_ in chords[1:]]+[last]):
        x0,y0 = end
        x1,y1 = dest
        assert x1 - x0 >= advance and y1 - y0 >= advance
        if trim_mode == 'fixed':
            assert min(x1-x0, y1-y0) >= eta-a/2
        families = [[],[]]
        for axis in (0,1):
            while index[axis] < len(secondary[axis]):
                l,h = secondary[axis][index[axis]]
                if l >= dest[axis]:
                    break
                required = eta/2 if trim_mode == 'fixed' else advance
                assert end[axis]+required <= l < h <= dest[axis]-required
                families[axis].append((l,h))
                index[axis] += 1
        # All unspecified segments are axis-steps. Check every corner
        # advances monotonically, both before and after each crossing.
        x,y = x0,y0
        for l,h in families[0]:
            assert x <= l < h and h-l == a*a
            x,y = h,y+advance/len(families[0])
        if families[1]:
            assert x <= x1-advance
            x = x1-advance
        for l,h in families[1]:
            assert y <= l < h and h-l == a*a
            x,y = x+advance/len(families[1]),h
        assert x <= x1 and y <= y1
    assert index == [2*m,2]


def verify_clusters(counts, a):
    """Check cubic-log.md by traversing all endpoints in one lifted cycle."""
    m = sum(counts)
    G = a + 2*a*a
    B = 1-G
    center = (1+a)/4
    secondary = a*a

    def cluster(n):
        return [(n-center-secondary/2, n-center+secondary/2),
                (n-a/2, n+a/2),
                (n+center-secondary/2, n+center+secondary/2)]

    # All y-gaps and surviving intervals between consecutive primary centers.
    y_gaps = cluster(0)[2:] + cluster(1)[:2]
    cuts = [(a/2,a/2)] + y_gaps
    bins = [(cuts[i][1],cuts[i+1][0]) for i in range(3)]
    for i,(lo,hi) in enumerate(bins):
        assert hi-lo == B*(BINS[i+1]-BINS[i])
    y_gaps += [(lo+1,hi+1) for lo,hi in y_gaps]
    occupied = [i for i,n in enumerate(counts) if n]
    x_start, y_start = cluster(0)[0][0], bins[occupied[0]][0]
    x,y = x_start,y_start
    n = 0
    crossed = []
    for rank,i in enumerate(occupied):
        assert x == cluster(n)[0][0] and y == bins[i][0]
        slope = (bins[i][1]-bins[i][0])/(G*counts[i])
        for _ in range(counts[i]):
            for left,right in cluster(n):
                assert x <= left < right
                x,y = right,y+(right-left)*slope
            n += 1
        assert y == bins[i][1]
        x_next = cluster(n)[0][0]
        assert x_next-x == B/2
        y_next = bins[occupied[rank+1]][0] if rank+1 < len(occupied) else y_start+1
        passing = [(l,h) for l,h in y_gaps if y <= l < h <= y_next]
        assert 1 <= len(passing) <= 3
        secondary_count = sum(h-l == secondary for l,h in passing)
        assert secondary_count <= 2
        for lo,hi in passing:
            assert y <= lo < hi and hi-lo in (secondary,a)
            dx = a if hi-lo == secondary else B/2-secondary_count*a
            assert 0 < dx <= x_next-x
            crossed.append(hi-lo)
            x,y = x+dx,hi
        assert x <= x_next and y <= y_next
        x,y = x_next,y_next
    assert n == m and (x,y) == (x_start+m,y_start+1)
    assert sorted(crossed) == [secondary,secondary,a]


def bound_J(N=1_000_000, scale=10**24):
    """Direct moments of E(m+z), enclosing J with signed integer rounding.

    For z between 0 and 1 we have E=E_m(1-z)+E_{m+1}z+z(1-z)/2.
    Expand (m+1+z)^(-3) in z/(m+1) and integrate each term.
    From the first-order term onward the terms decrease in magnitude.
    Even truncations give upper bounds, odd truncations lower bounds.
    Use 0 <= E <= 9/8 to enclose the tail from N to infinity.
    """
    lower = upper = 0
    for m in range(1,N):
        K = (64 if m < 8 else 18 if m < 32 else 10 if m < 128
             else 6 if m < 1000 else 2 if m < 100000 else 0)
        e,f = TWICE_E[m%4], TWICE_E[(m+1)%4]
        power = (m+1)**3
        total = 0
        for k in range(K+2):
            num = e*(k+3) + f*(k+1)*(k+3) + (k+1)
            den = 4*(k+3)*power
            total += ((-scale if k%2 else scale)*num) // den
            if k == K:
                upper += total + k+1
            power *= m+1
        lower += total
    return Q(lower,scale), Q(upper,scale) + Q(9,16*(N+1)**2)


if __name__ == '__main__':
    runs = cluster_runs = 0
    for m in range(1,65):
        for triple in optimal_counts(m):
            for den,mode in product((256,1024),('fixed','scaled')):
                verify_period(triple,den,mode)
                runs += 1
            for den in (20,1000,1_000_000):
                verify_clusters(triple,Q(1,den))
                cluster_runs += 1
    print(f'{runs} rational period checks passed')
    print(f'{cluster_runs} additional rational cluster checks passed')
    low,high = bound_J()
    print('J enclosure, rounded outwards at 15 decimal places:')
    print(low*10**15//1, -((-high)*10**15//1), 'times 10^(-15)')
    gamma = 0.5772156649015329
    predicted_J = (gamma+log(2)+pi/4)/2 - 15/16
    assert float(low) < predicted_J < float(high)
    print('closed form J, floating point:', predicted_J)
    print('finite coefficient, floating point:', 4/pi*(15/8 + 7/4 - 2*predicted_J))
