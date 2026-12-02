"""Count rooted connected cube subsets through Q5 and remove the root by double counting."""

from fractions import Fraction


def direct(n):
    dimension = n - 4
    order = 1 << dimension
    neighbors = [sum(1 << (x ^ (1 << axis)) for axis in range(dimension))
                 for x in range(order)]
    # Every current set contains the origin. A connected larger set with the
    # origin admits a spanning-tree leaf distinct from the origin to delete.
    current = {1}
    for _ in range(1, n):
        following = set()
        for mask in current:
            boundary = 0
            todo = mask
            while todo:
                v = todo & -todo
                todo ^= v
                boundary |= neighbors[v.bit_length()-1]
            boundary &= ~mask
            while boundary:
                v = boundary & -boundary
                boundary ^= v
                following.add(mask | v)
        current = following
    positive = [sum(1 << x for x in range(order) if x & (1 << axis))
                for axis in range(dimension)]
    rooted = sum(all(mask & half for half in positive) for mask in current)
    # Count pairs (shape, distinguished cube vertex in shape) in two ways.
    assert rooted*order % n == 0
    return rooted, rooted*order // n


def conjecture(n):
    return (Fraction(2)**(n-7)*Fraction(n)**(n-9)*(n-4)*(n-5)*(n-6)
            *(n**6-14*n**5+65*n**4-189*n**3+594*n**2-1305*n+6832)/6)


if __name__ == '__main__':
    for n in range(5, 10):
        rooted, total = direct(n)
        assert total == conjecture(n)
        print(f'n={n}  rooted={rooted}  total={total}')
