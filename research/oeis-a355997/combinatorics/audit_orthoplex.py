"""Directly grow connected subsets of a Boolean cube through its origin."""

from fractions import Fraction


def rooted_connected_count(n, d):
    vertex_count = 1 << d
    neighbors = [sum(1 << (x ^ (1 << j)) for j in range(d))
                 for x in range(vertex_count)]

    def grow(remaining, available, excluded, used_axes):
        if used_axes.bit_count() + remaining < d:
            return 0
        if remaining == 0:
            return int(used_axes == vertex_count - 1)
        total = 0
        while available:
            bit = available & -available
            available ^= bit
            excluded |= bit
            vertex = bit.bit_length() - 1
            new_available = available | (neighbors[vertex] & ~excluded)
            total += grow(remaining - 1, new_available, excluded, used_axes | vertex)
        return total

    if n > vertex_count:
        return 0
    return grow(n - 1, neighbors[0], 1, 0)


def conjecture(n):
    polynomial = n**6 - 14*n**5 + 65*n**4 - 189*n**3 + 594*n**2 - 1305*n + 6832
    return (Fraction(2)**(n-7) * Fraction(n)**(n-9)
            * (n-4)*(n-5)*(n-6) * polynomial / 6)


if __name__ == "__main__":
    for n in range(5, 11):
        d = n - 4
        rooted = rooted_connected_count(n, d)
        total = Fraction(rooted * 2**d, n)
        print(f"n={n} d={d} rooted={rooted} total={total}", flush=True)
        assert total == conjecture(n)
