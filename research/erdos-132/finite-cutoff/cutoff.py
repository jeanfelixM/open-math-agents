"""Recover the integer witness in shijc25's source at commit 732642c.

Python's integer arithmetic is exact. The default run prints a certificate for
the decimal digit count of the unrestricted cutoff for two rare distances.
"""

from argparse import ArgumentParser


def angular(height, density, error):
    s = 16 * error * height + 1
    return 16 * error + 8 * error * density**2 * height**2 * s**2


def circle(k, exceptional):
    j = 8 * k
    d = 16 * k * j
    chord = 2 * (2 * k)**3 + 2
    return angular(2, k, j**2) + angular(chord, d, 2 * d) + 8 * k * (exceptional + 3) + 1


def cutoff(target):
    t = max(2, target)
    c = 4 * (4 * t - 3) * t
    k = 10**12 + 720000 * (72 * c)**2
    j = k + 2
    q = (k * j)**2
    retention = 8 * 72 * (4 * q**2 * j)
    density = 2 * c * retention
    big_k = 10**6 * density
    e = 100 * big_k
    m = 8 * big_k * (2 * e) + 1
    d = 2 * e + 4 * m
    height = angular(2 * big_k * ((2 * big_k * d)**2)**3, d, m**4) + 1
    two_circle = (10 * 8 * 8**4)**3
    s = (2 * j**2 + 4096 * q**19 * j + 4 * q**2 * j
         + two_circle * k**3 * (4 * q**2 * j)**4 + 100 * height * density + 1)
    f = 2 * s**6
    loc = 200 * f * c * 72 * s
    occ = 4000000 * (2 * e) * density
    conic_s = 24 * loc
    conic_limit = 30 * loc + 24 * loc * conic_s**4
    noncircle = 3 * loc * conic_limit + 3 * loc + 1
    locus_n = noncircle + 4 * loc + circle(loc, t)
    blocks = 100001 + 100000 * f**4 + 200 * f**2
    original = 1 + c * 48 * s * blocks + locus_n + circle(occ, t)
    return max(2 * t**2 + 3, 2 * t, original)


def decimal_digits(integer):
    # Find the exact count by integer comparisons, without decimal conversion.
    # 30103/100000 approximates log_10(2) from above.
    digits = (integer.bit_length() * 30103) // 100000 + 1
    while integer < 10**(digits - 1):
        digits -= 1
    while integer >= 10**digits:
        digits += 1
    assert 10**(digits - 1) <= integer < 10**digits
    return digits


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--target", type=int, default=2)
    target = parser.parse_args().target
    if target < 1:
        parser.error("target must be positive")
    value = cutoff(target)
    print("target", target)
    print("decimal digits in the sufficient threshold", decimal_digits(value))
    print("threshold mod 1000000007", value % 1000000007)

