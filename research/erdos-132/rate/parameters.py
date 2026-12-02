"""Reproduce the scale calculations in the rare-distance manuscripts.

Default: display degrees as functions of the desired number of rare lengths.
--exact-prior T: compute the two earlier integer cutoff witnesses and print
their bit lengths. The new proof uses absolute incidence constants and only its
degrees, not an absolute integer cutoff, are computed here.
"""

import argparse
from dataclasses import dataclass


@dataclass(frozen=True)
class Order:
    """Degree of growth in the target variable; all leading terms are positive."""

    degree: int

    def __add__(self, other):
        return Order(max(self.degree, degree(other)))

    __radd__ = __add__

    def __mul__(self, other):
        return Order(self.degree + degree(other))

    __rmul__ = __mul__

    def __pow__(self, power):
        return Order(self.degree * power)

    def __sub__(self, bounded):
        assert isinstance(bounded, int)
        return self

    def __mod__(self, modulus):
        assert modulus == 2
        return 1  # Bounded parity correction in the even block size.


def degree(x):
    return x.degree if isinstance(x, Order) else 0


def largest(*items):
    if any(isinstance(x, Order) for x in items):
        return Order(max(map(degree, items)))
    return max(items)


def angular_threshold(h, d, k):
    return 16*k + 8*k*d**2*h**2*(16*k*h+1)**2


def circle_cutoff(k, t):
    j = 8*k
    d = 16*k*j
    enlarged = 2*(2*k)**3+2
    return angular_threshold(2, k, j**2) + angular_threshold(enlarged, d, 2*d) + 8*k*(t+3)+1


def shijc25(target):
    # shijc25.lean lines 18–23, 3664–3667, 4999–5003, 6470, 6518–6531,
    # 6877–6883, 7637–7651, 7709–7722, and the final wrapper at line 6102.
    t = largest(2, target)
    c = 4*(4*t-3)*t
    k = 10**12 + 720000*(72*c)**2
    j = k+2
    q = (k*j)**2
    retention = 8*72*(4*q**2*j)
    density = 2*c*retention
    cap = 10**6*density
    e = 100*cap
    m = 8*cap*(2*e)+1
    d = 2*e+4*m
    phase = (2*cap)*((2*cap*d)**2)**3
    h0 = angular_threshold(phase, d, m**4)+1
    circle_constant = (10*8*8**4)**3
    s = 2*j**2 + 4096*q**19*j + 4*q**2*j + circle_constant*k**3*(4*q**2*j)**4 + 100*h0*density+1
    f = 2*s**6
    loc = 200*f*c*72*s
    occ = 4000000*(2*e)*density
    conic = 3*loc*(30*loc+24*loc*(24*loc)**4) + 3*loc+1
    minimum_blocks = 100001+100000*f**4+200*f**2
    loss = conic+4*loc+circle_cutoff(loc, t)
    witness = 1 + c*48*s*minimum_blocks + loss + circle_cutoff(occ, t)
    return {"K": cap, "H0": h0, "s": s, "F": f, "loc": loc,
            "N": largest(witness, 2*t, 2*t**2+3)}


def factory(target, *, substitute_layer=True):
    # factory.lean lines 5279–5282, 5406–5427, 5686–5707, 8618–8633,
    # 8782–8788. The constant 3+2*t^2 supplies the initial alphabet bound.
    t = target
    layer_inverse = t*(4*t-3)+1
    k = largest(2, t, layer_inverse) if substitute_layer else t
    alpha = 4*k*(2*k-1)
    kappa = 10**7*alpha**2
    j = 2*kappa+2
    q = (kappa*j)**2
    retention = 4*q**2*j
    beta = 6*alpha*retention
    cap = 10**6*beta
    m = 1600*cap**2+1
    h = 6000**3*2**68*cap**24*m**34
    base = largest(2*j**2, 4096*q**19*j, 96**3*kappa**3*retention**4, 100*h*beta)
    s = base + 2 - base % 2
    f = 2*s**6
    xi = largest(10**5*alpha*s*f, 8*10**8*cap*beta)
    conic_constant = 16*758**3
    big_n = largest(2*(k-1)**2+3, 3840**3*(xi+1)**10+4*(xi+1)*(k-1),
                    conic_constant*xi**4, 4*xi+1, 3*10**6*alpha*s*f**4+1)
    return {"K": cap, "H": h, "s": s, "F": f, "xi": xi,
            "N": big_n+3+2*t**2}


def compressed(target, *, chunk_bound):
    # Constants suppressed here. The proof uses fixed positive sufficiently
    # large multipliers; values returned from this function are degrees only.
    assert isinstance(target, Order)
    c = target**2
    k = c
    density = c*k**3
    cap = density
    scale = largest(k**15, cap**15*(k**3 if chunk_bound else density))
    small_loci = (c*k**6)**4
    big_circle_x = c*k**4
    final_circle_x = cap*density
    big_circles = big_circle_x**10 + target*big_circle_x
    circle_cap = final_circle_x**10 + target*final_circle_x
    equal_rotations = c*scale**3*k**4
    relative_motions = c*scale**3*k**8
    return {"K": cap, "s": scale, "small conics": small_loci,
            "large circles": big_circles, "occupancy": circle_cap,
            "equal rotations": equal_rotations, "relative motions": relative_motions,
            "N": largest(target**2, c*scale, small_loci, big_circles,
                         circle_cap, equal_rotations, relative_motions)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exact-prior", type=int, metavar="T")
    args = parser.parse_args()
    variable = Order(1)
    reports = [
        ("shijc25 direct", shijc25(variable), 614504),
        ("Factory bigN before layer substitution", factory(variable, substitute_layer=False), 247400),
        ("Factory direct wrapper", factory(variable), 494800),
        ("Compressed, earlier width estimate", compressed(variable, chunk_bound=False), 402),
        ("Compressed, retained chunks", compressed(variable, chunk_bound=True), 396),
    ]
    for label, values, expected in reports:
        assert degree(values["N"]) == expected
        print(label, {key: degree(value) for key, value in values.items()})

    if args.exact_prior is not None:
        if args.exact_prior < 2:
            parser.error("T must be at least 2")
        for label, formula in (("shijc25", shijc25), ("Factory", factory)):
            witness = formula(args.exact_prior)["N"]
            print(f"{label} cutoff for {args.exact_prior} rare distances: {witness.bit_length():,} bits")


if __name__ == "__main__":
    main()
