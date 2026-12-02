"""Exhaust all cells of the continuous two-variable arc-packing LP."""

from fractions import Fraction


def exact_optimum(h):
    # theta = t/K, w = 1/K. Cells fix every floor(d*theta), 1 <= d < h.
    endpoints = sorted({Fraction(j, d) for d in range(1, h) for j in range(d + 1)})
    optimum = None
    witness = None
    inequalities = 0
    for left, right in zip(endpoints, endpoints[1:]):
        theta = (left + right) / 2
        floors = [(d, int(d * theta)) for d in range(1, h)]
        maximum_num, maximum_den = 0, 1
        for d, j in floors:
            for e, k in floors:
                # Eliminate theta between row d's lower and row e's upper bound.
                numerator = h * d + (h - d) * e
                denominator = d * (k + 1) - e * j
                assert denominator > 0
                if numerator * maximum_den > maximum_num * denominator:
                    maximum_num, maximum_den = numerator, denominator
                inequalities += 1
        circumference = Fraction(maximum_num, maximum_den)
        if optimum is None or circumference < optimum:
            optimum = circumference
            witness = max((j * circumference + h - d) / d for d, j in floors)
    assert all(h - d <= (d * witness) % optimum <= optimum - h for d in range(1, h))
    return optimum, witness, len(endpoints) - 1, inequalities


def formula(h):
    if h % 2:
        return (3 * h * h + 1) // 4
    m = h // 2
    if h == 2:
        return 3
    if h == 6:
        return 30
    return 3 * m * m + (1 if m % 2 == 0 else 4)


if __name__ == "__main__":
    total_cells = 0
    total_inequalities = 0
    for h in range(2, 41):
        optimum, witness, cells, inequalities = exact_optimum(h)
        assert optimum == formula(h)
        print(f"h={h:2}  K={int(optimum):4}  t={witness}")
        total_cells += cells
        total_inequalities += inequalities
    print(f"{total_cells:,} feasible-parameter cells, "
          f"{total_inequalities:,} rational inequalities checked.")
