"""Cross-check literal Dyck weights against the Bessel product, in rational arithmetic."""
from fractions import Fraction


def direct(k, penalty):
    # A monotone prefix can reach height k+1 only at time k.
    def visit(h):
        return 1 / (2 + h * penalty) if h <= k else Fraction(1)

    masses = {1: visit(1)}
    for step in range(1, 2 * k + 1):
        next_masses = {}
        for h, mass in masses.items():
            for new in (h - 1, h + 1):
                if step == 2 * k and new != 1:
                    continue
                if step < 2 * k and new <= 1:
                    continue
                next_masses[new] = next_masses.get(new, 0) + mass * visit(new)
        masses = next_masses
    return masses.get(1, 0)


def bessel_coefficients(cap, penalty):
    # A(t) = normalized J_nu(2 sqrt(t)/rho), A(0)=1.
    nu = 1 + 2 / penalty
    w1 = 1 / (2 + penalty)
    series = [Fraction(1)]
    quotient = [Fraction(0)]
    mountain = w1**2
    for k in range(1, cap + 1):
        series.append(-series[-1] / (penalty**2 * k * (nu + k)))
        # G A = -rho w1^2 t A'.
        coeff = -penalty * w1**2 * k * series[k]
        coeff -= sum(series[j] * quotient[k - j] for j in range(1, k))
        quotient.append(coeff)
        if k >= 2:
            mountain /= (2 + k * penalty)**2
        yield coeff + mountain * (1 - 1 / (2 + (k + 1) * penalty))


if __name__ == "__main__":
    for rho in map(Fraction, ("1/7", "2/3", "1", "2", "15/2")):
        for k, coefficient in enumerate(bessel_coefficients(20, rho), 1):
            assert coefficient == direct(k, rho), (k, rho)
    print("All 100 literal path coefficients agree with the corrected Bessel series.")
