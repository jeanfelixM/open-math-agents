"""Exact real-cyclotomic norm and trace obstruction for four-cycle/star Ramsey numbers."""

import argparse
from math import gcd, isqrt


def square_root(value):
    root = isqrt(value)
    if root * root != value:
        raise ArithmeticError("expected an exact square")
    return root


def compute(k):
    size = k * (k - 1) + 3
    x = k - 1
    # L_s(x) = z^s + z^-s for z+z^-1 = x.
    # Product[d|s, d>=3] psi_d(x)^2 is L_s(x)-2 after removing
    # the linear factors contributed by zeta=1 and (when s even) zeta=-1.
    previous, current = 2, x
    divisor_products = [1] * (size + 1)
    square_norm_orders = []
    integer_eigenvalues = set()
    for order in range(2, size + 1):
        previous, current = current, x * current - previous
        if order == 2:
            continue
        linear = (x - 2) * ((x + 2) if order % 2 == 0 else 1)
        numerator, remainder = divmod(current - 2, linear)
        assert remainder == 0
        norm, remainder = divmod(square_root(numerator), divisor_products[order])
        assert remainder == 0
        for multiple in range(2 * order, size + 1, order):
            divisor_products[multiple] *= norm
        if order not in (3, 4, 6) and isqrt(norm) ** 2 == norm:
            square_norm_orders.append(order)
    for mu in range(-2, 3):
        root = isqrt(x - mu)
        if root * root == x - mu:
            integer_eigenvalues.add(root)
    trace_divisor = gcd(*integer_eigenvalues) if integer_eigenvalues else 0
    obstructed = not square_norm_orders and (not trace_divisor or k % trace_divisor != 0)
    return (k, size, size - k, square_norm_orders, sorted(integer_eigenvalues), obstructed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("degrees", nargs="+", type=int)
    for degree in parser.parse_args().degrees:
        print(compute(degree), flush=True)
