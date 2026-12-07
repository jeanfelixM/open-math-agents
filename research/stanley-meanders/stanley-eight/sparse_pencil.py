"""Smooth plane section of each order-eight rotation block. NumPy and python-flint."""
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from flint import nmod_mat, nmod_poly

import commutant as c


def inverse_transform(values, root, prime):
    """Inverse finite Fourier transform, in ascending monomial order."""
    size = len(values)
    bits = size.bit_length() - 1
    assert 2**bits == size and pow(root, size // 2, prime) == prime - 1
    reverse = [int(format(i, f"0{bits}b")[::-1], 2) for i in range(size)]
    result = np.asarray(values, dtype=np.int64)[reverse].copy()
    for j in range(1, bits + 1):
        width = 2**j
        half = width // 2
        step = pow(root, -size // width, prime)
        factors = np.array([pow(step, i, prime) for i in range(half)], dtype=np.int64)
        blocks = result.reshape(-1, width)
        left = blocks[:, :half].copy()
        right = blocks[:, half:] * factors % prime
        blocks[:, :half] = (left + right) % prime
        blocks[:, half:] = (left - right) % prime
    return result * pow(size, -1, prime) % prime


def certificate(a, b):
    p, d = c.P, len(a)
    degree = d * (d - 1)
    size = 1 << degree.bit_length()
    assert (p - 1) % size == 0 and p**2 * 4 < 2**63
    root = pow(3, (p - 1) // size, p)
    assert pow(root, size // 2, p) == p - 1

    def resultant(t):
        # charpoly uses xI - (tA+B). This sign change preserves smoothness.
        poly = nmod_mat(((t * a + b) % p).tolist(), p).charpoly()
        return int(poly.resultant(poly.derivative()))

    values = [resultant(pow(root, j, p)) for j in range(size)]
    coefficients = inverse_transform(values, root, p)
    disc = nmod_poly(coefficients.tolist(), p)
    assert disc.degree() == degree
    assert disc.gcd(disc.derivative()).degree() == 0
    assert all(int(disc(t)) == resultant(t) for t in (0, 3, 5, 11))
    digest = sha256(','.join(map(str, coefficients[:degree + 1])).encode()).hexdigest()
    return {'size': d, 'degree': degree, 'samples': size, 'gcd_degree': 0, 'sha256': digest}


def main():
    words = c.matchings(8)
    index = {word: i for i, word in enumerate(words)}
    rotation = [index[c.image(word, 1, 1)] for word in words]
    reflection = [index[c.image(word, 0, -1)] for word in words]
    shape_ids = {partition: i for i, partition in enumerate(c.SHAPES)}

    @lru_cache(maxsize=None)
    def pair_type(u, v):
        return shape_ids[c.loop_type(words[u], words[v])]

    records = {}
    # Galois conjugacy and reflection give every other primitive character.
    for k, sign in ((0, 1), (0, -1), (8, 1), (8, -1),
                    (4, None), (2, None), (1, None)):
        basis = c.orbit_basis(rotation, reflection, pow(c.ROOT, k, c.P), sign)
        matrices = c.sector_matrices(basis, pair_type)
        a = matrices[shape_ids[(8,)]]
        b = matrices[shape_ids[(1, 7)]]
        record = certificate(a, b)
        records[f'{k},{sign}'] = record
        print(k, sign, record, flush=True)
    file = Path(__file__).with_name('sparse-certificate.json')
    file.write_text(json.dumps(records, indent=2) + '\n')


if __name__ == '__main__':
    main()
