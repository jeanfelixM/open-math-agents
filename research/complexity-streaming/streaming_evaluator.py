"""A fixed evaluator and a one-pass recognizer for its succinct truth tables."""
from dataclasses import dataclass
import json
import random


def binary(value, width):
    return tuple((value >> shift) & 1 for shift in range(width - 1, -1, -1))


def number(bits):
    value = 0
    for bit in bits:
        value = 2 * value + bit
    return value


@dataclass(frozen=True)
class Shape:
    r: int

    @property
    def n(self):
        return 2 * self.r + 2

    @property
    def block(self):
        return 1 << (2 * self.r)

    @property
    def width(self):
        return (3 * self.r + 1).bit_length()

    @property
    def header_length(self):
        return self.r * (4 + 2 * self.width)


def unpack(shape, header):
    gates = []
    width = shape.width
    for i in range(shape.r):
        j = i * (4 + 2 * width)
        gates.append((number(header[j:j+4]), number(header[j+4:j+4+width]),
                      number(header[j+4+width:j+4+2*width])))
    return gates


def evaluate(gates, r, row, column):
    wires = [0, 1, *binary(row, r), *binary(column, r)]
    for truth, left, right in gates:
        a = wires[left] if left < len(wires) else 0
        b = wires[right] if right < len(wires) else 0
        wires.append((truth >> (2*a+b)) & 1)
    return wires[-1]


def evaluator(code, address):
    n = len(address)
    if n < 8 or n % 2:
        return 0
    shape = Shape((n - 2) // 2)
    h = shape.header_length
    if not code or len(code) != 1 + h + code[0] * shape.r:
        return 0
    mode, header = code[0], code[1:h+1]
    block, offset = divmod(number(address), shape.block)
    if block == 0:
        return 1 if offset == 0 else header[offset-1] if offset <= h else 0
    if block == 1 and mode:
        row, column = divmod(offset, 1 << shape.r)
        if row == number(code[1+h:]):
            return 1 - evaluate(unpack(shape, header), shape.r, row, column)
    return int(block == 2 and offset == 0 and mode == 1)


def recognizes(n, bits):
    """Read each bit once. Input convention is exactly 2**n supplied bits."""
    if n < 8 or n % 2:
        return all(bit == 0 for bit in bits)
    shape = Shape((n - 2) // 2)
    h = shape.header_length
    header = []
    clean = all_zero = True
    zero_prefix, active_prefix = True, False
    row_zero = row_match = True
    marker = 0
    gates = []
    for pos, bit in enumerate(bits):
        all_zero &= bit == 0
        block, offset = divmod(pos, shape.block)
        if block == 0:
            if offset == 0:
                clean &= bit == 1
            elif offset <= h:
                header.append(bit)
                if offset == h:
                    gates = unpack(shape, header)
            else:
                clean &= bit == 0
        elif block == 1:
            row, col = divmod(offset, 1 << shape.r)
            row_zero &= bit == 0
            row_match &= bit != evaluate(gates, shape.r, row, col)
            if col == (1 << shape.r) - 1:
                active_prefix = (active_prefix and row_zero) or (zero_prefix and row_match)
                zero_prefix &= row_zero
                row_zero = row_match = True
        elif block == 2 and offset == 0:
            marker = bit
        else:
            clean &= bit == 0
    return bool(all_zero or (clean and (active_prefix if marker else zero_prefix)))


def test():
    # Check every matrix of observations and every violation matrix on 3 x 3 entries.
    # The independent oracle constructs the images of their three potential witnesses.
    rcount = ccount = 3
    matrix_count = 1 << (rcount * ccount)
    masks = [(2**ccount - 1) << (rcount-1-i)*ccount for i in range(rcount)]
    for bad in range(matrix_count):
        active_images = {bad & mask for mask in masks}
        for observed in range(matrix_count):
            z, a = True, False
            for mask in masks:
                row_zero = not (observed & mask)
                row_match = (observed & mask) == (bad & mask)
                a, z = (a and row_zero) or (z and row_match), z and row_zero
            assert a == (observed in active_images)
            assert z == (observed == 0)
        assert (0 in active_images) == any(not (bad & mask) for mask in masks)

    # Use the actual serialized evaluator at n=8, include malformed and zero headers.
    rng = random.Random(113)
    shape = Shape(3)
    addr = tuple(binary(i, shape.n) for i in range(1 << shape.n))
    sample_count = 0
    for case in range(24):
        header = tuple(0 if case == 0 else 1 if case == 1 else rng.randrange(2)
                       for _ in range(shape.header_length))
        codes = [(0,) + header] + [(1,) + header + binary(i, shape.r) for i in range(1 << shape.r)]
        tables = {tuple(evaluator(c, j) for j in addr) for c in codes}
        zeros = (0,) * len(addr)
        for table in sorted(tables | {zeros}):
            assert recognizes(shape.n, iter(table))
            sample_count += 1
            for _ in range(8):
                position = rng.randrange(shape.block, len(addr))
                changed = list(table)
                changed[position] ^= 1
                assert recognizes(shape.n, iter(changed)) == (tuple(changed) in tables or tuple(changed) == zeros)
                sample_count += 1
        base = [evaluator(codes[0], j) for j in addr]
        base[2 * shape.block] = 1
        qbf = any(all(evaluate(unpack(shape, header), shape.r, i, j)
                      for j in range(1 << shape.r)) for i in range(1 << shape.r))
        assert recognizes(shape.n, iter(base)) == qbf == (tuple(base) in tables)
        sample_count += 1
    assert tuple(evaluator((1,), j) for j in addr) == (0,) * len(addr)
    examples = {}
    for name, truth, expected in (("u0_or_v0", 14, True), ("u0_equals_v0", 9, False)):
        # Circuit gates 1 and 2 copy their predecessor, so the declared r is fixed.
        gates = [(truth, 2, 5), (12, 8, 8), (12, 9, 9)]
        header = tuple(bit for t, left, right in gates
                       for bit in (*binary(t, 4), *binary(left, shape.width), *binary(right, shape.width)))
        table = [evaluator((0,) + header, j) for j in addr]
        assert recognizes(shape.n, iter(table))
        table[2 * shape.block] = 1
        examples[name] = recognizes(shape.n, iter(table))
        assert examples[name] == expected
    print(json.dumps({"exhaustive_matrix_pairs": matrix_count**2,
                      "serialized_stream_tests": sample_count, "marker_examples": examples, "random_seed": 113}))


if __name__ == "__main__":
    test()
