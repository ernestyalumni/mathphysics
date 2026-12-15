"""Rationalized modal formula and residue-based spectral integration."""

from fractions import Fraction
from math import comb, factorial, prod
import json
import sys


def modes():
    for modulus in (998244353, 469762049):
        for size in (8, 16, 32, 64, 128):
            root = pow(3, (modulus - 1) // size, modulus)
            if pow(root, size // 2, modulus) != modulus-1 or pow(root, size, modulus) != 1:
                raise ArithmeticError("root order invalid")
            for a, b in ((1, 2), (2, 3), (7, 8), (65535, 65536), (1, 65536), (1, 1048576)):
                q = a * pow(b, -1, modulus) % modulus
                q_inv = pow(q, -1, modulus)
                finite = 1 - pow(q, size, modulus)
                for mode in range(size):
                    forward = pow(root, mode, modulus)
                    backward = pow(forward, -1, modulus)
                    cos_twice = forward + backward
                    denominator = 1 - q*cos_twice + q*q
                    inverse = pow(denominator, -1, modulus)
                    c = cos_twice * pow(2, -1, modulus) % modulus
                    left = finite * (1-q*c) * inverse % modulus
                    right = finite * (q*c-q*q) * inverse % modulus

                    u_squared = q_inv + q - 2
                    k_squared = 2 - cos_twice
                    pair = (q_inv-q) * finite * pow(u_squared + k_squared, -1, modulus) % modulus
                    constant = size * 17 * pow(19, -1, modulus) % modulus if mode == 0 else 0
                    yield [modulus, size, a, b, mode, left, right, pair, constant,
                           (pair + constant) % modulus]


def t_expansion(n, x):
    """Evaluate T_n(1+2x) by the finite binomial expansion with Horner."""
    total = Fraction(0)
    for k in range(n, -1, -1):
        total = total * x + Fraction(n, n + k) * comb(n+k, 2*k) * 4**k
    return total


def filter_rows():
    base = ((Fraction(1, 8), Fraction(1, 3)),
            (Fraction(1, 3), Fraction(1, 6)),
            (Fraction(1, 2), Fraction(1, 2)))
    leak = (Fraction(31, 40), Fraction(1, 2**20))
    high = (Fraction(1, 2**40), Fraction(1, 2**40))
    for n in (2, 4, 8, 16, 32, 64, 128):
        d = 2*n
        nodes = [Fraction(0)] + [
            Fraction(d+i-2, 16*(d-1)) for i in range(1, d+1)
        ]
        scale = Fraction(9, 8)**d / t_expansion(n, Fraction(1, 2))**2

        def squared_numerator(z):
            # T_n(4z-1)^2 = T_n(1-4z)^2.
            return scale * t_expansion(n, -2*z)**2

        squared_leading = (Fraction(n, 2*n) * (-8)**n)**2
        anchor = squared_leading * scale / prod(nodes[1:])
        residue = [anchor]
        for i, node in enumerate(nodes[1:], 1):
            base_integer = d+i-2
            denominator = (-1)**(d-i) * factorial(i-1) * factorial(d-i)
            residue.append(squared_numerator(-1/node) * Fraction(base_integer**(d-1), denominator))

        def correlate(measure):
            transforms = [sum(mass / (1 + node*z) for z, mass in measure) for node in nodes]
            return sum(value * coefficient for value, coefficient in zip(transforms, residue))

        norm = sum(map(abs, residue))
        bits = 0
        ratio = 1000 * norm
        while ratio > 1:
            bits += 1
            ratio /= 2

        row = {
            "n": n,
            "ceiling": scale,
            "anchor": residue[0],
            "norm": norm,
            "bits": bits,
            "gapped": correlate(base),
            "leaked": correlate((*base, leak)),
            "high": correlate((*base, high)),
            "leak_atom": correlate((leak,)),
            "high_atom": correlate((high,)),
            "r": correlate(((Fraction(3, 4), Fraction(1)),)),
            "s": correlate(((Fraction(4, 5), Fraction(1)),)),
        }
        for precision in (128, 256, 512):
            addition = norm * Fraction(1, 2**precision)
            row[f"error_{precision}"] = addition
            for case in ("gapped", "leaked", "high"):
                row[f"{case}_{precision}"] = row[case] + addition
        yield {
            key: format(value.numerator, "x") + "/" + format(value.denominator, "x")
            if isinstance(value, Fraction) else value
            for key, value in row.items()
        }


if __name__ == "__main__":
    readers = {"modes": modes, "filter": filter_rows}
    if len(sys.argv) != 2 or sys.argv[1] not in readers:
        raise SystemExit("usage: transformed_reader.py modes|filter")
    for record in readers[sys.argv[1]]():
        print(json.dumps(record, sort_keys=True))
