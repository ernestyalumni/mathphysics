"""Direct folded time samples and positive filter evaluation for YM-R500a."""

from fractions import Fraction as Q
import json
from math import isqrt, prod
import sys

PRIMES = (998244353, 469762049)
SIZES = (8, 16, 32, 64, 128)
DECAYS = ((1, 2), (2, 3), (7, 8), (65535, 65536), (1, 65536), (1, 1048576))
DEGREES = (2, 4, 8, 16, 32, 64, 128)


def modes():
    for prime in PRIMES:
        if any(prime % k == 0 for k in range(2, isqrt(prime) + 1)):
            raise ValueError("nonprime field candidate")
        half = pow(2, -1, prime)
        constant = 17 * pow(19, -1, prime) % prime
        for size in SIZES:
            root = pow(3, (prime - 1) // size, prime)
            if pow(root, size, prime) != 1 or pow(root, size // 2, prime) == 1:
                raise ValueError("unexpected Fourier root order")
            root_powers = [pow(root, k, prime) for k in range(size)]
            for numerator, denominator in DECAYS:
                q = numerator * pow(denominator, -1, prime) % prime
                powers = [pow(q, j, prime) for j in range(size + 1)]
                folded = [powers[j] + powers[size - j] for j in range(size)]
                for mode in range(size):
                    weights = [
                        half * (root_powers[(mode * j) % size] + root_powers[(-mode * j) % size])
                        % prime for j in range(size)
                    ]
                    left = sum(weights[j] * powers[j] for j in range(size)) % prime
                    right = sum(weights[j] * powers[size-j] for j in range(size)) % prime
                    pair = sum(weight * value for weight, value in zip(weights, folded)) % prime
                    constant_sum = constant * sum(weights) % prime
                    total = sum(weight * (value + constant)
                                for weight, value in zip(weights, folded)) % prime
                    yield [prime, size, numerator, denominator, mode, left, right,
                           pair, constant_sum, total]


def chebyshev(order, x):
    prior, current = Q(1), x
    for _ in range(1, order):
        prior, current = current, 2 * x * current - prior
    return current


def filter_rows():
    base = ((Q(1, 8), Q(1, 3)), (Q(1, 3), Q(1, 6)), (Q(1, 2), Q(1, 2)))
    shell_point = (Q(31, 40), Q(1, 2**20))
    high_point = (Q(1, 2**40), Q(1, 2**40))
    for order in DEGREES:
        degree = 2 * order
        numerators = list(range(degree - 1, 2 * degree - 1))
        node_denominator = 16 * (degree - 1)
        nodes = [Q(integer, node_denominator) for integer in numerators]
        if nodes[0] != Q(1, 16) or nodes[-1] != Q(1, 8):
            raise ArithmeticError("incorrect rational nodes")
        scale = Q(9, 8)**degree / chebyshev(order, Q(2))**2

        def numerator(z):
            return scale * chebyshev(order, 4*z - 1)**2

        def positive(z):
            return numerator(z) / prod(1 + node*z for node in nodes)

        base_bound = sum(mass * positive(z) for z, mass in base)
        leaked = sum(mass * positive(z) for z, mass in (*base, shell_point))
        high = sum(mass * positive(z) for z, mass in (*base, high_point))
        anchor = scale * 2**(3*degree - 2) / prod(nodes)

        norm = anchor
        for i, node in enumerate(nodes):
            integer = numerators[i]
            product = prod(abs(integer - other) for j, other in enumerate(numerators) if j != i)
            norm += numerator(-1 / node) * Q(integer**(degree-1), product)

        row = {
            "n": order,
            "gapped": base_bound,
            "leaked": leaked,
            "high": high,
            "leak_atom": shell_point[1] * positive(shell_point[0]),
            "high_atom": high_point[1] * positive(high_point[0]),
            "r": positive(Q(3, 4)),
            "s": positive(Q(4, 5)),
            "ceiling": scale,
            "anchor": anchor,
            "norm": norm,
        }
        bits = max(0, (1000 * norm.numerator).bit_length() - norm.denominator.bit_length())
        row["bits"] = bits + int(1000 * norm > 2**bits)
        for precision in (128, 256, 512):
            term = norm / 2**precision
            row[f"error_{precision}"] = term
            for name in ("gapped", "leaked", "high"):
                row[f"{name}_{precision}"] = row[name] + term
        yield {
            key: f"{value.numerator:x}/{value.denominator:x}" if isinstance(value, Q) else value
            for key, value in row.items()
        }


if __name__ == "__main__":
    dispatch = {"modes": modes, "filter": filter_rows}
    if len(sys.argv) != 2 or sys.argv[1] not in dispatch:
        raise SystemExit("usage: direct_reader.py modes|filter")
    for row in dispatch[sys.argv[1]]():
        print(json.dumps(row, sort_keys=True))
