"""Project exact rational Taylor coefficients onto all registered fields."""

from fractions import Fraction
from pathlib import Path
import sys


def main(rational_path, modular_path):
    rational = {}
    for line in Path(rational_path).read_text().splitlines():
        kind, characteristic, dimension, mesh, component, *coeffs = line.split()
        key = int(dimension), component
        assert kind == "JET" and characteristic == "0" and mesh == "2"
        assert key not in rational and len(coeffs) == 3
        rational[key] = tuple(map(Fraction, coeffs))
    assert len(rational) == 10
    count = 0
    for line in Path(modular_path).read_text().splitlines():
        kind, characteristic, dimension, mesh, component, *coeffs = line.split()
        if mesh != "2":
            continue
        prime = int(characteristic)
        assert kind == "JET"
        actual = rational[int(dimension), component]
        predicted = tuple(c.numerator * pow(c.denominator, -1, prime) % prime for c in actual)
        assert predicted == tuple(map(int, coeffs)), (prime, dimension, component)
        count += 1
    assert count == 30
    print(f"Verified {count} projected rows and {3 * count} exact residues.")


if __name__ == "__main__":
    main(*sys.argv[1:])
