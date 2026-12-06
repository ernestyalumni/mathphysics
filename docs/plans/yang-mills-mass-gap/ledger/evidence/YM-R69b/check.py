"""Check two separated Z2 plaquette defects against raw periodic links."""

from collections import Counter
from fractions import Fraction


def link_histogram(width, height):
    area = width * height

    def plaquette_mask(x, y):
        here = (y % height) * width + x % width
        right = (y % height) * width + (x + 1) % width
        up = ((y + 1) % height) * width + x % width
        return (1 << here) ^ (1 << (area + right)) ^ (1 << up) ^ (1 << (area + here))

    faces = [plaquette_mask(x, y) for y in range(height) for x in range(width)]
    tallies = Counter()
    for links in range(1 << (2 * area)):
        defects = [(mask & links).bit_count() % 2 for mask in faces]
        tallies[sum(defects), defects[0] * defects[-1]] += 1
    return tallies


def raw_moment_and_slope(tallies, z):
    total = marked = energy = mixed = 0
    for (defects, both), count in tallies.items():
        weight = count * z**defects
        total += weight
        marked += 4 * both * weight
        energy += 2 * defects * weight
        mixed += 8 * both * defects * weight
    return marked / total, marked * energy / total**2 - mixed / total


def even_sum(n, z):
    return (1 + z) ** n + (1 - z) ** n


def even_derivative(n, z):
    return n * ((1 + z) ** (n - 1) - (1 - z) ** (n - 1))


def parity_moment_and_slope(area, z):
    partition = even_sum(area, z)
    numerator = 4 * z**2 * even_sum(area - 2, z)
    derivative = 8 * z * even_sum(area - 2, z) + 4 * z**2 * even_derivative(area - 2, z)
    slope = -2 * z * (derivative * partition - numerator * even_derivative(area, z)) / partition**2
    return numerator / partition, slope


def main():
    faces = 6
    tallies = link_histogram(2, 3)
    assert sum(tallies.values()) == 4096
    for z in map(Fraction, ("1/2", "1/3", "1/4")):
        raw = raw_moment_and_slope(tallies, z)
        assert raw == parity_moment_and_slope(faces, z)
        print(f"2x3 torus, z={z}: mean={raw[0]}, d(mean)/d(beta)={raw[1]}")

    checks = 0
    for denominator in (1, 3, 9):
        for period in (4, 8):
            for rate in (Fraction(1, 8), Fraction(1, 16)):
                z = rate / denominator**2
                area = (period * denominator) ** 2
                moment = denominator**4 * parity_moment_and_slope(area, z)[0]
                assert abs(moment - 4 * rate**2) <= 8 * rate**3 / denominator**2
                checks += 1
    print(f"{checks} exact checks of the period-uniform cutoff bound")


if __name__ == "__main__":
    main()
