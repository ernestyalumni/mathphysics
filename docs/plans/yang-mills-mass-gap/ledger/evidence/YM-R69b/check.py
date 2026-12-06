"""Check two separated Z2 plaquette defects against raw periodic links."""

from collections import Counter
from fractions import Fraction


def lattice_masks(width, height):
    area = width * height

    def plaquette_mask(x, y):
        here = (y % height) * width + x % width
        right = (y % height) * width + (x + 1) % width
        up = ((y + 1) % height) * width + x % width
        return (1 << here) ^ (1 << (area + right)) ^ (1 << up) ^ (1 << (area + here))

    return [plaquette_mask(x, y) for y in range(height) for x in range(width)]


def link_histogram(width, height):
    area = width * height
    faces = lattice_masks(width, height)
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


def check_block_law():
    # 4x2 -> 2x1, keeping the products along every length-two coarse edge.
    fine_faces = lattice_masks(4, 2)
    coarse_faces = lattice_masks(2, 1)
    horizontal = [(1 << x) | (1 << (x + 1)) for x in (0, 2)]
    vertical = [(1 << (8 + x)) | (1 << (12 + x)) for x in (0, 2)]
    coarse_edges = horizontal + vertical
    marginal = Counter()
    for links in range(1 << 16):
        defects = sum((face & links).bit_count() % 2 for face in fine_faces)
        coarse = sum(((edge & links).bit_count() % 2) << i for i, edge in enumerate(coarse_edges))
        marginal[coarse] += 2 ** (8 - defects)
    # Fine z=1/2 gives s=1/3, hence s'=1/81 and z'=40/41.
    assert len(marginal) == 16
    for links, mass in marginal.items():
        defects = sum((face & links).bit_count() % 2 for face in coarse_faces)
        assert Fraction(mass, marginal[0]) == Fraction(40, 41) ** defects
    print("4x2 to 2x1 exact blocking: all 16 coarse link configurations agree")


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
            for rate in (Fraction(1, 8), Fraction(2, 17)):
                z = rate / denominator**2
                area = (period * denominator) ** 2
                moment = denominator**4 * parity_moment_and_slope(area, z)[0]
                assert abs(moment - 4 * rate**2) <= 8 * rate**3 / denominator**2
                checks += 1
    print(f"{checks} exact checks of the period-uniform cutoff bound")
    assert 4 * (Fraction(1, 8)**2 - Fraction(2, 17)**2) == Fraction(33, 4624)
    print("imposed dyadic limit difference = 33/4624")
    check_block_law()


if __name__ == "__main__":
    main()
