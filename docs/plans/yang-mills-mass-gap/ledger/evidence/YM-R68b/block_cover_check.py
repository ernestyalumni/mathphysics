"""Exact controls for marginalization and noisy Wilson blocking on a finite torus."""

from fractions import Fraction
from math import comb, prod


def sign(mask, state):
    return 1 - 2 * ((mask & state).bit_count() % 2)


def mask_of(indices):
    result = 0
    for i in indices:
        result ^= 1 << i
    return result


def open_block():
    """Integrate each interior link of a 3 by 3 block at symbolic coupling."""
    side = 3
    def edge(x, y, axis):
        return 2 * ((side + 1) * y + x) + axis

    faces = [mask_of((edge(x, y, 0), edge(x + 1, y, 1),
                      edge(x, y + 1, 0), edge(x, y, 1)))
             for y in range(side) for x in range(side)]
    interior = ([edge(x, y, 0) for x in range(side) for y in range(1, side)]
                + [edge(x, y, 1) for x in range(1, side) for y in range(side)])
    for boundary in (0, 1 << edge(0, 0, 0)):
        histogram = [0] * (len(faces) + 1)
        for state in range(1 << len(interior)):
            fine = boundary | mask_of(e for j, e in enumerate(interior) if state >> j & 1)
            negatives = sum(sign(f, fine) < 0 for f in faces)
            histogram[negatives] += 1
        # Coefficients of (1+a)^(9-k) (1-a)^k, averaged over all interior links.
        coefficients = [sum(count * comb(k, i) * (-1)**i * comb(9 - k, degree - i)
                            for k, count in enumerate(histogram)
                            for i in range(max(0, degree - 9 + k), min(degree, k) + 1))
                        for degree in range(10)]
        expected = [1] + [0] * 8 + [sign(1 << edge(0, 0, 0), boundary)]
        assert coefficients == [value << len(interior) for value in expected]
        print("3x3 interior Haar sum, boundary sign", expected[-1], "polynomial", expected)


def periodic_faces(width, height):
    def edge(x, y, axis):
        return 2 * ((y % height) * width + x % width) + axis

    return [mask_of((edge(x, y, 0), edge(x + 1, y, 1),
                     edge(x, y + 1, 0), edge(x, y, 1)))
            for y in range(height) for x in range(width)]


def check_torus(width, height):
    faces = periodic_faces(width, height)
    count = len(faces)
    edges = 2 * count
    outputs = (0, 1, 0b101101)
    # At q=eta=1/2 the factor is 3/2 or 1/2. Average over native coarse links.
    mass_total = 0
    noise_totals = [0 for _ in outputs]
    for state in range(1 << edges):
        weight = prod(2 + sign(face, state) for face in faces)
        mass_total += weight
        for j, output in enumerate(outputs):
            equal = edges - (state ^ output).bit_count()
            noise_totals[j] += weight * 3**equal
    mass = Fraction(mass_total, 1 << (count + edges))
    assert mass == 1 + Fraction(1, 2)**count
    print(f"{width}x{height}, {1 << edges} native link states, mass {mass}")
    for output, total in zip(outputs, noise_totals):
        expansion = Fraction(0)
        for chosen in range(1 << count):
            boundary = 0
            for i, face in enumerate(faces):
                if chosen >> i & 1:
                    boundary ^= face
            exponent = chosen.bit_count() + boundary.bit_count()
            expansion += Fraction(sign(boundary, output), 1 << exponent)
        pushed = Fraction(total, 1 << (count + 2 * edges))
        assert pushed == expansion
        print(f"  noisy density at output mask {output}: {pushed}")
    return mass


def row_trace(width, height):
    """Direct finite row transfer including the horizontal and vertical Haar factors."""
    size = 1 << width
    transfer = []
    for lower in range(size):
        row = []
        for upper in range(size):
            element = 0
            for vertical in range(size):
                weight = 1
                for x in range(width):
                    links = ((lower ^ upper) >> x) ^ (vertical >> x) ^ (vertical >> ((x + 1) % width))
                    weight *= 3 if links & 1 == 0 else 1
                element += weight
            row.append(element)
        transfer.append(row)
    power = transfer
    for _ in range(1, height):
        power = [[sum(power[i][k] * transfer[k][j] for k in range(size))
                  for j in range(size)] for i in range(size)]
    return Fraction(sum(power[i][i] for i in range(size)), 1 << (3 * width * height))


def stack_control():
    base = row_trace(4, 2)
    double = row_trace(4, 4)
    assert (base, double) == (Fraction(257, 256), Fraction(65537, 65536))
    single = double / base**2
    assert single == Fraction(65537, 66049)
    discarded, retained = 128, 16
    assert (single**discarded) * (single**retained) == single**144
    assert discarded * 9 == 8 * (discarded + retained)
    lower = 144 * (1 - single)
    assert lower > Fraction(1, 45)
    print("4D stack, row traces", base, double, "single-sheet purity", single)
    print("4D purity exponent", discarded + retained, "scalar exponent", discarded,
          "active exponent", retained, "cost lower bound", lower)


def tag_moment(n, selected_edges):
    """Mean product of s_x s_(x+1) epsilon_x with fair tags and mean-1/2 noise."""
    total = 0
    for tags in range(1 << n):
        predictor = prod(sign(mask_of((x, (x + 1) % n)), tags) for x in selected_edges)
        total += predictor
    return Fraction(total, 1 << (n + len(selected_edges)))


if __name__ == "__main__":
    open_block()
    stack_control()
    base = check_torus(2, 2)
    double = check_torus(2, 4)
    purity = double / base**2
    assert purity == Fraction(257, 289)
    assert 1 - purity > Fraction(1, 45)
    print("native cover purity", purity, "lower bound on cost", 1 - purity)
    moments = (tag_moment(3, range(3)), tag_moment(6, range(3)), tag_moment(6, range(6)))
    assert moments == (Fraction(1, 8), 0, Fraction(1, 64))
    print("tag winding control, base / lifted half / full double:", *moments)
