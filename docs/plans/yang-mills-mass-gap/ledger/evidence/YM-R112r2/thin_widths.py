"""Certify both YM-R112 Lemma 2 inequalities at the actual seed cost."""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product


# A pair represents a + b sqrt(2). These are the cycle Laplacian eigenvalues.
def cycle_modes(length):
    if length == 1:
        return [(0, 0)]
    if length == 2:
        return [(0, 0), (4, 0)]
    if length == 4:
        return [(0, 0), (2, 0), (2, 0), (4, 0)]
    if length == 8:
        return [(0, 0), (4, 0)] + [(2, 0), (2, 1), (2, -1)] * 2
    raise ValueError(f"unavailable transverse spectrum for length {length}")


@lru_cache(maxsize=None)
def gaussian_det(box, mass_squared):
    """Fourier transform in three axes and take the cycle determinant in the fourth."""
    long_axis = max(range(4), key=box.__getitem__)
    length = box[long_axis]
    assert length > 0 and length & (length - 1) == 0
    other_modes = [cycle_modes(side) for j, side in enumerate(box) if j != long_axis]
    spectrum = Counter()
    for modes in product(*other_modes):
        a, b = map(sum, zip(*modes))
        spectrum[mass_squared + 2 + a, b] += 1

    determinant = 1
    for (a, b), multiplicity in spectrum.items():
        if b < 0:
            continue
        paired = b > 0
        if paired:
            assert spectrum[a, -b] == multiplicity
        # v_1 = a + b sqrt(2), v_2r = v_r^2 - 2, cycle determinant v_length - 2.
        for _ in range(length.bit_length() - 1):
            a, b = a * a + 2 * b * b - 2, 2 * a * b
        a -= 2
        factor = a * a - 2 * b * b if paired else a
        assert factor > 0
        determinant *= factor ** multiplicity
    return determinant


def gaussian_cost(n, a, b):
    box = (n, 2 * n, a, b)
    doubled = (2 * n, 2 * n, a, b)
    ratio = Q(gaussian_det(doubled, 2048), gaussian_det(box, 2048) ** 2)
    return Q(1, 2), ratio  # cost = multiplier times log(ratio)


def gas_cost(n, a, b):
    weight = Q(1, 102) ** n
    return 2 * n * a * b, (1 + weight) ** 2 / (1 + weight * weight)


@lru_cache(maxsize=None)
def enclosure(cost):
    multiplier, ratio = cost
    assert multiplier > 0 and ratio > 1
    h = (ratio - 1) / (ratio + 1)
    grid = 10 ** 100
    lo = Q(h * grid // 1, grid)
    hi = Q(-((-h * grid) // 1), grid)
    assert 0 < lo <= h <= hi < 1
    # log(ratio) = 2 atanh(h). Bound the positive tail by a geometric sum.
    def partial(x):
        return sum(x ** j / j for j in range(1, 24, 2))
    lower = 2 * multiplier * partial(lo)
    upper = 2 * multiplier * (partial(hi) + hi ** 25 / (25 * (1 - hi * hi)))
    assert upper - lower < lower / 10 ** 12
    return lower, upper


def compare(cost, seed, s, factor):
    lo, hi = enclosure(seed)
    bound = factor * (40 * lo) ** s / 40, factor * (40 * hi) ** s / 40
    interval = enclosure(cost)
    if s == 1 and factor == 1 and cost == seed:
        outcome = "="
    else:
        assert interval[1] < bound[0], (s, factor)
        outcome = "<"
    return interval, bound, outcome


def show(interval):
    # Display only. Every ordering decision above used rational endpoints.
    return f"{float(sum(interval) / 2):.8e}"


def test_model(name, cost, t, wide, powers, both_wide):
    thin = 2 * t
    seed = cost(t, thin, thin)
    assert enclosure(seed)[1] <= Q(1, 80)
    print(f"{name} t={t} seed={show(enclosure(seed))}")
    print("n l3 l4 clipped comparison E final comparison M")
    widths = [(thin, wide), (wide, thin), (thin, thin)]
    if both_wide:
        widths.append((wide, wide))
    count = 0
    for s in powers:
        n = s * t
        for a, b in widths:
            frozen = cost(n, min(2 * n, a), min(2 * n, b))
            final = cost(n, a, b)
            factor = max(1, Q(a, n) - 1) * max(1, Q(b, n) - 1)
            frozen_interval, eps, rel1 = compare(frozen, seed, s, 1)
            final_interval, bound, rel2 = compare(final, seed, s, factor)
            print(n, a, b, show(frozen_interval), rel1, show(eps),
                  show(final_interval), rel2, show(bound))
            count += 1
    return count


if __name__ == "__main__":
    rows = test_model("Gaussian", gaussian_cost, 1, 16, (1, 2, 4), False)
    rows += test_model("Gas", gas_cost, 2, 32, (1, 2, 4, 8, 16), True)
    print(f"Passed {2 * rows} comparisons in {rows} ordered cases.")
