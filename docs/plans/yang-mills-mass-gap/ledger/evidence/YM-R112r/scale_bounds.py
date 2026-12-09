"""Rational checks for the scale selection and the fixed-side recurrence."""

from fractions import Fraction as F
from itertools import product


def first_scale(theta, target):
    s = 1
    while theta ** s > target:
        s *= 2
    return s


def main():
    sharp = F(29, 50)
    bounds = [F(1), F(201, 100), F(405, 100), F(822, 100)]
    for h, b in enumerate(bounds):
        assert b / 80 <= F(1, 9)
        assert sharp * b ** 2 <= 40
        if h + 1 < len(bounds):
            assert 2 * b + sharp * b ** 2 / 80 <= bounds[h + 1]
    print("All four rational coefficients close at seed 1/80.")

    count = original = small = 0
    for theta in (F(1, 2), F(3, 8), F(1, 4), F(1, 8), F(1, 32)):
        for j in range(1, 13):
            cap = 2 ** j
            area = F(cap ** 2, 2)
            s = first_scale(theta, 1 / area)
            larger = first_scale(theta, 1 / area ** 2)
            for h, g in product(range(1, j + 1), repeat=2):
                widths = 2 ** h, 2 ** g
                half_min = min(widths) // 2
                if theta * area <= 1:
                    assert s == 1 and s <= half_min
                    small += 1
                # For r>1, 2r <= half_min iff theta^half_min <= area^-2.
                if s > 1 and theta ** half_min <= 1 / area ** 2:
                    assert s <= half_min
                if s <= half_min:
                    factor = prod_factors(widths, s)
                    assert factor * theta ** s / 40 < F(1, 19)
                    original += 1
                # Only the repaired argument permits fixed sides below 2s.
                for scale in (s, larger):
                    cost_bound = prod_factors(widths, scale) * theta ** scale / 40
                    assert cost_bound <= F(1, 20)
                    if scale == larger:
                        assert (20 * cost_bound) ** 2 <= theta ** scale
                count += 1
    print(f"{count} width/cap/seed cases; {original} fit the original ceiling scale,")
    print(f"including {small} cases at or below the small-cap threshold.")


def prod_factors(widths, s):
    third, fourth = widths
    return max(1, F(third, s) - 1) * max(1, F(fourth, s) - 1)


if __name__ == "__main__":
    main()
