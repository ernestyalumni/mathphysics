#!/usr/bin/env python3
"""DS4b refined tangential response certificates."""
from fractions import Fraction as F
from functools import lru_cache
import search

PERFECT_CODES = (
    "0000:2 0001:1 0010:2 0011:0 0100:0 0101:1 0110:3 0111:3 "
    "1000:3 1001:3 1010:1 1011:0 1100:0 1101:2 1110:1 1111:2"
).split()
PERFECT = frozenset((tuple(map(int, p[:4])), int(p[-1])) for p in PERFECT_CODES)
ORIGINAL_PARAMETERS = search.parameters


def tangent_distinct(rho, beta):
    return (
        rho / 48 + beta / 96 + rho**3 / 384
        + rho**2 * beta / 256 + rho * beta**2 / 384 + beta**3 / 1536
    )


@lru_cache(maxsize=None)
def refined_parameters(beta):
    radius = 6 * beta
    assert radius**2 <= 12
    upper_u = 1 + search.sqrt_bounds(9 + radius**2)[1]
    lower_hessian = (8 - upper_u) / upper_u**2
    gradient = 5 * beta / (1 + search.sqrt_bounds(9 + (5 * beta)**2)[0])
    third = radius / 16
    if radius <= F(2088, 1000):
        lower_v, upper_v = (
            F(3, 2) + value for value in search.sqrt_bounds(radius**2 + F(25, 4))
        )
        source_third = max(
            radius / 24,
            radius * (5 * upper_v + 8) / ((lower_v + 1) * lower_v**3),
        )
        third = min(third, source_third)
    omega = min(
        beta**2 * (F(1, 4) - lower_hessian) / 2,
        121 * beta**4 / 384,
    )
    tangent_same = 11 * beta / 96 + (
        F(25, 768) + F(5, 576) + F(1, 1536)
    ) * beta**3

    radius_grid = []
    for i in range(64):
        lower = 5 * beta * i / 64
        upper = 5 * beta * (i + 1) / 64
        field_bound = 1 / (1 + search.sqrt_bounds(9 + lower**2)[0])
        radius_grid.append((field_bound, tangent_distinct(upper, beta)))

    direct, same, different = [], [], []
    for r in range(7):
        x = r * omega
        assert 0 <= x <= 1
        exponential = 1 + x + x*x
        s = F(1, 4) + (exponential - 1) * exponential * F(289, 1000)
        direct.append(beta * s)
        same.append(beta * s * gradient + F(5, 3) * beta**3 * tangent_same * exponential)
        original_bound = beta**2 * s / 4 + beta**3 * third * exponential / 3
        radius_bound = max(
            beta**2 * s * field + beta**3 * exponential * local / 3
            for field, local in radius_grid
        )
        different.append(min(original_bound, radius_bound))
    return direct, same, different


def universal_control():
    geometry = search.Geometry(4, set())
    check_geometry = search.Geometry(6, set())
    assert geometry.independent(PERFECT) and check_geometry.independent(PERFECT)
    assert all(sum(search.residue(e) in PERFECT for e in p) == 1 for p in geometry.plaq)
    assert all(sum(search.residue(e) in PERFECT for e in p) == 1 for p in check_geometry.plaq)
    survivors, counts, rows = geometry.rows(PERFECT)
    survivors6, counts6, rows6 = check_geometry.rows(PERFECT)
    assert survivors == survivors6 and counts == counts6
    assert all(count == 6 for count in counts)
    weights = [1] * len(survivors)
    print("fixed perfect eliminated pattern", " ".join(search.label(e) for e in sorted(PERFECT)))
    for endpoint in (".29", ".30", ".31", ".32", ".33", ".34", ".35", ".36"):
        beta = F(endpoint)
        params = refined_parameters(beta)
        direct, same, different = [values[6] for values in params]
        expected = 12 * direct + 6 * max(F(0), 2 * (same - direct) + 15 * different)
        check4 = search.exact_rows(rows, counts, params, weights)
        check6 = search.exact_rows(rows6, counts6, params, weights)
        assert check4 == check6 == [expected] * len(survivors)
        old = max(search.exact_rows(rows, counts, ORIGINAL_PARAMETERS(beta), weights))
        print(
            "universal-refined", endpoint, "old", f"{float(old):.15f}",
            "t,C,D", *(f"{float(value):.15f}" for value in (direct, same, different)),
            "exact upper", expected, "decimal", f"{float(expected):.15f}",
            "passes", expected < 1, flush=True,
        )


def main():
    universal_control()
    search.parameters = refined_parameters
    search.run_pattern(
        "G116-refined", {(search.ZERO, a) for a in range(search.D)}, ".33",
        (".30", ".31", ".32", ".33", ".34", ".35", ".36"),
    )
    search.run_pattern(
        "W4F-refined", search.W4, ".37",
        (".35", ".36", ".37", ".38", ".39", ".40"),
    )


if __name__ == "__main__":
    main()
