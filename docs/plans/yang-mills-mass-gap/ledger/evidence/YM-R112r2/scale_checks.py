"""Exact checks of the constants and the dyadic scale choices in Corollary 4."""

from fractions import Fraction as Q
from itertools import product


def ceil_scale(theta, target):
    # Smallest dyadic s >= 1 with s log(1/theta) >= log(target).
    s = 1
    while target * theta ** s > 1:
        s *= 2
    return s


def majorant(a, b, s, theta):
    # Widths and cap are measured in units of t.
    return max(1, Q(a, s) - 1) * max(1, Q(b, s) - 1) * theta ** s / 40


def main():
    coefficients = [Q(1), Q("2.01"), Q("4.05"), Q("8.22")]
    for x, y in zip(coefficients, coefficients[1:]):
        assert 2*x + Q(29, 4000)*x*x <= y
    assert max(coefficients)/80 < Q(1, 9)
    assert Q(29, 50)*coefficients[-1]**2 == Q("39.189672") < 40
    # log(2) >= 1/2 and exp(z)-1 <= z/(1-z) <= 1/18.
    assert Q(1, 2) - Q(42, 25*19) - Q(1, 18**2) > 0
    assert Q("1.78") / 4 == Q("0.445") > Q("0.44")

    totals = [0, 0, 0]
    cap_branches = set()
    threshold_signs = [set(), set()]
    for denominator in (2, 4, 8, 16, 32, 64, 1024):
        theta = Q(1, denominator)
        for cap in (2, Q(5, 2), 3, 4, 6, 8, 16, 32, 64, 128):
            A = Q(cap*cap, 2)
            sb = ceil_scale(theta, A)
            sc = ceil_scale(theta, A*A)
            assert sc <= 2*sb
            for signs, value in zip(threshold_signs, (A*theta, A*A*theta)):
                signs.add((value > 1) - (value < 1))
            if A * theta <= 1:
                assert sb == 1
            else:
                assert theta**(-sb) < A*A  # sb < 2r
            if A*A * theta >= 1:
                assert theta**(-sc) < A**4  # sc < 4r, including 2r = 1
            else:
                assert sc == 1

            widths = [1 << c for c in range(1, 8) if 1 << c <= cap]
            for a, b in product(widths, repeat=2):
                for s in (1, 2, 4, 8, 16, 32, 64, 128):
                    if A * theta**s <= s*s:
                        assert majorant(a, b, s, theta) <= Q(1, 20)
                        cap_branches.add((cap > 2*s) - (cap < 2*s))
                        totals[0] += 1
                assert A * theta**sb <= sb*sb
                assert majorant(a, b, sb, theta) <= Q(1, 20)
                totals[1] += 1
                assert (20*majorant(a, b, sc, theta))**2 <= theta**sc
                totals[2] += 1
    assert cap_branches == {-1, 0, 1}
    assert all(signs == {-1, 0, 1} for signs in threshold_signs)
    print("Recurrence constants and the positive logarithmic margin passed.")
    print(f"Scale checks: (a) {totals[0]}, (b) {totals[1]}, (c) {totals[2]}.")
    print("Both thresholds and cap = 2n tested at equality and on both sides.")


if __name__ == "__main__":
    main()
