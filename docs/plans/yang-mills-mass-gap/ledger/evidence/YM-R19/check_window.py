"""Rational polymer and seed constants, followed by a complex-zero diagnostic."""
import cmath
from fractions import Fraction as Q
from math import factorial, pi


def check_constants():
    # On 0 <= x <= 1, exp(-x) <= 1/(1+x).
    # The tail of exp(1) starting with 1/6! is bounded by a geometric series.
    e_upper = sum(Q(1, factorial(k)) for k in range(6)) + Q(1, factorial(6)) / (1 - Q(1, 7))
    t = Q(1, 300)
    ratio = e_upper * t / (1 - 80 * e_upper * t)
    assert 80 * e_upper * t < 1 and ratio < Q(1, 22)
    print("deletion error upper bound", ratio, "< 1/22")
    for n in range(16, 513, 4):
        upper = Q(12 * 16 * n ** 4, 21 * 2 ** (n // 4))
        if upper < Q(1, 80):
            print("first passing n on grid", n, "cost upper bound", upper)
            break
    else:
        raise AssertionError("no passing size on registered grid")


def check_mixture():
    # Log MGF through degree four for a symmetric centered variable.
    variance = Q(1, 2)
    fourth0, fourth1 = Q(1, 4), Q(1, 2)
    quartic0 = (fourth0 - 3 * variance ** 2) / 24
    quartic1 = (fourth1 - 3 * variance ** 2) / 24
    assert quartic1 - quartic0 == Q(1, 96)
    print("mixture quartic log MGF difference", quartic1 - quartic0)
    print("V\treal\timag\tmodulus_over_prediction\tratio_residual")
    for volume in (64, 256, 1024, 4096):
        approximation = (96j * pi / volume) ** 0.25
        z = approximation
        for _ in range(24):
            difference = 2 * cmath.log(cmath.cosh(z / 2)) - cmath.log(cmath.cosh(z / 2 ** 0.5))
            derivative = cmath.tanh(z / 2) - cmath.tanh(z / 2 ** 0.5) / 2 ** 0.5
            change = (difference - 1j * pi / volume) / derivative
            z -= change
            if abs(change) < 2e-13:
                break
        ratio = cmath.cosh(z / 2) ** 2 / cmath.cosh(z / 2 ** 0.5)
        residual = abs(ratio ** volume + 1)
        assert z.real > 0 and z.imag > 0 and residual < 1e-9
        print(f"{volume}\t{z.real:.10f}\t{z.imag:.10f}\t{abs(z / approximation):.8f}\t{residual:.3e}")


if __name__ == "__main__":
    check_constants()
    check_mixture()
