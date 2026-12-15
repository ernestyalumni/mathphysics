"""Binomial filter and integer-denominator moment reduction for YM-R498."""

from fractions import Fraction
import json
from math import comb, lcm


def chebyshev_scalar(n, x):
    before, after = Fraction(1), x
    for _ in range(1, n):
        before, after = after, 2 * x * after - before
    return after


def convolution(base):
    n = len(base) - 1
    return [
        sum(base[j] * base[k - j] for j in range(max(0, k - n), min(n, k) + 1))
        for k in range(2 * n + 1)
    ]


def integer_moment_sum(coefficients, shift_left, shift_right, d):
    """Sum c_j * (shift_left/shift_right)**(j-n) * (d/(d+j-n))**8."""
    n = (len(coefficients) - 1) // 2
    base = lcm(*range(d - n, d + n + 1))
    scale = (base**8) * (shift_left * shift_right)**n
    numerator = 0
    for j, coefficient in enumerate(coefficients):
        denominator_factor = (base // (d + j - n))**8
        numerator += coefficient * denominator_factor * shift_left**j * shift_right**(2*n-j)
    return Fraction(numerator * d**8, scale)


def log_bounds(x):
    w = 1 - x
    lower = sum(w**k / k for k in range(1, 193))
    return lower, lower + w**193 / (193 * (1-w))


def gamma_cdf(point, rate):
    lower, upper = log_bounds(point)
    def survival(log):
        value = term = Fraction(1)
        for k in range(1, 8):
            term *= rate * log / k
            value += term
        return value * point**rate
    return 1 - survival(upper), 1 - survival(lower)


def reduce(n):
    d = 2*n + 1
    gap = Fraction(n-2, n)
    r, s = Fraction(n-1, n), Fraction(2*n-1, 2*n)
    normalized_base = [
        Fraction(n, n+k) * comb(n+k, 2*k) * (-4/gap)**k
        for k in range(n+1)
    ]
    common = lcm(*(c.denominator for c in normalized_base))
    integer_base = [int(c * common) for c in normalized_base]
    square = convolution(integer_base)
    if any((-1)**j * value <= 0 for j, value in enumerate(square)):
        raise ArithmeticError("unexpected coefficient sign")
    normalizer = chebyshev_scalar(n, 2*r/gap - 1)
    if sum(c * r**j for j, c in enumerate(square)) != (normalizer * common)**2:
        raise ArithmeticError("normalization from binomial coefficients disagrees")
    support_factor = s**n / normalizer**2
    prefactor = support_factor / common**2
    norm = support_factor * chebyshev_scalar(n, 1 + 2/gap)**2
    if norm != prefactor * sum(abs(c) for c in square):
        raise ArithmeticError("coefficient norm disagrees with scalar Chebyshev identity")

    massless = prefactor * integer_moment_sum(square, 1, 1, d)
    gapped = prefactor * integer_moment_sum(square, gap.numerator, gap.denominator, d)
    atom = Fraction(3, 2)
    thermal = support_factor * chebyshev_scalar(n, 2*atom/gap - 1)**2 / (2**40 * atom**n)

    b = max(0, (norm.numerator * 1000).bit_length() - norm.denominator.bit_length())
    b += int(norm * 1000 > 2**b)
    r_lower, r_upper = gamma_cdf(r, d)
    s_lower, s_upper = gamma_cdf(s, d)
    row = {
        "order": n,
        "bits": b,
        "massless": massless,
        "gapped": gapped,
        "thermal": thermal,
        "contaminated": gapped + thermal,
        "norm": norm,
        "gapped_ceiling": support_factor * Fraction(d, d-n)**8 / gap**n,
        "shell_low": r_lower - s_upper,
        "shell_high": r_upper - s_lower,
    }
    for exp in (128, 256, 512):
        radius = norm * Fraction(1, 2**exp)
        row[f"error_{exp}"] = radius
        for key in ("massless", "gapped", "contaminated"):
            row[f"{key}_{exp}"] = row[key] + radius
    return row


if __name__ == "__main__":
    for degree in (4, 8, 16, 32, 64, 128):
        print(json.dumps({
            key: format(value.numerator, "x") + "/" + format(value.denominator, "x")
            if isinstance(value, Fraction) else value
            for key, value in reduce(degree).items()
        }, sort_keys=True))
