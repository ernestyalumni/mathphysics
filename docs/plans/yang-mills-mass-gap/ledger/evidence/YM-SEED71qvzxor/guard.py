"""Directed arithmetic for the registered noncommuting two-column control."""
from fractions import Fraction as F

UNIT = 2**160


def lower(x):
    return x.numerator // x.denominator


def upper(x):
    return -lower(-x)


def power(x, p):
    assert 0 <= x <= 1 and p > 0 and p & (p - 1) == 0
    a, b = lower(UNIT * x), upper(UNIT * x)
    for _ in range(p.bit_length() - 1):
        a = a * a // UNIT
        b = (b * b + UNIT - 1) // UNIT
    return F(a, UNIT), F(b, UNIT)


def test(p, j, large):
    x = F(p - j, p)
    d = F(1, 2)
    c = x * (x - d) / (2 * x - d)
    l = 2 * (p.bit_length() - 1)
    m = 2**p if large else 32
    g = sum(c * ((a == 0) + d**a) for a in range(l))
    h = sum((a + 1) * c * ((a == 0) + d**a) for a in range(l))
    g_hi = g + 2 * c * d**l / (1 - d)
    h_hi = h + 2 * c * d**l * ((l + 1) / (1 - d) + d / (1 - d)**2)
    if not (0 < g <= g_hi < 1 and 0 < h <= h_hi):
        print(p, j, large, "invalid denominators")
        return False
    v = h / (h + 1 - g)
    v_hi = h_hi / (h_hi + 1 - g_hi)
    low = power(v, p)[0]
    retained_cap = power(1 / (2 - v_hi), p)[1]
    high = (m + 1) * d**p + retained_cap
    direct = power(x, p)
    tiny = power(c / (2 * x), p)
    r, s = [direct[i] + tiny[i] + m * d**p for i in range(2)]
    passed = 2 * c + d > 1 and low <= r <= s <= high
    if large:
        passed &= 1 < r and high > F(30, 1000)
        if j == 4:
            passed &= retained_cap < F(30, 1000)
    elif j == 4:
        passed &= high < F(30, 1000)
    else:
        passed &= low > F(40, 1000)
    print(p, j, "2^p" if large else "32", lower(low * 10**6),
          lower(r * 10**6), upper(s * 10**6), upper(high * 10**6),
          "PASS" if passed else "FAIL")
    return passed


if __name__ == "__main__":
    print("p j M lower direct_lo direct_hi upper decision (millionths)")
    checks = [test(p, j, large) for p in (128, 512, 2048, 8192)
              for j in (3, 4) for large in (False, True)]
    failures = len(checks) - sum(checks)
    print("SUMMARY cases", len(checks), "failures", failures)
    raise SystemExit(int(failures > 0))
