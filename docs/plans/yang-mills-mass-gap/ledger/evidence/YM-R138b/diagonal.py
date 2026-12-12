"""Outward rational checks for the two-path estimate, without input data."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path


source = Path(__file__).resolve().parent.parent / "YM-R138" / "constants.py"
if sha256(source.read_bytes()).hexdigest() != (
    "3fa68602d5f66997591edfa3e5ed3aaa5ef67da535069a0d00bf0a2d28931f23"
):
    raise ValueError("unexpected log enclosure source")
helpers = run_path(str(source))
scaled = helpers["scaled"]


def const(x):
    return x, x


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def sub(x, y):
    return x[0] - y[1], x[1] - y[0]


def mul(c, x):
    if c < 0:
        raise ValueError("expected a nonnegative factor")
    return c * x[0], c * x[1]


def comparisons(log):
    a, u, W, M = Q(3, 100), Q(63, 2000), Q(4, 125), Q(16384)
    r, A = Q(6, 5), Q(351, 100)
    R = r + 1 / M

    def phi(x):
        return sub(mul(2, log(1 + x)), log(1 + x**2))

    def H2(x):
        return add(log(1 + x**2), mul(2 * x**2 / (1 + x**2), log(1 / x)))

    def b(x):
        first = (1 + x) * (1 + x**2) / (x * (1 - x))
        second = x * (1 + x) / (1 - x)
        return add(mul(first, log(1 + x)), mul(second, log(1 / x)))

    # The derivative comparison uses a lower bound at the left
    # and an upper bound on the denominator over the whole interval.
    base = Q(495, 1000)
    cap = Q(16, 1000)
    tangent = (1 + (32 * u - 1) / 5) / 2
    dB = 2 * r * (base / (1 + cap) - u)
    dphi = 2 * (1 - a) / (1 + a)
    B = sub(mul(2, log(1 + u * tangent)), mul(r, log(1 + u**2)))
    growth = sub(const(A), log(1 / u))
    movement = add(mul(R - 1, growth), mul(3 / M, b(W)))
    terminal = add(mul(R**3, B), mul(R**4 - 1, H2(W)))
    return {
        "left cost": sub(const(Q(591, 10000)), phi(a)),
        "right cost": sub(phi(u), const(Q(61, 1000))),
        "step control": sub(const(A), mul(3 * (1 + 1 / M), b(W))),
        "shift": growth,
        "mixed control": sub(log(W / u), movement),
        "period length": const(Q(9, 2) - R**8),
        "fifth power": const(a - base**5),
        "tangent": const(cap - u * tangent),
        "derivative": const(r**3 * dB - dphi),
        "jump margin": sub(sub(phi(u), terminal), const(Q(1, 4000))),
        "eight jumps": const(Q(591, 10000) - (Q(61, 1000) - Q(8, 4000))),
    }


def main():
    direct = comparisons(helpers["series"])
    integral = comparisons(helpers["quadrature"])
    if direct.keys() != integral.keys():
        raise ValueError("names")
    scale = 10**9
    print("Outward bounds in units of 1/10^9. First series, then integral.")
    for name, (low, high) in direct.items():
        left, right = integral[name]
        if not (0 < low <= high and 0 < left <= right and max(low, left) <= min(high, right)):
            raise ValueError(name)
        print(f"{name:20} [{scaled(low, scale)}, {scaled(high, scale, True)}]"
              f" [{scaled(left, scale)}, {scaled(right, scale, True)}]")
    print(f"ACCEPTED {len(direct)} positive comparisons and both enclosures")


if __name__ == "__main__":
    main()
