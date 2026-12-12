"""Two exact certificates for the constants in the one-variable entropy envelope.

Uses only rational arithmetic, including the displayed outward rounding.
Run with Python 3 and no arguments. It does not read any measurements.
"""
from fractions import Fraction as Q
from functools import lru_cache


def demand(test, name):
    if not test:
        raise ValueError("failed comparison " + name)


def scaled(x, scale, upper=False):
    """Round outwards to integral multiples of 1/scale."""
    y = x * scale
    return -(-y // 1) if upper else y // 1


def down(x):
    return Q(scaled(x, 10**16), 10**16)


def up(x):
    return Q(scaled(x, 10**16, True), 10**16)


@lru_cache(None)
def series(x):
    """Direct series on the original argument, without range reduction."""
    demand(x >= 1, "series domain")
    z = (x - 1) / (x + 1)
    step = z * z
    power = z
    total = Q(0)
    terms = 200
    for k in range(terms):
        total += 2 * power / (2 * k + 1)
        power *= step
    tail = 2 * power / ((2 * terms + 1) * (1 - step))
    return down(total), up(total + tail)


@lru_cache(None)
def quadrature(x):
    """Convexity bounds for the integral of 1/t after reduction to [1,2]."""
    demand(x >= 1, "quadrature domain")
    if x > 2:
        first = quadrature(Q(2))
        second = quadrature(x / 2)
        return first[0] + second[0], first[1] + second[1]
    panels = 1024
    h = (x - 1) / panels
    lower, upper = Q(0), Q(0)
    for k in range(panels):
        a = 1 + k * h
        b = a + h
        lower += down(2 * h / (a + b))
        upper += up((h / a + h / b) / 2)
    return lower, upper


def expressions(log):
    def add(x, y):
        return x[0] + y[0], x[1] + y[1]

    def sub(x, y):
        return x[0] - y[1], x[1] - y[0]

    def mul(x, factor):
        demand(factor > 0, "positive coefficient")
        return x[0] * factor, x[1] * factor

    def const(x):
        return x, x

    def phi(w):
        return sub(mul(log(1 + w), 2), log(1 + w**2))

    def b(w):
        first = mul(log(1 + w), (1 + w) * (1 + w**2) / (w * (1 - w)))
        second = mul(log(1 / w), w * (1 + w) / (1 - w))
        return add(first, second)

    left, right = Q(3063, 100000), Q(3066, 100000)
    u, W, M = Q(61, 2000), Q(153, 5000), Q(2048)
    A, D, C = Q(3488, 1000), Q(591, 10000), Q(169, 10)
    loss = mul(add(const(1 - A), log(1 / u)), u + u**2)
    return {
        "left sign": sub(log(1 / left), mul(b(left), 3)),
        "right sign": sub(mul(b(right), 3), log(1 / right)),
        "lower limiting cost": sub(phi(left), const(Q(593, 10000))),
        "upper limiting cost": sub(const(Q(596, 10000)), phi(right)),
        "improvement": const(D - Q(1, 17)),
        "initial cost": sub(phi(u), const(D)),
        "contraction": const(1 - C * D),
        "logarithmic slack": sub(log(1 / u), const(A)),
        "mixed box": sub(log(W / u), mul(b(W), 3 / M)),
        "iteration": sub(const(A), mul(b(W), 3 * (1 + 1 / M))),
        "change of variable": sub(log(2 * C), add(const(A), loss)),
    }


def main():
    a, b = expressions(series), expressions(quadrature)
    demand(a.keys() == b.keys(), "comparison names")
    scale = 10**9
    print("Intervals in units of 1/10^9. The first is the series, the second the integral.")
    for name, (low, high) in a.items():
        left, right = b[name]
        demand(0 < low <= high and 0 < left <= right, name)
        demand(max(low, left) <= min(high, right), name + " overlap")
        print(f"{name:24} [{scaled(low, scale)}, {scaled(high, scale, True)}]"
              f" [{scaled(left, scale)}, {scaled(right, scale, True)}]")
    print(f"ACCEPTED {len(a)} strictly positive rational comparisons by each method")


if __name__ == "__main__":
    main()
