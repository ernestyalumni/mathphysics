#!/usr/bin/env python3
"""YM-N31Ar independent exact interval reducer, with no data input."""

from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt
import json


@dataclass(frozen=True)
class Bound:
    lo: F
    hi: F

    def __post_init__(self):
        if self.lo > self.hi:
            raise ValueError("reversed interval")

    @staticmethod
    def of(x):
        return x if isinstance(x, Bound) else Bound(F(x), F(x))

    def __add__(self, other):
        other = Bound.of(other)
        return Bound(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Bound(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -Bound.of(other)

    def __rsub__(self, other):
        return Bound.of(other) + -self

    def __mul__(self, other):
        other = Bound.of(other)
        products = tuple(a * b for a in (self.lo, self.hi)
                         for b in (other.lo, other.hi))
        return Bound(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = Bound.of(other)
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError("interval spans zero")
        return self * Bound(1 / other.hi, 1 / other.lo)

    def __pow__(self, n):
        if self.lo < 0:
            raise ValueError("only nonnegative power bases are used")
        if not isinstance(n, int) or n < 0:
            raise ValueError("invalid power")
        return Bound(self.lo ** n, self.hi ** n)

    def sign(self):
        if self.lo > 0:
            return "positive"
        if self.hi < 0:
            return "negative"
        return "unresolved"


def decimal_integer(i, digits):
    sign = "-" if i < 0 else ""
    whole, rest = divmod(abs(i), 10 ** digits)
    return f"{sign}{whole}.{rest:0{digits}d}"


def decimal_interval(z, digits=18):
    scale = 10 ** digits
    lower = (z.lo.numerator * scale) // z.lo.denominator
    upper = -((-z.hi.numerator * scale) // z.hi.denominator)
    return [decimal_integer(lower, digits), decimal_integer(upper, digits)]


def ratio_bounds(t, depth=256):
    # r_n = I_(n+1)/I_n. I_n-I_(n+2)=2(n+1)I_(n+1)/t.
    # The starting interval includes every nonnegative r_depth by
    # the recurrence and the positivity of the subsequent ratio.
    if t <= 0 or depth < 3:
        raise ValueError("invalid t or depth")
    z = Bound(F(0), min(F(1), t / (2 * (depth + 1))))
    result = {}
    for n in range(depth - 1, 0, -1):
        denominator = 2 * (n + 1) + t * z
        z = Bound.of(t) / denominator
        if n in (1, 2):
            result[n] = z
    return result[1], result[2]


def f0(r):
    if not 0 <= r.lo <= r.hi < 1:
        raise ArithmeticError("uncontrolled relative electric ratio")
    # r/(1-r) is increasing on this interval.
    return Bound(r.lo / (1 - r.lo), r.hi / (1 - r.hi))


def coefficients(x, w):
    u = f0(x ** 4)
    v = f0(x ** 2)
    h = f0((x ** 3) * w)
    y = f0(w ** 4)
    return {
        "full": (F(1, 8) + u / 2 - y / 4,
                 u / 4 - v / 16 - h * F(3, 16)),
        "mag": (F(1, 4) + u / 2,
                F(3, 32) + u / 4 - v / 16),
        "elec": (F(1, 8) + u / 2, u / 4 - v / 16),
    }


def graph_polynomial(lam):
    return (lam - 4) * ((lam - 8) ** 2 - 8) - 4 * (lam - 8)


def two_cube_radius(steps=80):
    lo, hi = F(111, 10), F(56, 5)
    assert graph_polynomial(lo) < 0 < graph_polynomial(hi)
    for _ in range(steps):
        m = (lo + hi) / 2
        value = graph_polynomial(m)
        if value == 0:
            return Bound.of(m)
        if value < 0:
            lo = m
        else:
            hi = m
    return Bound(lo, hi)


def affine_min(a, b, top):
    # If b<0 its minimum is at the known top eigenvalue.
    # For b>=0 or unresolved b use the entire possible spectrum.
    if b.hi < 0:
        return a + b * top, "known_radius"
    return a + b * Bound(F(0), top.hi), "all_modes_enclosure"


def signed_window(g, delta, faces, digits=30):
    if g.sign() == "unresolved":
        return None
    margin = g.lo if g.lo > 0 else -g.hi
    radius = delta.lo / (64 * faces)
    # Charge half the proved response coefficient to the quartic term.
    square = margin * delta.lo ** 4 / (12400 * faces ** 4)
    scale = 10 ** digits
    root = isqrt((square.numerator * scale * scale) // square.denominator)
    s = min(F(root, scale), radius)
    s = F((s.numerator * scale) // s.denominator, scale)
    assert s >= 0 and s <= radius
    assert 6200 * faces ** 4 * s * s / delta.lo ** 4 <= margin / 2
    return decimal_integer(int(s * scale), digits)


def main():
    fixtures = [F(1, 4), F(1), F(2), F(23898, 10000), F(5, 2),
                F(3), F(4), F(8), F(64)]
    top_two = two_cube_radius()
    top = {"one": (6, Bound.of(8)), "two": (11, top_two)}
    rotor = F(7, 120) - top_two / 168
    results = []
    decisions = {}
    for t in fixtures:
        x, w = ratio_bounds(t)
        # Twice the recurrence depth is an independent enclosure
        # nesting check with the same terminal-ratio proof.
        x2, w2 = ratio_bounds(t, depth=512)
        assert x.lo <= x2.lo <= x2.hi <= x.hi
        assert w.lo <= w2.lo <= w2.hi <= w.hi
        delta = x ** 4 * (1 - x ** 2)
        if delta.lo <= 0:
            raise ArithmeticError("electric separation unresolved")
        coeffs = coefficients(x, w)
        item = {
            "t": str(t),
            "x": decimal_interval(x),
            "w": decimal_interval(w),
            "delta": decimal_interval(delta),
            "coefficients": {},
            "graphs": {},
            "truncation_all_modes": {},
        }
        for mode, (a, b) in coeffs.items():
            item["coefficients"][mode] = [decimal_interval(a), decimal_interval(b)]
            if mode != "full":
                all_modes = a + b * Bound(F(0), F(24))
                item["truncation_all_modes"][mode] = {
                    "interval": decimal_interval(all_modes),
                    "sign": all_modes.sign()
                }
        for graph, (faces, top_q) in top.items():
            item["graphs"][graph] = {}
            for mode, (a, b) in coeffs.items():
                g, support = affine_min(a, b, top_q)
                value = {
                    "interval": decimal_interval(g),
                    "sign": g.sign(),
                    "support": support,
                }
                if t in (F(23898, 10000), F(4)):
                    value["safe_s_30digits"] = signed_window(g, delta, faces)
                    value["radius"] = decimal_interval(delta / (64 * faces))
                if t == 64 and graph == "two" and mode == "full":
                    scaled = g / t
                    error = scaled - rotor
                    value["scaled"] = decimal_interval(scaled)
                    value["rotor_difference"] = decimal_interval(error)
                    decisions["P4_rotor"] = (
                        -F(1, 100) < error.lo <= error.hi < F(1, 100)
                    )
                item["graphs"][graph][mode] = value
        results.append(item)
    decisions["P1_one_positive"] = all(
        row["graphs"]["one"]["full"]["sign"] == "positive"
        for row in results
    )
    by_t = {F(row["t"]): row for row in results}
    decisions["P2_two_signs"] = all(
        by_t[t]["graphs"]["two"]["full"]["sign"] == sign
        for t, sign in ((F(23898, 10000), "positive"),
                        (F(4), "negative"), (F(64), "negative"))
    )
    decisions["P3_truncations_positive"] = all(
        row["truncation_all_modes"][mode]["sign"] == "positive"
        for row in results for mode in ("mag", "elec")
    )
    decisions["P5_nonzero_window"] = all(
        F(by_t[t]["graphs"][g]["full"]["safe_s_30digits"] or "0") > 0
        for t in (F(23898, 10000), F(4)) for g in ("one", "two")
    )
    print(json.dumps({
        "method": "positive Bessel continued fraction with exact endpoints",
        "radius_two": decimal_interval(top_two),
        "rotor_two": decimal_interval(rotor),
        "results": results,
        "decisions": decisions,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
