from fractions import Fraction as Q
from math import factorial

TERMS = 256
GRID = [Q(1, 4), Q(1), Q(2), Q(11949, 5000), Q(5, 2),
        Q(3), Q(4), Q(8), Q(64)]


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = self.lo if hi is None else Q(hi)
        assert self.lo <= self.hi

    def __add__(self, other):
        other = as_interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-as_interval(other))

    def __mul__(self, other):
        other = as_interval(other)
        endpoints = [a * b for a in (self.lo, self.hi)
                     for b in (other.lo, other.hi)]
        return Interval(min(endpoints), max(endpoints))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = as_interval(other)
        assert other.lo > 0 or other.hi < 0
        return self * Interval(1 / other.hi, 1 / other.lo)

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0 and self.lo >= 0
        return Interval(self.lo ** n, self.hi ** n)


def as_interval(value):
    return value if isinstance(value, Interval) else Interval(value)


def bessel(j, t):
    term = (t / 2) ** j / factorial(j)
    partial = term
    for m in range(1, TERMS):
        term *= (t / 2) ** 2 / (m * (m + j))
        partial += term
    first_omitted = term * (t / 2) ** 2 / (TERMS * (TERMS + j))
    ratio = (t / 2) ** 2 / ((TERMS + 1) * (TERMS + 1 + j))
    assert 0 <= ratio < 1
    return Interval(partial, partial + first_omitted / (1 - ratio))


def f0(z):
    assert 0 <= z.lo <= z.hi < 1
    return Interval(z.lo / (1 - z.lo), z.hi / (1 - z.hi))


def polynomial(lam):
    return (lam - 4) * ((lam - 8) ** 2 - 8) - 4 * (lam - 8)


def radius_two():
    lo, hi = Q(111, 10), Q(56, 5)
    assert polynomial(lo) < 0 < polynomial(hi)
    for _ in range(80):
        mid = (lo + hi) / 2
        if polynomial(mid) < 0:
            lo = mid
        else:
            hi = mid
    return Interval(lo, hi)


def directed_text(i, digits=18):
    scale = 10 ** digits
    lo = (i.lo.numerator * scale) // i.lo.denominator
    hi = -((-i.hi.numerator * scale) // i.hi.denominator)

    def format_fixed(v):
        sign = '-' if v < 0 else ''
        v = abs(v)
        return f"{sign}{v // scale}.{v % scale:0{digits}d}"

    return f"[{format_fixed(lo)},{format_fixed(hi)}]"


def sign(i):
    if i.lo > 0:
        return "positive"
    if i.hi < 0:
        return "negative"
    return "unresolved"


def graph_min(a, b, radius):
    assert b.hi < 0
    return a + b * radius


def entire_graph_lower(a, b):
    return min(a.lo, (a + 24 * b).lo)


def signed_window(coef, delta_lo, faces):
    if coef.lo > 0:
        margin = coef.lo
    elif coef.hi < 0:
        margin = -coef.hi
    else:
        return None
    error = 6200 * Q(faces) ** 4 / delta_lo ** 4
    n = 0
    while True:
        s = Q(1, 2 ** n)
        if s <= delta_lo / (64 * faces) and error * s ** 2 <= margin / 2:
            return n
        n += 1


radius = radius_two()
rotor_two = Interval(Q(7, 120)) - radius / 168
print("two_cube_radius", directed_text(radius))
print("two_cube_rotor_coefficient", directed_text(rotor_two))
for t in GRID:
    i1, i2, i3 = [bessel(j, t) for j in (1, 2, 3)]
    x, w = i2 / i1, i3 / i2
    assert 0 < x.lo <= x.hi < 1 and 0 < w.lo <= w.hi < 1
    U, V, W, Y = map(f0, (x ** 4, x ** 2, x ** 3 * w, w ** 4))
    full_a = Interval(Q(1, 8)) + U / 2 - Y / 4
    full_b = U / 4 - V / 16 - 3 * W / 16
    one = graph_min(full_a, full_b, Interval(8))
    two = graph_min(full_a, full_b, radius)
    mag_a = (Interval(Q(1, 2)) + U) / 2
    mag_b = (Interval(Q(1, 2)) + U) / 4 - (Interval(Q(1, 2)) + V) / 16
    elec_a = Interval(Q(1, 8)) + U / 2
    elec_b = U / 4 - V / 16
    lower_mag = entire_graph_lower(mag_a, mag_b)
    lower_elec = entire_graph_lower(elec_a, elec_b)
    delta = x ** 4 * (Interval(1) - x ** 2)
    print("t", str(t), "x", directed_text(x), "w", directed_text(w))
    print("one", sign(one), directed_text(one), "two", sign(two),
          directed_text(two), "b", directed_text(full_b))
    print("all_graph_truncated_lowers", directed_text(Interval(lower_mag)),
          directed_text(Interval(lower_elec)))
    assert one.lo > 0 and lower_mag > 0 and lower_elec > 0
    if t == Q(11949, 5000):
        assert two.lo > 0
    if t in (Q(4), Q(64)):
        assert two.hi < 0
    if t in (Q(11949, 5000), Q(4)):
        print("two_cube_signed_window", f"2^-{signed_window(two, delta.lo, 11)}")
    if t == Q(64):
        difference = two / t - rotor_two
        print("rotor_difference", directed_text(difference))
        assert difference.lo > -Q(1, 100) and difference.hi < Q(1, 100)
