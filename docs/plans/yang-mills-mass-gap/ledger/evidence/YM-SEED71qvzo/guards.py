"""Independent rational guards for the aspect and mixed-pressure comparisons."""
from fractions import Fraction as Q


def basic_log(x):
    """Enclose log on [1, 2] using the odd atanh expansion."""
    if not 1 <= x <= 2:
        raise ValueError(x)
    t = (x - 1) / (x + 1)
    lo = 2 * sum(t**i / i for i in range(1, 32, 2))
    return lo, lo + 2 * t**33 / (33 * (1 - t**2))


LOG2 = basic_log(Q(2))


def log_bounds(x):
    x = Q(x)
    if x <= 0:
        raise ValueError(x)
    shift = 0
    while x < 1:
        x *= 2
        shift -= 1
    while x > 2:
        x /= 2
        shift += 1
    lo, hi = basic_log(x)
    left, right = sorted(shift * y for y in LOG2)
    return lo + left, hi + right


def low(x):
    return log_bounds(x)[0]


def high(x):
    return log_bounds(x)[1]


def root(w, p, q):
    """Integer comparison for 0 < w**(p/q) < 1."""
    scale = 10**18
    a, b = 0, scale
    rhs = w.numerator**p * scale**q
    factor = w.denominator**p
    while b - a > 1:
        mid = (a + b) // 2
        if mid**q * factor <= rhs:
            a = mid
        else:
            b = mid
    if not a**q * factor <= rhs < b**q * factor:
        raise ArithmeticError((w, p, q))
    return Q(a, scale), Q(b, scale)


def frac(x):
    return x / (1 + x)


def phi2(w):
    return 2 * low(1 + w) - high(1 + w * w)


r, tau = Q(16, 9), Q(9, 16)


def aspect(w):
    """Cost, full-axis entropy and upper logarithmic speed."""
    x0, x1 = root(w, 16, 9)
    ell = high(1 / w)
    lower = r * low(1 + w) - high(1 + x1)
    upper = r * high(1 + w) - low(1 + x0)
    entropy = high(1 + x1) + r * frac(x1) * ell
    speed = (high(1 + w) + frac(x1) * ell) / (frac(w) - frac(x1))
    return lower, upper, entropy, speed


def J(w):
    x0, x1 = log_bounds(1 / w)
    a = 3 * (1 + w)
    b = 3 * (1 + w)**2 / w
    return (-1 + a / x1 + b * low(1 + w) / x1**2,
            -1 + a / x0 + b * high(1 + w) / x0**2)


def price_lower(n):
    return (1 + Q(".99999") * low(n)) / (n + 1)


def interpolation_lower(y, z, n):
    return y**5 * (y / z)**18 > Q(1, n)**5


def check(group, entries):
    failures = [name for name, holds in entries if not holds]
    print(group, "checks", len(entries), "failures", len(failures))
    for name in failures:
        print("FAIL", group, name)
    return len(failures)


def check_aspect():
    u, w, z = Q(".02165"), Q(".02170"), Q(".03309")
    v = 1 + Q(16, 200000)
    x = root(w, 16, 9)[1]
    return check("aspect-064", [
        ("K", phi2(z) > Q(".064")),
        ("round", high(1 / z) - Q(42, 200000) > high(1 / Q(".0331"))
         and low(Q(".0331") / z) > Q(42, 200000)),
        ("new-odds", Q(".0331")**9 < u**8),
        ("ell", Q("3.830") < low(1 / w) < high(1 / w) < Q("3.831")),
        ("x", x < Q(".001104")),
        ("fraction", frac(w) > Q(".021239")),
        ("log", high(1 + w) < Q(".021468")),
        ("speed", 3 * aspect(w)[3] < Q("3.829")),
        ("speed-loose", 3 * (Q(".021468") + Q("3.831") * Q(".001104"))
         < Q("3.829") * (Q(".021239") - Q(".001104"))),
        ("hit", Q("3.829") * (v - 1) < Q(1, 434) < low(w / u)),
        ("shift", Q("3.829") * v < Q("3.830")),
        ("recovery", Q("3.830") + Q(1024, 434) - Q(1, 434) > 6),
        ("entropy", 6 * r > high(30000) and Q(15 * 12, 30000) < Q(1, 45)),
        ("longer-weight", aspect(u)[0] > r * high(Q("1.0209"))),
    ])


def check_mixed():
    m = 10**8
    w1, w, a = Q(".0219"), Q(".022"), Q(".0215")
    e0, e1 = Q("3.825675"), Q("3.8220125")
    v = 1 + Q(8, m)
    U = Q("16.01")
    s, t = Q(".018"), Q(".127")
    b1 = (Q(".021664") + Q("3.822") * Q(".0011205")) / (
        Q(".021430") - Q(".0011205"))
    b2 = (Q(".021762") + Q("3.817") * Q(".001130")) / (
        Q(".021526") - Q(".001130"))
    return check("mixed-0645", [
        ("K", phi2(Q(".033351")) > Q(".0645")),
        ("round", low(1 / Q(".033351")) > Q("3.40061") >
         Q("3.4006") + Q(90, m)),
        ("initial", Q("3.4006") * Q(9, 8) == e0),
        ("ell1", Q("3.821") < low(1 / w1) < high(1 / w1) < Q("3.822")),
        ("ell2", Q("3.816") < low(1 / w) < high(1 / w) < Q("3.817")),
        ("speed1", aspect(w1)[3] <= b1 and 3 * v * b1 < Q("3.833")),
        ("speed2", aspect(w)[3] <= b2 and 3 * v * b2 < Q("3.836")),
        ("stage1", (3 * e0 - Q("3.833")) / 2 == e1),
        ("stage2", (4 * Q("3.822") - Q("3.836")) / 3 > Q("3.8173")),
        ("hit", Q("3.836") * (v - 1) < Q(".000001")),
        ("P", aspect(a)[0] > Q(".036") and aspect(w)[1] < Q(".040")),
        ("H", aspect(w)[2] < Q(".009")),
        ("V", v**2 * Q(2 * m, m - 16)**4 < U),
        ("D-z", Q(9, 32) * tau * (U * Q(".040") + (U - 1) *
         Q(".009") - Q(".036")) < Q(".118")),
        ("D-y", a**7 > Q(".050")**9 and tau * (Q(".050") -
         Q(".050")**2 / 2 - Q(7, 9) * a) > s),
        ("upper-sum", low(1 + t) > Q(".118") + high(1 + Q(1, 65000))),
        ("lower-sum", interpolation_lower(s, t, 65000)),
        ("negative-control", s**5 * (s / t)**18 < Q(1, 50000)**5),
        ("log-floor", 11 < low(65000) < high(65000) < 12),
        ("power-floor", 1 - 12 * (v - 1) > Q(".99999")),
        ("price", price_lower(65000) > Q(".00018")),
        ("rebate", 3 * v * (b2 - Q(".00018") / w) < Q("3.813")),
        ("low-exit", low(Q(".02165") / a) > Q(".000001")),
        ("high-exit", Q("3.813") + 8 * Q(".004") > high(1 / Q(".02165"))),
    ])


def check_optimum():
    lo, mid, hi = Q(".0207"), Q(".021"), Q(".0213")
    z = Q(".03334")
    return check("old-aspect-limit", [
        ("left", 0 < J(hi)[0] < J(hi)[1] < Q(".01")),
        ("right", -Q(".01") < J(lo)[0] < J(lo)[1] < 0),
        ("width", max(high(mid / lo), high(hi / mid)) < Q(".015")),
        ("center", (frac(mid) - 3 * low(1 + mid) / high(1 / mid)) / 4
         < Q(".001108")),
        ("maximum", Q(".001108") + hi * Q(".01") * Q(".015") / 4
         < Q(".001109")),
        ("counter", frac(z*z) > Q(".001109") and
         2 * high(1 + z) - low(1 + z*z) < Q(".0645")),
    ])


def check_exploratory():
    w, a, u0 = Q(".02225"), Q(".02169"), Q(".03352")
    x0, _ = root(w, 16, 9)
    e0, e1 = Q("3.820"), Q("3.806")
    z, V = Q(9, 32), Q("16.001")
    y0 = root(a, 7, 9)[0]
    ycap = tau * (low(1 + y0) - Q(7, 9) * high(1 + a))
    sz, sy = Q(".1187"), Q(".01865")
    return check("exploratory-0648", [
        ("K", phi2(u0) > Q(".0648")),
        ("ell-seed", Q(9, 8) * low(1 / u0) > e0),
        ("ell-W", Q("3.805") < low(1 / w) < high(1 / w) < e1),
        ("P", aspect(a)[0] > Q(".037") and aspect(w)[1] < Q(".0381")),
        ("H", aspect(w)[2] < Q(".009")),
        ("D", frac(w) - frac(x0) < Q(".02065")),
        ("speed", 3 * aspect(w)[3] < Q("3.842")),
        ("u", root(a, 7, 9)[0] > Q(".0508")),
        ("C-dot", 1 - high(1 + a) / a > Q(".0106")),
        ("N-dot", (r - 1) * low(1 / w) - 1 > Q("1.95")),
        ("b-lower", (1 + low(1 / w) * Q(".0508")) / Q(".9492")
         > Q("1.25")),
        ("slope", Q(".0106") + Q(".0508") * (Q("1.95") + (r - 1)
         * Q("1.25")) > Q(".9492") / 6),
        ("startup", Q("3.830") - Q(".010") * Q(64, 27) > e1),
        ("D-z", z * tau * (V * Q(".0381") + (V-1) * Q(".009")
         - Q(".037")) < Q(".112")),
        ("D-y", ycap > high(1 + sy)),
        ("upper-sum", low(1 + sz) > Q(".112") + z * high(1 + Q(1, 43000))),
        ("lower-sum", interpolation_lower(sy, sz, 43000)),
        ("price", price_lower(43000) > Q(".000265")),
        ("rebate", Q("3.842") - 3 * Q(".000265") / Q(".02065")
         < Q("3.804")),
        ("low-exit", low(1 / Q(".021695")) - Q("3.830") > Q(".0004")),
    ])


if __name__ == "__main__":
    failed = sum((check_aspect(), check_mixed(), check_optimum(),
                  check_exploratory()))
    print("SUMMARY", "failures", failed)
    raise SystemExit(int(failed != 0))
