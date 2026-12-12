# Independent rational check of the YM-R138b diagonal comparison.
#
# Scope: every numerical inequality used in notes/YM-R138b-diagonal.md, sections 2 to 6.
# That covers the predicted scalar signs, the derivative (monotonicity) bound on [a, u],
# the diagonal jump drop (7), the integer jump/path bookkeeping and the fixed multiplier
# checks of section 6. It does not check the analytic arguments (2)-(5). Those need
# separate independent review.
#
# THIRD method. It is independent of the series and integral packets of YM-R138 section 8.
#   log x for rational x > 0:
#     if x > 1, use log x = -log(1/x);
#     for 0 < x <= 1, write x = v / 2^e with v in (1/2, 1] and integer e >= 0;
#     -log v = -log(1 - z) with z = 1 - v in [0, 1/2) is bounded by the one-sided
#     Taylor series sum_{n>=1} z^n / n. All terms are nonnegative, so a partial sum is a
#     lower bound. A geometric tail gives the upper bound:
#         sum_{n>N} z^n / n <= z^(N+1) / ((N+1)(1-z)).
#     log 2 = -log(1 - 1/2) uses the same series.
#   Fractional powers: u^(1/5) <= T is certified by the exact fifth power T^5 >= u.
#   (495/1000)^5 < a certifies a^(1/5) > 495/1000. Bisection with exact fifth powers
#   is used only for tighter cross-checks.
#
# Only fractions.Fraction and Python integers are used. No floats, no files, no system
# access. Enclosures are printed as outward-rounded integers in units of 1e-16.
# The exit status is nonzero on any failed check or on any internal error.

from fractions import Fraction as F

N_TERMS = 120                  # series terms; tail <= 2^-120 for z < 1/2
UNIT = 10 ** 16                # reporting unit 1e-16
WIDTH_MAX = F(1, 10 ** 20)     # maximum allowed exact width of any enclosure

FAILS = []
COUNT = [0]


def check(name, ok, detail=""):
    COUNT[0] += 1
    print("PASS" if ok else "FAIL", name, detail)
    if not ok:
        FAILS.append(name)


def floor_int(x):
    x = F(x)
    return x.numerator // x.denominator


def ceil_int(x):
    x = F(x)
    return -((-x.numerator) // x.denominator)


# ---------------- interval arithmetic on pairs (lo, hi) of Fractions ----------------

def pt(c):
    c = F(c)
    return (c, c)


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def sub(x, y):
    return (x[0] - y[1], x[1] - y[0])


def neg(x):
    return (-x[1], -x[0])


def mul(x, y):
    p = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    return (min(p), max(p))


def div(x, y):
    if not y[0] > 0:
        raise ValueError("division by an interval that is not strictly positive")
    return mul(x, (1 / y[1], 1 / y[0]))


# ---------------- logarithm, method 3 ----------------

def neg_log_one_minus(z):
    # Encloses -log(1 - z) for rational 0 <= z <= 1/2.
    z = F(z)
    if not (0 <= z <= F(1, 2)):
        raise ValueError("series argument outside [0, 1/2]")
    s = F(0)
    p = F(1)
    for n in range(1, N_TERMS + 1):
        p *= z
        s += p / n
    tail = p * z / ((N_TERMS + 1) * (1 - z))
    return (s, s + tail)


LOG2 = neg_log_one_minus(F(1, 2))


def log_iv(x):
    x = F(x)
    if not x > 0:
        raise ValueError("log of a nonpositive number")
    if x > 1:
        return neg(log_iv(1 / x))
    e = 0
    v = x
    while v <= F(1, 2):
        v *= 2
        e += 1
    # Now x = v / 2^e with v in (1/2, 1], so log x = log v - e log 2.
    lo, hi = neg_log_one_minus(1 - v)          # encloses -log v
    return (-hi - e * LOG2[1], -lo - e * LOG2[0])


def fifth_root_iv(x, steps=72):
    # Bisection with exact fifth powers. Invariant: lo^5 <= x <= hi^5, 0 <= x <= 1.
    x = F(x)
    if not (0 <= x <= 1):
        raise ValueError("fifth root argument outside [0, 1]")
    lo, hi = F(0), F(1)
    for _ in range(steps):
        mid = (lo + hi) / 2
        if mid ** 5 <= x:
            lo = mid
        else:
            hi = mid
    if not (lo ** 5 <= x <= hi ** 5):
        raise ValueError("fifth root invariant broken")
    return (lo, hi)


# ---------------- functions of YM-R138 ----------------

def phi_iv(w):
    # phi(w) = 2 log(1+w) - log(1+w^2)
    w = F(w)
    return sub(mul(pt(2), log_iv(1 + w)), log_iv(1 + w * w))


def L_iv(w):
    # L(w) = -log w
    return neg(log_iv(w))


def H2_iv(w):
    # H_2(w) = log(1+w^2) + 2 w^2 L(w) / (1+w^2)
    w = F(w)
    return add(log_iv(1 + w * w), mul(pt(2 * w * w / (1 + w * w)), L_iv(w)))


def dphi(w):
    # phi'(w), exact rational
    w = F(w)
    return 2 / (1 + w) - 2 * w / (1 + w * w)


def b_iv(w):
    # b(w) = (phi(w) + H_2(w)) / (w phi'(w)); the denominator is checked positive below
    w = F(w)
    return div(add(phi_iv(w), H2_iv(w)), pt(w * dphi(w)))


# ---------------- reporting ----------------

def show(name, iv):
    lo, hi = iv
    li, ui = floor_int(lo * UNIT), ceil_int(hi * UNIT)
    print(f"ENCL {name}: [{li}, {ui}] x 1e-16")
    ok = lo <= hi and hi - lo <= WIDTH_MAX and ui - li <= 2
    check("width of " + name, ok, f"(outward width {ui - li} units)")
    return iv


def less(name, x, y):
    # Strict x < y, certified by a positive lower bound of y - x.
    m = sub(y, x)
    li, ui = floor_int(m[0] * UNIT), ceil_int(m[1] * UNIT)
    check(name, m[0] > 0 and li >= 1, f"(margin in [{li}, {ui}] x 1e-16)")
    return m


def overlap(name, x, y):
    check(name, x[0] <= y[1] and y[0] <= x[1])


# ---------------- design constants (tasks/YM-R138b.md) ----------------

a = F(3, 100)
u = F(63, 2000)
W = F(4, 125)
A = F(351, 100)
M = 16384
r = F(6, 5)
R = r + F(1, M)
K_LOW = F(591, 10000)
K_HIGH = F(61, 1000)
DROP = F(1, 4000)

print("YM-R138b third check: range reduction to [1/2,1], series of -log(1-y), geometric tail")
print("Predictions under test:")
print("  phi(a) < 591/10000; phi(u) > 61/1000; 3 b(W)(1+1/M) < A; L(u) < A")
print("  (R-1)(A-L(u)) + 3 b(W)/M < log(W/u); R^8 < 9/2")
print("  phi - R^3 B_r decreasing on [a,u]; phi(u) - R^3 B_r(u) - (R^4-1) H_2(W) > 1/4000")
print("  section 6 multipliers: q^-5 > 170/169, q^-910 > 450/169, K_23m < 1/17, K_4096m < 1/45")

# ---- 0. self-tests of the logarithm ----
print("-- 0. logarithm self-tests")
show("log 2", LOG2)
overlap("log 2 matches decimal bracket", LOG2,
        (F(6931471805599453094, 10 ** 19), F(6931471805599453095, 10 ** 19)))
for y in (u, W, u * u, W * W, F(1, 64), F(1, 2), F(3)):
    # For y >= 0: y - y^2/2 <= log(1+y) <= y - y^2/2 + y^3/3.
    overlap(f"log(1+{y}) within elementary bracket", log_iv(1 + y),
            (y - y * y / 2, y - y * y / 2 + y ** 3 / 3))
overlap("log(3/2) + log(4/3) matches log 2", add(log_iv(F(3, 2)), log_iv(F(4, 3))), LOG2)
overlap("log(125/4) matches 3 log 5 - 2 log 2", log_iv(F(125, 4)),
        sub(mul(pt(3), log_iv(5)), mul(pt(2), LOG2)))

# ---- 1. orderings ----
print("-- 1. orderings of the constants")
check("0 < a < u < W < 1/4", 0 < a < u < W < F(1, 4))
check("1 < r <= R < 2", 1 < r <= R < 2)
check("d = w/(1+w) <= 1/5 at w = 1/4", F(1, 4) / (1 + F(1, 4)) == F(1, 5))
check("591/10000 < 61/1000 and 61/1000 > 595/10000 (a local upper bound)",
      K_LOW < K_HIGH and K_HIGH > F(595, 10000))
check("phi'(W) > 0", dphi(W) > 0)

# ---- 2. scalar predictions ----
print("-- 2. scalar predictions")
phi_a = show("phi(a)", phi_iv(a))
phi_u = show("phi(u)", phi_iv(u))
phi_q = show("phi(1/4)", phi_iv(F(1, 4)))
H2W = show("H2(W)", H2_iv(W))
bW = show("b(W)", b_iv(W))
Lu = show("L(u)", L_iv(u))
LW = show("L(W)", L_iv(W))
logWu = show("log(W/u)", log_iv(W / u))

less("phi(a) < 591/10000", phi_a, pt(K_LOW))
less("phi(u) > 61/1000", pt(K_HIGH), phi_u)
less("phi(1/4) > 61/1000", pt(K_HIGH), phi_q)
less("H2(W) > 0", pt(0), H2W)
less("3 b(W)(1+1/M) < A", mul(pt(3 * (1 + F(1, M))), bW), pt(A))
less("L(u) < A", Lu, pt(A))
overlap("log(W/u) matches L(u) - L(W)", logWu, sub(Lu, LW))
lhs6 = add(mul(pt(R - 1), sub(pt(A), Lu)), mul(pt(F(3, M)), bW))
show("(R-1)(A-L(u)) + 3b(W)/M", lhs6)
less("(6): (R-1)(A-L(u)) + 3b(W)/M < log(W/u)", lhs6, logWu)
hit = sub(Lu, lhs6)
less("first hit excluded: L(u) - (R-1)(A-L(u)) - 3b(W)/M > L(W)", LW, hit)
check("R^8 < 9/2 (exact)", R ** 8 < F(9, 2), f"(R^8 = {R ** 8})")

# ---- 3. derivative: phi - R^3 B_r decreasing on [a, u] ----
print("-- 3. derivative bound on [a, u]")
s5 = F(495, 1000)
p6 = F(16, 1000)
T = (1 + (32 * u - 1) / 5) / 2          # tangent of x^(1/5) at 1/32, evaluated at u
check("tangent point (1/2)^5 == 1/32", F(1, 2) ** 5 == F(1, 32))
check("tangent value T == 313/625", T == F(313, 625))
check("T^5 >= u, so u^(1/5) <= T (exact fifth power)", T ** 5 >= u)
check("(495/1000)^5 < a, so w^(1/5) > 495/1000 for w >= a", s5 ** 5 < a)
check("u^(6/5) <= u T < 16/1000", u * T < p6)
# For a <= w <= u: phi'(w) = 2(1-w)/((1+w)(1+w^2)) <= 2(1-w)/(1+w) <= 2(1-a)/(1+a).
# B_r'(w) = 2r(w^(1/5)/(1+w^(6/5)) - w/(1+w^2)) >= 2r(s5/(1+p6) - u).
dphi_up = 2 * (1 - a) / (1 + a)
dB_lo = 2 * r * (s5 / (1 + p6) - u)
check("B_r' lower bound 2r(s5/(1+p6) - u) > 0", dB_lo > 0)
check("r^3 * B_r' lower bound > phi' upper bound 2(1-a)/(1+a)",
      r ** 3 * dB_lo > dphi_up,
      f"(margin {floor_int((r ** 3 * dB_lo - dphi_up) * UNIT)} x 1e-16)")
check("R^3 >= r^3 (so the R^3 version also holds)", R ** 3 >= r ** 3)
# Grid sanity (not a proof): exact identity for phi' and a direct sign of the derivative.
grid_ok = True
for i in range(21):
    w = a + (u - a) * F(i, 20)
    lo5, hi5 = fifth_root_iv(w)
    ident = dphi(w) == 2 * (1 - w) / ((1 + w) * (1 + w * w))
    dD_up = dphi(w) - R ** 3 * 2 * r * (lo5 / (1 + w * hi5) - w / (1 + w * w))
    ok = ident and dphi(w) <= dphi_up and lo5 > s5 and w * hi5 < p6 and dD_up < 0
    if not ok:
        print("  grid failure at w =", w)
    grid_ok = grid_ok and ok
check("grid of 21 points on [a,u]: phi' identity, uniform bounds, d/dw(phi - R^3 B_r) < 0",
      grid_ok)

# ---- 4. diagonal jump drop (7) ----
print("-- 4. diagonal jump drop")
# B_r(u) <= Btan := 2 log(1 + u T) - r log(1 + u^2), since u^(6/5) <= u T and log increases.
Btan = show("Btan(u)", sub(mul(pt(2), log_iv(1 + u * T)), mul(pt(r), log_iv(1 + u * u))))
drop = show("phi(u) - R^3 Btan(u) - (R^4-1) H2(W)",
            sub(sub(phi_u, mul(pt(R ** 3), Btan)), mul(pt(R ** 4 - 1), H2W)))
less("(7) Lower certificate at the tangent exceeds 1/4000", pt(DROP), drop)
slack_lo = drop[0] - DROP
check("recorded slack: lower bound of slack above 1/4000 >= 78835/10^9",
      slack_lo >= F(78835, 10 ** 9), f"(floor at 1e-9: {floor_int(slack_lo * 10 ** 9)})")
# Tighter cross-check with a bisection fifth root of u.
ru = fifth_root_iv(u)
check("bisection root of u lies below tangent T", ru[1] <= T)
Bt = show("B_r(u) tight",
          sub(mul(pt(2), (log_iv(1 + u * ru[0])[0], log_iv(1 + u * ru[1])[1])),
              mul(pt(r), log_iv(1 + u * u))))
check("B_r(u) tight upper <= Btan upper", Bt[1] <= Btan[1])
less("B_r(u) > 0", pt(0), Bt)
drop_t = show("drop tight",
              sub(sub(phi_u, mul(pt(R ** 3), Bt)), mul(pt(R ** 4 - 1), H2W)))
less("tight drop > 1/4000", pt(DROP), drop_t)
check("tight drop lower >= tangent drop lower", drop_t[0] >= drop[0])

# ---- 5. jump count and integer path ----
print("-- 5. jumps and integer lengths")
check("61/1000 - 8/4000 == 59/1000 < 591/10000",
      K_HIGH - 8 * DROP == F(59, 1000) and F(59, 1000) < K_LOW)
# For j >= M: ceil(6j/5) <= 6j/5 + 4/5 < 6j/5 + j/M = R j, since j/M >= 1 > 4/5.
check("4/5 < 1 (ceiling slack below j/M for j >= M)", F(4, 5) < 1)
path_ok = True
for m in (M, M + 1, M + 2, M + 3, M + 4, 5 * M + 3, 10 ** 9 + 7):
    k = m
    for _ in range(8):
        kn = (6 * k + 4) // 5               # ceil(6k/5)
        path_ok = path_ok and k < kn < 2 * k and kn <= R * k
        k = kn
    path_ok = path_ok and k <= R ** 8 * m and 2 * k <= 9 * m
check("eight ceiling jumps stay within R^8 m <= 9m/2 for sample m >= M", path_ok)

# ---- 6. fixed multipliers ----
print("-- 6. fixed multiplier checks")
C = F(169, 10)
q = F(99879, 100000)
h = F(121, 100000)
check("h == 1 - q and 0 < q < 1", h == 1 - q and 0 < q < 1)
check("1/q > 1 + h", 1 / q > 1 + h)
check("(1+h)^5 >= 1 + 5h > 170/169", (1 + h) ** 5 >= 1 + 5 * h > F(170, 169))
check("q^-5 > 170/169 (exact)", q ** -5 > F(170, 169))
c2 = 910 * 909 // 2
second = 1 + 910 * h + c2 * h * h
check("(1+h)^910 >= 1 + 910h + C(910,2) h^2", (1 + h) ** 910 >= second)
check("1 + 910h + C(910,2) h^2 > 27/10 > 450/169", second > F(27, 10) > F(450, 169))
check("q^-910 > 450/169 (exact)", q ** -910 > F(450, 169))
check("2*23/9 = 46/9 > 5 and 2*4096/9 = 8192/9 > 910",
      F(2 * 23, 9) == F(46, 9) > 5 and F(2 * 4096, 9) == F(8192, 9) > 910)
check("23 >= 9/2 and 4096 >= 9/2", 23 >= F(9, 2) and 4096 >= F(9, 2))
check("(1/C)(169/170) == 1/17 and (1/C)(169/450) == 1/45",
      (1 / C) * F(169, 170) == F(1, 17) and (1 / C) * F(169, 450) == F(1, 45))
check("4096 == 2^12", 4096 == 2 ** 12)

# Print the same eleven margins as the author in their order.
print("-- margins in design order")
margins = [
    sub(pt(K_LOW), phi_a),
    sub(phi_u, pt(K_HIGH)),
    sub(pt(A), mul(pt(3 * (1 + F(1, M))), bW)),
    sub(pt(A), Lu),
    sub(logWu, lhs6),
    pt(F(9, 2) - R ** 8),
    pt(a - s5 ** 5),
    pt(p6 - u * T),
    pt(r ** 3 * dB_lo - dphi_up),
    sub(drop, pt(DROP)),
    pt(K_LOW - (K_HIGH - 8 * DROP)),
]
for index, gap in enumerate(margins, 1):
    show(f"design-{index}", gap)
    check(f"strict design-{index}", gap[0] > 0)

# ---- summary ----
print("--")
if FAILS:
    print(f"FAILED {len(FAILS)} of {COUNT[0]} checks:")
    for name in FAILS:
        print("  offending:", name)
    raise SystemExit(1)
print(f"ALL {COUNT[0]} CHECKS PASSED")
