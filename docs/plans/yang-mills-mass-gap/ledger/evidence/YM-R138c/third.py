"""YM-R138c independently encloses the design constants with rational arithmetic.

The third method uses a positive Taylor series with a geometric tail.
  log x = e*log 2 + log m, with m = x / 2^e in [1/2, 1] (exact range reduction),
  -log(1-y) = sum_{k>=1} y^k/k for y = 1-m in [0, 1/2], all terms positive, and
  the tail after n terms is <= y^(n+1) / ((n+1)(1-y)) (geometric majorant).
Each quantity is a pair (lo, hi) of Fractions with lo <= true value <= hi.
Margins are printed as [floor(lo*1e18), ceil(hi*1e18)] in units of 1e-18, so a reviewer
can check that they intersect the enclosures from methods 1 and 2.
This certifies constants only. The envelope, the sharpness construction and the
Wilson application still need separate reasoning. Uniqueness of the root in (0,1/4)
requires a separate proof. G1 and G2 only bracket a root.
"""
from fractions import Fraction as Fr

TAIL = Fr(1, 10**30)    # series truncation bound, below the required 1e-25
WIDTH = Fr(1, 10**25)   # every gap enclosure must be at least this tight
SCALE = 10**18


def iv(c):
    c = Fr(c)
    return (c, c)


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def scale(c, a):
    c = Fr(c)
    p, q = c * a[0], c * a[1]
    return (min(p, q), max(p, q))


def neg_log1m(y):
    """Enclosure of -log(1-y) for rational 0 <= y <= 1/2 (positive series plus tail)."""
    assert 0 <= y <= Fr(1, 2)
    s, p, k = Fr(0), Fr(1), 0
    while True:
        k += 1
        p *= y
        s += p / k
        tail = p * y / ((k + 1) * (1 - y))
        if tail < TAIL:
            return (s, s + tail)


LOG2 = neg_log1m(Fr(1, 2))  # log 2 = -log(1 - 1/2)


def log_iv(x):
    x = Fr(x)
    assert x > 0
    e, m = 0, x
    while m > 1:
        m /= 2
        e += 1
    while m < Fr(1, 2):
        m *= 2
        e -= 1
    lo, hi = neg_log1m(1 - m)  # log m lies in [-hi, -lo]
    return add((-hi, -lo), scale(e, LOG2))


def L(w):
    return scale(-1, log_iv(w))


def b(w):
    w = Fr(w)
    assert 0 < w < Fr(1, 4)
    c1 = (1 + w) * (1 + w * w) / (w * (1 - w))
    c2 = w * (1 + w) / (1 - w)
    return add(scale(c1, log_iv(1 + w)), scale(c2, L(w)))


def F(w):  # left minus right: L(w) - 3 b(w)
    return sub(L(w), scale(3, b(w)))


def phi(w):
    # phi'(w) = 2/(1+w) - 2w/(1+w^2) = 2(1-w)/((1+w)(1+w^2)) > 0 on (0,1): increasing,
    # so a root w* in (wa, wb) gives phi(wa) < phi(w*) < phi(wb).
    w = Fr(w)
    return sub(scale(2, log_iv(1 + w)), log_iv(1 + w * w))


wa, wb = Fr(3063, 100000), Fr(3066, 100000)
u, W, M = Fr(61, 2000), Fr(153, 5000), 2048
A, D, C = Fr(3488, 1000), Fr(591, 10000), Fr(169, 10)
bW3 = scale(3, b(W))
LU = L(u)

gaps = [
    ("G1  L-3b at w=3063/100000", F(wa)),
    ("G2  3b-L at w=3066/100000", scale(-1, F(wb))),
    ("G3  phi(3063/100000)-593/10000 (lower bound for phi(w*))", sub(phi(wa), iv(Fr(593, 10000)))),
    ("G4  596/10000-phi(3066/100000) (upper bound for phi(w*))", sub(iv(Fr(596, 10000)), phi(wb))),
    ("G5  D-1/17", iv(D - Fr(1, 17))),
    ("G6  phi(u)-D", sub(phi(u), iv(D))),
    ("G7  1-C*D", iv(1 - C * D)),
    ("G8  L(u)-A", sub(LU, iv(A))),
    ("G9  log(W/u)-3b(W)/M", sub(log_iv(W / u), scale(Fr(1, M), bW3))),
    ("G10 A-3b(W)(1+1/M)", sub(iv(A), scale(1 + Fr(1, M), bW3))),
    ("G11 log(2C)-[A+(u+u^2)(1+L(u)-A)]",
     sub(log_iv(2 * C), add(iv(A), scale(u + u * u, add(iv(1 - A), LU))))),
]


def fl(x):
    return x.numerator * SCALE // x.denominator


def ce(x):
    return -((-x.numerator * SCALE) // x.denominator)


ok, done = True, 0
# Sanity check of range reduction: log(3/2) + log(2/3) must enclose 0 tightly.
s = add(log_iv(Fr(3, 2)), log_iv(Fr(2, 3)))
sane = s[0] <= 0 <= s[1] and s[1] - s[0] < WIDTH and LOG2[1] - LOG2[0] < TAIL
print("CHECK log(3/2)+log(2/3) encloses 0, log 2 width < 1e-30:", "ok" if sane else "FAIL")
ok = ok and sane
for name, (lo, hi) in gaps:
    assert lo <= hi
    if not lo > 0:
        verdict = "FAIL: lower bound not strictly positive"
    elif not hi - lo < WIDTH:
        verdict = "FAIL: enclosure wider than 1e-25"
    else:
        verdict = "ok"
    ok = ok and verdict == "ok"
    done += 1
    print(f"{name}: margin in [{fl(lo)}, {ce(hi)}] x 1e-18  {verdict}")
print(f"Tests performed: {done} of 11 gaps, plus 1 sanity check.")
if not (ok and done == 11 == len(gaps)):
    raise SystemExit("FAIL")
print("PASS")
