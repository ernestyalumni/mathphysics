#!/usr/bin/env python3
"""YM-R12: center flips and translations on gauge-invariant functions, checked on random SU(2) configurations.

Claim of the Setting: the flip gamma_i^(c) (sign change of the links in direction i that leave the hyperplane
x_i = c) does not commute with a translation as a map of configurations, but on gauge-invariant functions it does,
because gamma_i^(c) gamma_i^(c') is a gauge transformation by a center-valued function. Gauge-invariant functions
are tested through traces of holonomies of random closed lattice paths (with and without winding) and through
products of two such traces. A function that is not gauge invariant (the trace of an open path) is the control.
Standard library only.
"""
import itertools
import math
import random

DIMS = (4, 4, 2)
rng = random.Random(20261129)


def mul(a, b):
    return (a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3], a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
            a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1], a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0])


def conj(a):
    return (a[0], -a[1], -a[2], -a[3])


def haar():
    v = [rng.gauss(0, 1) for _ in range(4)]
    r = math.sqrt(sum(x * x for x in v))
    return tuple(x / r for x in v)


SITES = list(itertools.product(*(range(d) for d in DIMS)))


def shift(x, j, s=1):
    return tuple((x[k] + (s if k == j else 0)) % DIMS[k] for k in range(3))


def flip(U, i, c):
    return {(x, j): (tuple(-v for v in u) if j == i and x[i] == c else u) for (x, j), u in U.items()}


def translate(U, a):
    return {(x, j): U[(tuple((x[k] + a[k]) % DIMS[k] for k in range(3)), j)] for (x, j) in U}


def gauge(U, omega):
    return {(x, j): mul(mul(omega[x], u), conj(omega[shift(x, j)])) for (x, j), u in U.items()}


def holonomy_trace(U, start, steps):
    h, x = (1.0, 0.0, 0.0, 0.0), start
    for j, s in steps:
        if s > 0:
            h, x = mul(h, U[(x, j)]), shift(x, j)
        else:
            x = shift(x, j, -1)
            h = mul(h, conj(U[(x, j)]))
    return 2 * h[0], x


def closed_path():
    """A random walk, then a return along the axes; an optional extra winding makes some loops noncontractible."""
    start = rng.choice(SITES)
    steps = [(rng.randrange(3), rng.choice((1, -1))) for _ in range(rng.randrange(2, 9))]
    disp = [0, 0, 0]
    for j, s in steps:
        disp[j] += s
    for j in range(3):
        back = -disp[j] % DIMS[j]
        steps += [(j, 1)] * back
        if rng.random() < 0.4:
            steps += [(j, 1)] * DIMS[j]
    return start, steps


U = {(x, j): haar() for x in SITES for j in range(3)}
loops = [closed_path() for _ in range(200)]
functions = [lambda V, p=p: holonomy_trace(V, *p)[0] for p in loops]
functions += [lambda V, p=p, q=q: holonomy_trace(V, *p)[0] * holonomy_trace(V, *q)[0] for p, q in zip(loops[::2], loops[1::2])]
for start, steps in loops:
    assert holonomy_trace(U, start, steps)[1] == start

omega = {x: haar() for x in SITES}
worst = max(abs(f(U) - f(gauge(U, omega))) for f in functions)
print(f"{len(functions)} test functions; gauge invariance under a random gauge transformation: max deviation {worst:.2e}")

worst_c = worst_comm = 0.0
moved = 0
for i in range(3):
    for c, c2 in itertools.combinations(range(DIMS[i]), 2):
        A, B = flip(U, i, c), flip(U, i, c2)
        worst_c = max(worst_c, max(abs(f(A) - f(B)) for f in functions))
    for a in SITES:
        if a[i] == 0:
            continue
        A, B = translate(flip(U, i, 0), a), flip(translate(U, a), i, 0)
        moved += A != B
        worst_comm = max(worst_comm, max(abs(f(A) - f(B)) for f in functions))
print(f"flip at hyperplane c against c': max deviation over all i, c, c' and functions {worst_c:.2e}")
print(f"translation then flip against flip then translation: the configurations differ in {moved} of {moved} cases; "
      f"max deviation of the gauge-invariant functions {worst_comm:.2e}")
odd = sum(1 for f in functions[:200] if abs(f(flip(U, 0, 0)) + f(U)) < 1e-12 and abs(f(U)) > 1e-9)
print(f"loops whose trace changes sign under the flip in direction 0 (odd winding): {odd} of 200, so the flip is not the identity")
open_path = (SITES[0], [(0, 1), (1, 1), (0, 1)])
control = lambda V: holonomy_trace(V, *open_path)[0]
a = (1, 0, 0)
print(f"control, trace of an open path (not gauge invariant): |f(tau gamma U) - f(gamma tau U)| = "
      f"{abs(control(translate(flip(U, 0, 0), a)) - control(flip(translate(U, a), 0, 0))):.3f}")
assert worst < 1e-12 and worst_c < 1e-12 and worst_comm < 1e-12 and odd > 0
print("PASS")
