"""Registered exact fixtures and outward bounds for R528."""

from fractions import Fraction as Q
from functools import lru_cache
from math import factorial

ATOMS = (Q(1, 4), Q(1, 2), Q(3, 4), Q(15, 16), Q(1, 65536), Q(65535, 65536))
DAMPING = (Q(1, 4), Q(1, 2), Q(3, 4), Q(15, 16))
MODES = (
    (8, 1, 1, Q(1)),
    (8, 2, 3, Q(1)),
    (10, 2, 4, Q(1, 8)),
    (24, 5, 9, Q(1, 4)),
    (64, 3, 30, Q(1, 8)),
)
FOLDED = tuple((f"atom{i}", ((atom, Q(1)),)) for i, atom in enumerate(ATOMS))
FOLDED += (("mixed", tuple((atom, Q(i, 21)) for i, atom in enumerate(ATOMS, 1))),)

DEGREES = (2, 4, 8, 16)
ANCHOR = Q(3, 4)
ZG, R, S = Q(1, 2), Q(3, 4), Q(4, 5)
ETA = Q(1, 8)
SHELL_BASE = ((Q(1, 8), Q(1, 3)), (Q(1, 3), Q(1, 6)), (Q(1, 2), Q(1, 2)))
SHELL_ATOM = (Q(31, 40), Q(1, 2**20))
HIGH_ATOM = (Q(1, 2**40), Q(1, 2**40))
SHELL_MEASURES = (
    ("gapped", SHELL_BASE),
    ("leaked", (*SHELL_BASE, SHELL_ATOM)),
    ("high", (*SHELL_BASE, HIGH_ATOM)),
)
SHELL_WINDOWS = (12, 44)
SHELL_PERIOD, SHELL_SHIFT, SHELL_TIME = 96, 2, Q(1, 8)


def outward(value, upper):
    scale = 2**160
    product = value*scale
    return Q(product.__ceil__() if upper else product.__floor__(), scale)


@lru_cache(maxsize=None)
def minus_log_bounds(x):
    y = (1-x)/(1+x)
    if not 0 < y < 1:
        raise ValueError("damping must lie in (0,1)")
    partial = 2*sum(y**(2*k+1)/(2*k+1) for k in range(80))
    tail = 2*y**161/(161*(1-y*y))
    return partial, partial+tail


def e_bounds():
    cutoff = 64
    partial = sum(Q(1, factorial(k)) for k in range(cutoff+1))
    return partial, partial + Q(1, factorial(cutoff+1))/(1-Q(1, cutoff+2))


@lru_cache(maxsize=None)
def unit_error_components(period, shift, window, step, damping):
    remain = period-shift-window
    if not (1 <= shift < period and 1 <= window <= remain):
        raise ValueError("window exceeds half the folded interval")
    log_lo, log_hi = minus_log_bounds(damping)
    e_lo, e_hi = e_bounds()
    lower = step*(1+1/log_hi)
    upper = step*(1+1/log_lo)
    return (
        (outward(lower*damping**window, False), outward(upper*damping**window, True)),
        (outward(lower*shift/(e_hi*remain), False), outward(upper*shift/(e_lo*remain), True)),
    )


def x_of(z):
    return z/(1-ANCHOR+ANCHOR*z)


def z_of(x):
    return (1-ANCHOR)*x/(1-ANCHOR*x)


def anchor_weight(x):
    return SHELL_TIME*(1-x**SHELL_SHIFT)/(1-ANCHOR*x)


def anchor_lower():
    return SHELL_TIME*(1-x_of(S)**SHELL_SHIFT)/(1-ANCHOR*x_of(R))


def nodes(n):
    d = 2*n
    return (Q(0), *(Q(d+i-2, 16*(d-1)) for i in range(1, d+1)))


def damping_from_node(t):
    return ANCHOR-(1-ANCHOR)*t


def encode(value):
    return f"{value.numerator:x}/{value.denominator:x}" if isinstance(value, Q) else value
