"""Closed geometrical R525 kernel and independent pole coefficients."""

from fractions import Fraction as Q
from math import factorial, prod

from fixtures import ETA, R, ZG, anchor_lower, anchor_weight, x_of, z_of


def geometric(ratio, count):
    return Q(count) if ratio == 1 else (1-ratio**count)/(1-ratio)


def closed_folded(measure, period, shift, window, step, damping):
    full = forward_tail = backward = Q(0)
    folded = Q(0)
    for x, mass in measure:
        multiplier = step*mass*(1-x**shift)
        full += multiplier/(1-damping*x)
        forward_tail += multiplier*(damping*x)**window/(1-damping*x)
        backward += multiplier*x**(period-shift)*geometric(damping/x, window)
        folded += multiplier*(geometric(damping*x, window)-x**(period-shift)*geometric(damping/x, window))
    return folded, full, forward_tail, backward


def t_value(order, value):
    if order < 1:
        raise ValueError("filter order must be positive")
    old, new = Q(1), value
    for _ in range(1, order):
        old, new = new, 2*value*new-old
    return new


def coefficients_and_ideal(n, times, atoms):
    d = 2*n
    scale = (1+ETA)**d/t_value(n, 2*R/ZG-1)**2
    leading = 2**(n-1)*(2/ZG)**n
    coefficients = [scale*leading**2/prod(times[1:])]
    for i, t in enumerate(times[1:], 1):
        # Denominator product for the equally spaced registered nodes.
        denominator = (-1)**(d-i)*factorial(i-1)*factorial(d-i)
        pole_scale = Q((d+i-2)**(d-1), denominator)
        coefficients.append(scale*t_value(n, -2/(ZG*t)-1)**2 * pole_scale)

    transforms = []
    for t in times:
        reading = Q(0)
        for z, mass in atoms:
            x = x_of(z)
            if z_of(x) != z:
                raise ArithmeticError("anchor inverse identity failed")
            reading += mass*anchor_weight(x)/(1+t*z)
        transforms.append(reading)
    return coefficients, sum(c*y for c, y in zip(coefficients, transforms))/anchor_lower(), scale
