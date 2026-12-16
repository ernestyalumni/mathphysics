"""Direct R528 time samples, polynomial integral and Taylor interpolation."""

from fractions import Fraction as Q
from math import prod

from fixtures import (
    ETA, R, ZG, anchor_lower, anchor_weight, x_of, z_of,
)


def direct_folded(measure, period, shift, window, step, damping):
    constant = Q(17, 19)
    def sampled_time(j):
        return constant + sum(mass*(x**j+x**(period-j)) for x, mass in measure)
    marked = step*sum(damping**j*(sampled_time(j)-sampled_time(j+shift)) for j in range(window))
    forward = step*sum(damping**j * sum(mass*x**j*(1-x**shift) for x, mass in measure)
                       for j in range(window))
    backward = step*sum(damping**j * sum(mass*x**(period-j-shift)*(1-x**shift)
                                         for x, mass in measure)
                        for j in range(window))
    if marked != forward-backward:
        raise ArithmeticError("constant cancellation failed")
    infinite = step*sum(mass*(1-x**shift)/(1-damping*x) for x, mass in measure)
    return marked, infinite, infinite-forward, backward


def polynomial_product(first, second):
    out = [Q(0)] * (len(first)+len(second)-1)
    for i, a in enumerate(first):
        for j, b in enumerate(second):
            out[i+j] += a*b
    return out


def chebyshev_polynomial(order):
    older, previous = [Q(1)], [Q(-1), 2/ZG]
    for _ in range(1, order):
        updated = polynomial_product([Q(-2), 4/ZG], previous)
        for i, value in enumerate(older):
            updated[i] -= value
        older, previous = previous, updated
    return previous


def evaluate(polynomial, z):
    value = Q(0)
    for a in reversed(polynomial):
        value = z*value+a
    return value


def coefficients_and_ideal(n, times, atoms):
    base = chebyshev_polynomial(n)
    scale = (1+ETA)**(2*n)/evaluate(base, R)**2
    numerator = [scale*value for value in polynomial_product(base, base)]
    factors = [(Q(1), node) for node in times[1:]]
    denominator = [Q(1)]
    for factor in factors:
        denominator = polynomial_product(denominator, factor)

    # Taylor expansion of p/Q through degree d. For k>=1 its kth
    # coefficient is sum_i c_i (-t_i)^k over nonanchor nodes.
    taylor = []
    for k, value in enumerate(numerator):
        taylor.append(value-sum(denominator[j]*taylor[k-j] for j in range(1, k+1)))
    residues = []
    for i, node in enumerate(times[1:]):
        lagrange = [Q(1)]
        for j, other in enumerate(times[1:]):
            if i != j:
                lagrange = polynomial_product(lagrange, (other/(other-node), 1/(other-node)))
        residues.append(sum(a*b for a, b in zip(lagrange, taylor[1:]))/(-node))
    coefficients = [taylor[0]-sum(residues), *residues]

    direct = Q(0)
    for z, mass in atoms:
        x = x_of(z)
        if z_of(x) != z:
            raise ArithmeticError("anchor inverse identity failed")
        filter_value = evaluate(numerator, z)/evaluate(denominator, z)
        direct += filter_value*mass*anchor_weight(x)
    return coefficients, direct/anchor_lower(), scale
