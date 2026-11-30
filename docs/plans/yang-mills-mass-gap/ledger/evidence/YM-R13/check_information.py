"""Finite parity control. Use exact fractions for masses, marginals and purity."""
from fractions import Fraction
from itertools import product
from math import cosh, factorial, log, pi, prod, tanh


def parity_control(bits, eps):
    states = tuple(product((-1, 1), repeat=bits))
    count = len(states)
    z = 1 + eps**2
    joint = {(x, y): (1 + eps*prod(x)*prod(y))**2 / (count**2*z)
             for x in states for y in states}
    marg = Fraction(1, count)
    for x in states:
        assert sum(joint[x, y] for y in states) == marg
        for i in range(bits):
            assert sum(joint[x, y] for y in states if y[i]==1) == marg/2
    purity = (1 + eps**4)/z**2
    eig_fraction = 1/z
    assert eig_fraction**2 <= purity
    info = sum(p*log(p/marg**2) for p in joint.values())
    c = 2*eps/z
    closed = float(((1+c)*log(1+c) + (1-c)*log(1-c))/2)
    assert abs(info-closed) < 1e-12
    assert -log(purity) <= 2*info
    print(f'{bits} bits, epsilon={eps}: purity={purity}, mutual information={info:.9f} nats')


for m in (2,3,4):
    parity_control(m, Fraction(1, 2))

rho = 1/cosh(pi/2)
info = -log(1-rho**2)/2
cost = -log(tanh(pi/2))
assert abs(info-cost) < 1e-14 and cost > 1/80
print(f'Free oscillator, omega*t=pi: mutual information={info:.9f}, cost={cost:.9f}')

# A rational upper enclosure for the complete free-lattice oscillator product.
q = Fraction(5, 8)
assert sum(Fraction(3**k, factorial(k)) for k in range(9)) > 20
z = Fraction(1, 20**4)
shell_sum = 1 + 24*q*(1+q)/(1-q)**3 + 2*q/(1-q)
upper = 2*z*shell_sum/(1-z*z)
assert upper < Fraction(1, 160)
print(f'Massive Gaussian, mu=48, n>=24: cost = information <= {upper} < 1/160')
