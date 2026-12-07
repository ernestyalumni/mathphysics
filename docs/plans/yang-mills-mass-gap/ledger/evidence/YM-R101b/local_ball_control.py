"""Exact two-mode conditioning for the centered elementary electric SU(2) plaquette."""
from fractions import Fraction as Q

a, b = Q(1, 8), Q(7, 48)
def gram(x):
    return a+b, a*x+b*x**2, a*x**2+b*x**4

for j in (1, 3, 6, 10, 14, 20):
    x = Q(2**j, 2**j + 1)
    g00, g01, g11 = gram(x)
    det = g00*g11-g01**2
    assert det == a*b*x**2*(1-x)**2 and det > 0
    # lambda_max >= trace/2, hence kappa >= trace^2/(4 det).
    lower = (g00+g11)**2/(4*det)
    assert lower > (a+b)**2/(4*a*b*(1-x)**2)
    print(f"j={j:2d}  x={x!s:>15}  determinant={float(det):.8e}  condition lower={lower.numerator//lower.denominator}")

print("Finite distinct times resolve both modes; conditioning diverges as the time window shrinks.")
