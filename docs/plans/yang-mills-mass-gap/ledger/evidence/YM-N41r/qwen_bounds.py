from fractions import Fraction
from math import factorial

def bounds(n, w, K):
    term = Fraction(1, 1)
    s = term
    for k in range(1, K + 1):
        term = term * w / (k * (n + k + 1))
        s += term
    r_next = w / ((K + 1) * (n + K + 2))
    u = s + term * r_next / (1 - r_next)
    return (s, u)

def alpha(n, x, K):
    w = x * x
    h_n_lo, h_n_hi = bounds(n, w, K)
    h_0_lo, h_0_hi = bounds(0, w, K)
    num = x ** n
    lo = num * h_n_lo / (factorial(n + 1) * h_0_hi)
    hi = num * h_n_hi / (factorial(n + 1) * h_0_lo)
    return (lo, hi)

def upper_sums():
    K = 4
    alpha2 = Fraction(9, 50)
    alpha3 = Fraction(1, 20)
    A = Fraction(0, 1)
    B = Fraction(0, 1)
    G = Fraction(0, 1)
    for n in range(2, 4):
        d = n + 1
        a = alpha2 if n == 2 else alpha3
        A += d * d * a * a * a * a
        B += d * a * a * a
        G += d * a
    G += 1
    G += 1
    n = 4
    d = n + 1
    a = Fraction(6, 5) ** n / factorial(n + 1)
    A += d * d * a * a * a * a / (1 - Fraction(2304, 1000000))
    B += d * a * a * a / (1 - Fraction(96, 10000))
    G += d * a / (1 - Fraction(24, 100))
    return (A, B, G)
