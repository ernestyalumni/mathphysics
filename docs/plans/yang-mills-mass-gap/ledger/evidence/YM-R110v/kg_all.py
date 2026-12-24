"""YM-R110v. (1) kappa_G(3l; 6l, l, l) <= .0195 for every l >= 2.
Lemma 5 of the note: for fixed x_j = l p_j the product l*omega does not decrease with l. So for l >= 4
  kappa_G(l) <= kappa_G(4) + sum over modes with max|x_j| >= 4 pi of 2 log((1+q)/(1-q)), q = exp(-3 l omega),
and for those omega >= 2 asinh(sqrt 3)/(pi sqrt 3) |p| = .4840 |p|. Side values l = 2, 3, 4 are evaluated.
(2) Illustration of Theorem 1: the scalar of one block step is of the type log det(-Laplacian + m^2) with m near 1 in
units of the step, c = -(1/2) log det. Then 2 c_B - c_D = sum log coth(3 n omega/2) for B = (3n,6n;n,n), which falls
exponentially in n, although c_B and c_D grow like the volume."""
import math, itertools
ANTI = ((0, 1), (1, 0), (1, 1))
def omegas(L2, l, m2=0.0):
    for a3, a4 in ANTI:
        for i, j, k in itertools.product(range(L2), range(l), range(l)):
            c = 4 + m2 / 2 - math.cos(2 * math.pi * i / L2) - math.cos(2 * math.pi * (j + a3 / 2) / l) - math.cos(2 * math.pi * (k + a4 / 2) / l)
            yield math.acosh(c)
def cost(n, L2, l, pol=2, m2=0.0):
    # -log tanh(x) = log1p(2 q/(1 - q)), q = exp(-2x)
    return pol * sum(math.log1p(2 / math.expm1(n * w)) for w in omegas(L2, l, m2))
for l in (2, 3, 4): print("l", l, "kappa_G(3l;6l,l,l) = %.6f" % cost(3 * l, 6 * l, l))
c0 = 2 * math.asinh(math.sqrt(3)) / (math.pi * math.sqrt(3)); tail = 0.0; R = 26
for a3, a4 in ANTI:
    x2 = [math.pi * k / 3 for k in range(-3 * R, 3 * R + 1)]
    x3 = [2 * math.pi * (k + a3 / 2) for k in range(-R // 2, R // 2 + 1)]
    x4 = [2 * math.pi * (k + a4 / 2) for k in range(-R // 2, R // 2 + 1)]
    for a, b, c in itertools.product(x2, x3, x4):
        if max(abs(a), abs(b), abs(c)) >= 4 * math.pi - 1e-9:
            tail += 2 * math.log1p(2 / math.expm1(3 * c0 * math.sqrt(a * a + b * b + c * c)))
print("c0 = %.4f, modes with max|x_j| >= 4 pi add at most %.2e (cut at |x_j| near %d pi)" % (c0, tail, R))
for n in (2, 4, 6, 8, 10, 12): print("n", n, "one step, m = 1: 2 c_B - c_D = %.3e" % cost(3 * n, 6 * n, n, pol=1, m2=1.0))
