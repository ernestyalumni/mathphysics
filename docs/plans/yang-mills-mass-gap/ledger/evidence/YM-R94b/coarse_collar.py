"""Exact finite checks for the collar and normalized-energy profile estimates."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod


def binom(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def profile(m, a, k):
    signed = sum((-1)**j * binom(a, j) * binom(m-a, k-j) for j in range(k+1))
    return Q(signed, comb(m, k))


def microcanonical():
    m, a = 12, 3
    totals = [[0, 0] for _ in range(m+1)]
    for signs in product((1, -1), repeat=m):
        row = totals[signs.count(-1)]
        row[0] += prod(signs[:a])
        row[1] += 1
    for k, (marked, count) in enumerate(totals):
        assert profile(m, a, k) == Q(marked, count)
        err = abs(profile(m, a, k) - (1-Q(2*a, m))**k)
        assert err <= Q(k*(k-1), m)
    assert profile(m, a, 0)-profile(m, a, 2) == Q(4*a*(m-a), m*(m-1))
    print(f"Exact sign enumeration: {2**m} configurations, {m+1} counts.")
    z = Q(9, 10)
    m, a = 16, 2
    defect = (1-z)/2

    def parity_mass(n, h):
        return sum(comb(n, k)*defect**k*(1-defect)**(n-k)
                   for k in range(n+1) if (-1)**k == h)

    def conditional(h):
        num = sum(comb(m, k)*defect**k*(1-defect)**(m-k)*profile(m, a, k)
                  for k in range(m+1) if (-1)**k == h)
        return num/parity_mass(m, h)

    def plus(t):
        return parity_mass(m, 1)*parity_mass(t-m, 1)/parity_mass(t, 1)

    def torus(t):
        p = plus(t)
        direct = sum(comb(t, k)*defect**k*(1-defect)**(t-k)*profile(t, a, k)
                     for k in range(0, t+1, 2))/parity_mass(t, 1)
        assert direct == p*conditional(1)+(1-p)*conditional(-1)
        assert direct == (z**a+z**(t-a))/(1+z**t)
        return direct

    for h in (1, -1):
        assert conditional(h) == (z**a+h*z**(m-a))/(1+h*z**m)
    diff = torus(25)-torus(36)
    assert diff == (plus(25)-plus(36))*(conditional(1)-conditional(-1))
    print(f"Two separated loops: native two-dimensional root z={z}; periods 5,6.")
    print(f"Window conditional gap {float(conditional(1)-conditional(-1)):.12f}; "
          f"torus difference {float(diff):.12f}; exact rational identities passed.")


def rank_one():
    configurations = tuple(product((1,-1), repeat=4))
    signal = Q(2, 3)
    def compute(prior):
        row = {}
        for v in configurations:
            mass = mark = 0
            for q in configurations:
                parity = prod(q)
                weight = (prior if parity == 1 else 1-prior)/8
                w = weight*prod((1+signal*x*y)/2 for x, y in zip(v, q))
                mass += w
                mark += w*parity
            assert 16*mass == 1+signal**4*(2*prior-1)*prod(v)
            assert 16*(mark-(2*prior-1)*mass) == signal**4*(1-(2*prior-1)**2)*prod(v)
            row[v] = (mass, mark/mass)
        return row
    for latent in (-1, 1):
        trial = sum(v*vp*(1+signal*v*latent)*(1+signal*vp*latent)/4
                    for v, vp in product((-1, 1), repeat=2))
        assert trial == signal**2
    print(f"Paired block redraws, either latent sign: overlap mean {signal**2}.")
    p, q = compute(Q(3,4)), compute(Q(1,4))
    cross = sum((p[v][0]-q[v][0])*q[v][1] for v in configurations)
    chi = sum((p[v][0]-q[v][0])**2/q[v][0] for v in configurations)
    var = sum(q[v][0]*(q[v][1]+Q(1,2))**2 for v in configurations)
    assert cross**2 == chi*var > 0
    print(f"Four-link parity experiment: chi-square bound is attained, "
          f"marginal contribution {cross}.")


def harmonics():
    # gamma=1. Independently compute the primary coefficients via Haar moments
    # and a positive Bessel series, bounding both truncations by rational tails.
    def haar(power):
        if power % 2:
            return Q(0)
        k = power//2
        return Q(comb(2*k, k), 4**k*(k+1))
    n = 24
    def moment(k):
        return sum(haar(j+k)/factorial(j) for j in range(n+1))
    tail = Q(2, factorial(n+1))
    z = moment(0)
    def bessel(d):
        return sum(Q(1, 2**(2*j+d)*factorial(j)*factorial(j+d))
                   for j in range(n+1))
    def bessel_tail(d):
        return Q(2, 2**(2*n+2+d)*factorial(n+1)*factorial(n+1+d))
    for d, numerator, error in ((2, moment(1), tail),
                                 (3, (4*moment(2)-z)/3, 5*tail/3)):
        a = ((numerator-error)/(z+tail), (numerator+error)/(z-tail))
        b = (bessel(d)/(bessel(1)+bessel_tail(1)),
             (bessel(d)+bessel_tail(d))/bessel(1))
        assert max(a[0], b[0]) <= min(a[1], b[1])
        assert max(a[1], b[1])-min(a[0], b[0]) < Q(1, 10**20)
        print(f"SU(2) gamma=1, d={d}: Haar and Bessel enclosures "
              f"agree within 1e-20 near {float(b[0]):.12f}.")
    # Two adjacent disk faces at b=1 with fixed outer holonomy +/-identity.
    # Direct density in the inner holonomy is exp(2*tau) or Haar.
    # Independently use SU(2) fusion, chi_2*chi_d = chi_(d-1)+chi_(d+1).
    weights = {d: d*bessel(d) for d in range(1, 17)}
    def two_face(h):
        den = sum(h**(d-1)*a*a for d, a in weights.items())
        num = sum(h**(d-1)*a*(weights.get(d-1, 0)+weights.get(d+1, 0))
                  for d, a in weights.items())/2
        return num/den
    def direct(k):
        return sum(Q(2**j, factorial(j))*haar(j+k) for j in range(40))
    assert two_face(-1) == 0
    assert abs(two_face(1)-direct(1)/direct(0)) < Q(1, 10**29)
    print(f"SU(2) two-face disk, fixed +/-identity boundary: "
          f"inner loop {float(two_face(1)):.12f} and exactly zero; "
          "direct truncated Haar moments agree with fusion within 1e-29.")
    x = Q(1,2)
    s, cutoff = 4, 12
    d = cutoff+1
    ratio = x*(d+1)/d**2
    tail_sum = Q(d*d, factorial(d))*x**(d-1)/(1-ratio)
    # e^(1/2)<2 follows from its series termwise geometric upper bound.
    truncation = s*tail_sum*(2*(1+x))**(s-1)
    assert truncation < Q(1, 10**8)
    print(f"SU(2) gamma<=1, four-link Fourier cut d<=12: "
          f"rigorous sup error below {float(truncation):.12g}.")


if __name__ == "__main__":
    harmonics()
    rank_one()
    microcanonical()
