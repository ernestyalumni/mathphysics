"""Rational enclosures for a periodic cubic SU(2) spectral-tail bound."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial


def exp_upper(x, order=22):
    assert x >= 0 and x < order + 2
    partial = sum(x**j / factorial(j) for j in range(order+1))
    first = x**(order+1) / factorial(order+1)
    return partial + first / (1 - x/(order+2))


def nonbacktracking_counts(L, cutoff):
    """Per-site walks with the closure turn included."""
    dirs = [(s*(i == 0), s*(i == 1), s*(i == 2))
            for i in range(3) for s in (1, -1)]
    states = {(1, 0, 0, 0): 1}
    counts = []
    for step in range(1, cutoff+1):
        counts.append(6*sum(count for (x, y, z, last), count in states.items()
                            if (x, y, z) == (0, 0, 0) and last != 1))
        if step == cutoff:
            break
        next_states = defaultdict(int)
        for (x, y, z, last), count in states.items():
            for e, (dx, dy, dz) in enumerate(dirs):
                if e != (last ^ 1):
                    next_states[((x+dx) % L, (y+dy) % L,
                                 (z+dz) % L, e)] += count
        states = next_states
    return counts


def count_by_tails(L, cutoff):
    """Independent closed-walk count by removing immediate reversal and cyclic tails."""
    returns_1d = [sum(comb(n,k) for k in range(n+1) if (n-2*k) % L == 0)
                  for n in range(cutoff+1)]
    returns = [sum(comb(n,i)*comb(n-i,j)*returns_1d[i]*returns_1d[j]
                   * returns_1d[n-i-j] for i in range(n+1) for j in range(n-i+1))
               for n in range(cutoff+1)]
    polynomials = [[1], [0,1]]
    cyclic = [0]
    for n in range(1,cutoff+1):
        if n >= 2:
            poly = [0] + polynomials[-1]
            for j, coeff in enumerate(polynomials[-2]):
                poly[j] -= (6 if n == 2 else 5)*coeff
            polynomials.append(poly)
        ordinary = sum(c*returns[j] for j,c in enumerate(polynomials[n]))
        tails = sum(4*5**(k-1)*cyclic[n-2*k] for k in range(1,(n+1)//2))
        cyclic.append(ordinary - tails)
    return cyclic[1:]


def cubic(beta, z, L, counts):
    t = beta/4
    A = t/(1-t)
    B = (1+t)/(1-t)**3 - 1
    assert A*(1+B)**2 <= z*(1-z)**4 and 5*z < 1
    cutoff = len(counts)
    cycles = sum(F(count, 2*k)*z**k for k, count in enumerate(counts, 1))
    cycles += 3*5**cutoff*z**(cutoff+1)/((cutoff+1)*(1-5*z))
    connected = L**3*(B/A)*cycles
    remainder = exp_upper(connected) - 1
    print('cubic beta', beta, 'z', z, 'connected', float(connected),
          'u1 upper', float(remainder))
    return remainder


def one_cell():
    def catalan(k):
        return comb(2*k, k)//(k+1)
    cutoff = 16
    den = sum(F(catalan(k), factorial(k)) for k in range(cutoff+1))
    num = sum(F(catalan(k+1), 4*factorial(k)) for k in range(cutoff+1))
    num += F(4**(cutoff+1), factorial(cutoff+1))/(1-F(4,cutoff+2))
    assert num/den < F(7,12)
    assert exp_upper(F(9,4)) < 10
    assert exp_upper(F(3)) < 21
    q1, q2 = F(11,16), F(5,8)
    u18 = 3*q1**18 + 20*q2**17
    assert F(49,50)*(1+u18) < 1
    print('one cell beta 1 radial expectation upper', float(num/den),
          'u18 upper', float(u18))
    e2 = exp_upper(F(2))
    # e^(-2) <= 1/sum_{j=0}^8 2^j/j!
    em2 = 1/sum(F(2**j, factorial(j)) for j in range(9))
    C = ((e2+em2)/2)**3
    q = F(193,200)
    assert (C-1)/(C+1) < q
    e4 = exp_upper(F(4))
    assert (e4-1)/(e4+1) < q
    W = exp_upper(F(6),30)-1
    assert W < 403
    u288 = W*q**287
    assert F(49,50)*(1+u288) < 1
    print('one cell beta 2 u1 upper', float(W), 'u288 upper', float(u288))
    assert (F(50,49)**4 - 1)**2 < F(71,10000)


def main():
    L = 10
    counts = nonbacktracking_counts(L, 12)
    assert counts == count_by_tails(L, 12)
    # A length <=12 lift cannot wind in the 29-cube. Differences count the
    # 10-cube returns with nonzero winding, independently via the tail recursion.
    unwrapped = count_by_tails(29, 12)
    winding = [counts[k]-unwrapped[k] for k in (9,11)]
    assert winding == [6,1296]
    print('nonzero winding returns per site at lengths 10 and 12', winding)
    assert counts[:6] == [0,0,0,24,0,264]
    print('closed nonbacktracking returns per site for lengths 1..12', counts)
    a = cubic(F(13,100), F(55,1000), L, counts)
    assert a < F(1,8)
    kappa = F(997,1000)
    assert kappa*(1+a**3) < 1
    assert (kappa**(-4)-1)**5 < F(1,90)**4
    print('beta 0.13 period-4 certificate margin', float(1-kappa*(1+a**3)))
    b = cubic(F(3,20), F(71,1000), L, counts)
    assert b < F(2,5)
    assert F(2,5)**5 < F(1,90)
    print('beta 0.15 u5 upper', float(b**5))
    one_cell()
    print('PASS')


if __name__ == '__main__':
    main()
