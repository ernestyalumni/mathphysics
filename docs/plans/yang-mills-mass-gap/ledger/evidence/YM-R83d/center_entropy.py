"""Exact bounds on center and full cover costs of two-dimensional SU(2) tori."""
from fractions import Fraction as F
from itertools import product


Q = 10**24


def enclose(x):
    q = x * Q
    lo = q.numerator // q.denominator
    return lo, -((-q.numerator) // q.denominator)


def mul_grid(a, b):
    return a[0]*b[0]//Q, -((-a[1]*b[1])//Q)


def power(bound, exponent):
    assert 0 <= bound[0] <= bound[1]
    y = enclose(bound[0])[0], enclose(bound[1])[1]
    acc = Q, Q
    while exponent:
        if exponent % 2:
            acc = mul_grid(acc, y)
        y = mul_grid(y, y)
        exponent //= 2
    return F(acc[0], Q), F(acc[1], Q)


def log_bound(x):
    assert x >= 1
    t = (x-1)/(x+1)
    terms = 5
    s = 2*sum(t**(2*j+1)/(2*j+1) for j in range(terms))
    remainder = 2*t**(2*terms+1)/((2*terms+1)*(1-t*t))
    return s, s+remainder


def text(bound):
    scale = 10**12
    a, b = (v*scale for v in bound)
    lo = a.numerator // a.denominator
    hi = -((-b.numerator)//b.denominator)
    return f"[{lo//scale}.{lo%scale:012d},{hi//scale}.{hi%scale:012d}]"


def sector_and_full(first, tail, title):
    # first[d-1] contains the unnormalized physical weight of representation d.
    # A bound on the total omitted weight also bounds either parity tail.
    def sum_weights(part, square=False):
        lo = sum(x[0]**(2 if square else 1) for x in part)
        hi = sum(x[1]**(2 if square else 1) for x in part)
        return lo, hi+(tail**2 if square else tail)

    odd, even = sum_weights(first[::2]), sum_weights(first[1::2])
    all_weights, doubled = sum_weights(first), sum_weights(first, square=True)
    parity_squares = tuple(odd[i]**2+even[i]**2 for i in (0,1))
    def cost(den):
        lo = all_weights[0]**2/den[1]
        hi = all_weights[1]**2/den[0]
        return log_bound(lo)[0], log_bound(hi)[1]

    hc, full = cost(parity_squares), cost(doubled)
    print(title, "center", text(hc), "full", text(full), "budget", "1/45")
    assert hc[1] < F(1,45) < full[0]
    assert parity_squares[0] > doubled[1]
    return hc, full


def finite(length, period, beta):
    beta = F(beta)
    a = length*period
    # a_2=1-E[y]/beta where y has the tilted Gamma(3/2) law.
    norm_lo = 1-F(3,4)/beta
    mean_lo, mean_hi = F(3,2)-F(15,8)/beta, F(3,2)/norm_lo
    coeff = [(F(1), F(1)), (1-mean_hi/beta, 1-mean_lo/beta)]
    for d in (2,3,4):
        lo, hi = coeff[-2]
        curr_lo, curr_hi = coeff[-1]
        coeff.append((lo-2*d*curr_hi/beta, hi-2*d*curr_lo/beta))
    weights = [power(b, a) for b in coeff]
    g = weights[1][1]
    tail = g**len(weights)/(1-g)
    assert tail < F(1,10**9)
    sector_and_full(weights, tail, f"finite {length}x{period} beta={beta}")


def limit():
    z = F(43,192)
    weights = [(z**(d*d-1),)*2 for d in range(1,6)]
    # The first omitted d is six, and successive exponents increase by at least 13.
    tail = z**35/(1-z**13)
    sector_and_full(weights, tail, "limit A/beta=2log(192/43)")


GROUP = tuple(product(range(4),range(2)))
ONE = (0,0)


def mul(x, y):
    return (x[0]+(-1)**x[1]*y[0])%4, (x[1]+y[1])%2


def inv(x):
    return (-(-1)**x[1]*x[0])%4, x[1]


def trace(x):
    return int(x == ONE)-int(x == (2,0))


def direct_dihedral(q, area, twist):
    weights = {x:q**trace(x) for x in GROUP}
    norm = sum(weights.values())
    mass = {ONE:F(1)}
    moment = {ONE:F(0)}
    for _ in range(area):
        next_mass = {x:F(0) for x in GROUP}
        next_moment = {x:F(0) for x in GROUP}
        for x,a in mass.items():
            for y,w in weights.items():
                z = mul(x,y)
                next_mass[z] += a*w/norm
                next_moment[z] += (moment[x]+a*trace(y))*w/norm
        mass,moment = next_mass,next_moment
    z, score = F(0),F(0)
    for x,y in product(GROUP,repeat=2):
        comm = mul(mul(x,y),mul(inv(x),inv(y)))
        target = mul((2*twist,0),comm)
        z += mass[target]/len(GROUP)
        score += moment[target]/len(GROUP)
    return z,score/(area*z)


def dihedral(q, area):
    s, v = q+1/q, q-1/q
    den = s+6
    a,b = (s-2)/den,v/den
    da,db = 8*v/den**2,(4+6*s)/den**2
    def character(n, twist):
        sign = (-1)**twist
        z = 1+3*a**n+sign*b**n
        dlog = n*(3*a**(n-1)*da+sign*b**(n-1)*db)/z
        return z,dlog
    data = {}
    for n,t in ((area,0),(area,1),(2*area,0)):
        z,energy = direct_dihedral(q,n,t)
        z_char,dlog = character(n,t)
        assert z==z_char and dlog==n*(energy-v/den)
        data[n,t] = z,energy,dlog
    z,x,dlog = data[area,0]
    zt,xt,dlog_t = data[area,1]
    zd,xd,dlog_d = data[2*area,0]
    m = (z*z+zt*zt)/2
    assert z*z > m > zd
    k = zt*zt/(z*z+zt*zt)
    xc = (1-k)*x+k*xt
    middle = 2*((1-k)*dlog+k*dlog_t)
    assert 2*dlog-middle == 2*area*(x-xc)
    assert middle-dlog_d == 2*area*(xc-xd)
    print("dihedral order eight q",q,"A",area,
          "positive middle and both matched energy derivatives verified exactly")


if __name__ == "__main__":
    dihedral(F(2),2)
    dihedral(F(7),3)
    limit()
    finite(1024,512,175195)
