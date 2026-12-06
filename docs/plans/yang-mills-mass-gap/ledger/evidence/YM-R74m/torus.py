"""Exact 2x2 periodic Z2 slice with separately marked square bundles, w=2, u=1/2, v=2/3."""

from fractions import Fraction as F
from functools import lru_cache
from math import comb, gcd, isqrt, prod
import s3_routh as roots

D = 97  # width-two product of exact slice-Haar factors uses sqrt(97)
QZERO = (0, 0)
QONE = (1, 0)


def qmul(x, y):
    a, b = x
    c, d = y
    return a*c + D*b*d, a*d + b*c


def qsub(x, y):
    return x[0] - y[0], x[1] - y[1]


def qsign(x):
    a, b = x
    if not a:
        return (b > 0) - (b < 0)
    if not b or (a >= 0) == (b >= 0):
        return (a + b > 0) - (a + b < 0)
    return (1 if a > 0 else -1) * (1 if a*a > D*b*b else -1)


def qexact(x, y):
    den = y[0]**2 - D*y[1]**2
    u, v = qmul(x, (y[0], -y[1]))
    assert den and u % den == 0 and v % den == 0
    return u // den, v // den


def signed_routh(h):
    """Fraction-free Routh row entries are Hurwitz minors in Z[sqrt(97)]."""
    if not qsign(h[0]) or not qsign(h[-1]):
        raise roots.Degenerate("Cayley endpoint")
    desc = h[::-1]
    a, b = desc[::2], desc[1::2]
    signs = [qsign(a[0]), qsign(b[0])]
    divisor, previous_minor = QONE, QONE
    for j in range(2, len(desc)):
        if not signs[-1]:
            raise roots.Degenerate("Routh pivot")
        row = [qexact(qsub(qmul(b[0], a[i]), qmul(a[0], b[i] if i < len(b) else QZERO)), divisor)
               for i in range(1, len(a))]
        sign = qsign(row[0]) * qsign(b[0])
        if not sign:
            raise roots.Degenerate("Routh pivot")
        signs.append(sign)
        a, b = b, row
        divisor, previous_minor = previous_minor, a[0]
    return sum(x != y for x, y in zip(signs, signs[1:]))


def cayley(poly, r):
    degree = len(poly) - 1
    h = [0] * (degree + 1)
    for k, coeff in enumerate(poly):
        a = coeff * r.numerator**k * r.denominator**(degree-k)
        for i in range(k+1):
            b = a * (-1)**i * comb(k, i)
            for j in range(degree-k+1):
                h[i+j] += b * comb(degree-k, j)
    return h


def field_shift(pair, c):
    n = len(pair[0]) - 1
    def translated(p):
        return [sum(p[j]*comb(j,k)*c.numerator**(j-k)*c.denominator**(n-j+k)
                    for j in range(k,n+1)) for k in range(n+1)]
    return [translated(p) for p in pair]


def count(pair, r):
    a, b = pair
    if not any(b):
        return roots.disk(roots.primitive(a), r)
    c, d = cayley(a, r), cayley(b, r)
    # Positive rational content does not affect roots.
    common = 0
    for v in c+d:
        common = gcd(common, v)
    return signed_routh([(x//common, y//common) for x, y in zip(c,d)])


def radius_interval(p, lo, hi):
    assert count(p, lo) == 0 and count(p, hi) > 0
    for _ in range(10):
        mid = (lo + hi) / 2
        if count(p, mid):
            hi = mid
        else:
            lo = mid
    return lo, hi


def sign(x, mask):
    return 1 - 2 * (bin(x & mask).count("1") % 2)


def edge(x, y, a):
    return 1 << (2*(2*(x%2) + y%2) + a)


faces = [edge(i,j,0)^edge(i+1,j,1)^edge(i,j+1,0)^edge(i,j,1) for i in range(2) for j in range(2)]
loops = [edge(0,0,0)^edge(1,0,0), edge(0,0,1)^edge(0,1,1)]
boundary = [0] * 16
for subset in range(1,16):
    k = subset.bit_length() - 1
    boundary[subset] = boundary[subset ^ (1 << k)] ^ faces[k]


def signature(state):
    return sum((sign(state,mask)<0) << k for k,mask in enumerate(faces[:3] + loops))


reps = [next(x for x in range(256) if signature(x) == c) for c in range(32)]
assert sorted([signature(x) for x in range(256)]) == sorted(list(range(32))*8)
def pop(x):
    return bin(x).count("1")


def convol(a,b):
    p = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            p[i+j] += x*y
    return p


def weights():
    """The middle links are independent bridges; char mean is 4 x_e/5 if x_e=y_e, else zero."""
    scale_g = 3**8 * 5**8
    # g[k] represents sum of joint moments over all k-element face subsets.
    kernels = {}
    for x in reps[:8]:
        terms = [[] for _ in range(5)]
        for subset in range(16):
            k = pop(subset)
            initial = prod(3+2*sign(x, f) for i,f in enumerate(faces) if subset>>i & 1)
            sub = subset
            while True:
                b = boundary[sub]
                s, n = pop(sub), pop(b)
                weight = initial*2**s*3**(8-k-s)*4**n*5**(8-n)*sign(x,b)
                terms[k].append((b, weight))
                if not sub:
                    break
                sub = (sub - 1) & subset
        kernels[signature(x)%8] = [[sum(a for b,a in entries if not(b & dis)) for entries in terms]
                                    for dis in range(256)]
    # Marked electric factors and z^k (1-z)^(4-k), all integer-scaled.
    spectra = {}
    for n in range(9):
        q = [1]
        for _ in range(n):
            q = convol(q,[4,-1])
        for _ in range(8-n):
            q = convol(q,[4,1])
        spectra[n] = [convol(q, [0]*k + [comb(4-k,i)*(-1)**i for i in range(5-k)])
                      for k in range(5)]
    mats = [[[[0]*13 for _ in range(32)] for _ in range(32)] for _ in range(5)]
    for i,x in enumerate(reps):
        g = kernels[i%8]
        for y in range(256):
            dis = x ^ y
            j = signature(y)
            for k,(factor, spec) in enumerate(zip(g[dis], spectra[pop(dis)])):
                out = mats[k][i][j]
                for n,weight in enumerate(spec):
                    out[n] += factor*weight
    return mats, 256*4**8*scale_g


def encode(p, base):
    out = 0
    for coeff in reversed(p):
        out = out*base + coeff
    return out


def decode(x, base, degree):
    p = []
    for _ in range(degree+1):
        q = x % base
        if q > base//2:
            q -= base
        p.append(q)
        x = (x-q)//base
    assert x == 0
    return p


def ttrace(a,b):
    return sum(a[i][j]*b[j][i] for i in range(32) for j in range(32))


def mass(components, alpha, ad, scale):
    # Common multiplier ad^4 for (alpha/ad)^k. For the finite mean alpha/ad = 9 sqrt(97)/97.
    powers, prev = [], QONE
    for k in range(5):
        powers.append((prev[0]*ad**(4-k),prev[1]*ad**(4-k)))
        prev = qmul(prev, alpha)
    mats = [[[[sum(powers[k][s]*components[k][i][j][d] for k in range(5))
               for d in range(13)] for j in range(32)] for i in range(32)] for s in range(2)]
    bound = max(sum(map(abs,row)) for m in mats for a in m for row in a)
    # The weighted coefficient l1 norm with radical weight ceil(sqrt(D)) is submultiplicative.
    bound = (32 * (2+isqrt(D))*bound)**4
    base = 1 << (bound.bit_length()+2)
    a, b = [[[encode(poly,base) for poly in row] for row in mat] for mat in mats]
    a2 = roots.core.mm(a,a)
    b2 = [[0]*32 for _ in range(32)]
    if alpha[1]:
        bb = roots.core.mm(b,b)
        a2 = [[x+D*y for x,y in zip(row,rr)] for row,rr in zip(a2,bb)]
        b2 = roots.core.add(roots.core.mm(a,b),roots.core.mm(b,a))
    out = []
    for exponent, raw in [(2,(sum(a2[i][i] for i in range(32)),sum(b2[i][i] for i in range(32)))),
                          (4,(ttrace(a2,a2)+D*ttrace(b2,b2),2*ttrace(a2,b2)))]:
        polys = [decode(v,base,12*exponent) for v in raw]
        den = (ad**4*scale)**exponent
        assert (polys[0][0],polys[1][0]) == (den,0)
        out.append((polys,den))
    return out


def mod_gcd(a,b,prime):
    def trim(p):
        while p and not p[-1]:
            p.pop()
        return p
    a,b = trim(a[:]),trim(b[:])
    while b:
        fac = pow(b[-1], -1, prime)
        while len(a)>=len(b):
            x = a[-1]*fac %prime
            start = len(a)-len(b)
            for j,t in enumerate(b):
                a[start+j] = (a[start+j]-x*t)%prime
            trim(a)
        a,b=b,a
    return len(a)-1


def direct_fine_masses():
    # At one fine step electric links flip independently. Sum over raw target links
    # in each gauge orbit, with the starting slice's four ordinary plaquette factors.
    transfer = [[0]*32 for _ in range(32)]
    for i, x in enumerate(reps):
        initial = prod(3+2*sign(x,f) for f in faces)
        for y in range(256):
            transfer[i][signature(y)] += initial * 3**(8-pop(x^y))
    den = 3**4 * 4**8
    return [F(roots.core.tr(roots.core.compose([transfer]*n)),den**n) for n in (4,8)]


def raw_midpoint_check(components, scale, alpha, ad):
    factor = (F(alpha[0],ad), F(alpha[1],ad))
    for i,j,z in [(0,17,F(2,3)), (11,29,F(-1,3))]:
        x = reps[i]
        total = [F(0),F(0)]
        for y in range(256):
            if signature(y) != j:
                continue
            dis = pop(x^y)
            electric = (1-z/4)**dis*(1+z/4)**(8-dis)
            path_sum = [F(0),F(0)]
            path_mass = 0
            for h in range(256):
                jump = 3**(16-pop(x^h)-pop(h^y))
                path_mass += jump
                marked = QONE
                for face in faces:
                    weight = F((3+2*sign(x,face))*(3+2*sign(h,face)),9)
                    marked = qmul(marked,(1-z+z*factor[0]*weight,z*factor[1]*weight))
                for axis in range(2):
                    path_sum[axis] += jump*marked[axis]
            for axis in range(2):
                total[axis] += electric*path_sum[axis]/(256*path_mass)
        reduced = [F(0),F(0)]
        power = QONE
        for k in range(5):
            value = sum(c*z**n for n,c in enumerate(components[k][i][j]))/scale
            for axis in range(2):
                reduced[axis] += power[axis]*value
            power = qmul(power,factor)
        assert reduced == total


def main():
    # Search several small primes for a nondegenerate homomorphism of the quadratic field.
    primes = (101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199)
    components, scale = weights()
    direct = sum(prod(3+2*sign(x,f) for f in faces) for x in range(256))
    assert F(direct,256*3**4)==F(97,81)
    base_mass = direct_fine_masses()
    for name,ma,ad,slice_mass in [("single-face Haar",(1,0),1,F(1)),
                                  ("local RMS",(9,0),13,F(169,81)),
                                  ("full slice Haar",(0,9),97,F(97,81))]:
        pair = mass(components,ma,ad,scale)
        raw_midpoint_check(components,scale,ma,ad)
        print(name,"two signed-mark entries match direct native midpoint sums",flush=True)
        native = []
        for i,(p,den) in enumerate(pair):
            geom = ("short","double")[i]
            assert sum(p[1]) == 0
            native.append(F(sum(p[0]),den)*slice_mass**(4*(i+1)))
            shifted = field_shift(p,F(1,2))
            cnt = [count(p,r) for r in (F(1),F(2))]
            centered = [count(shifted,F(33,64)),count(shifted,F(3,4))]
            print(name,geom, "N(1),N(2)",*cnt,"N(1/2;33/64,3/4)",*centered,flush=True)
            lo, hi = radius_interval(p,F(1,4),F(1))
            cl, ch = radius_interval(shifted,F(33,64),F(3,4))
            print(name,geom,"nearest annulus",lo,hi,"center-half annulus",cl,ch,flush=True)
        assert native == base_mass
        ps, ds = pair[0]
        pd, dd = pair[1]
        assert all(2*ps[k][1]*dd == pd[k][1]*ds for k in (0,1))
        if name == "single-face Haar":
            s1, s2, d1, d2 = F(ps[0][1],ds),F(ps[0][2],ds),F(pd[0][1],dd),F(pd[0][2],dd)
            assert 2*(s2-s1**2/2)-(d2-d1**2/2) == F(32768,31640625)
        for prime in primes:
            for radical in range(prime):
                if (radical**2-D)%prime:
                    continue
                polys = [[(u+radical*v)%prime for u,v in zip(*p)] for p,_ in pair]
                if not all(q[-1] for q in polys):
                    continue
                if mod_gcd(*polys,prime) == 0:
                    print(name,"coprimality specialization",prime,radical,flush=True)
                    break
            else:
                continue
            break
        else:
            raise RuntimeError("no coprimality certificate")
    print("unscaled native masses",*base_mass)
    print("native purity",base_mass[1]/base_mass[0]**2)

if __name__ == "__main__":
    main()
