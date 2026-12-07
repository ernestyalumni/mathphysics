"""Exact rational evaluation of the axial-gauge SU(2) cylinder estimates."""
from fractions import Fraction as F
from itertools import product
from math import factorial


def atan_interval(x, terms):
    value = sum((-1)**j * x**(2*j+1)/(2*j+1) for j in range(terms))
    neighbor = value + (-1)**terms * x**(2*terms+1)/(2*terms+1)
    return min(value, neighbor), max(value, neighbor)


def enclose(x, typ):
    start, step = (0, 1) if typ == "exp" else ((1, 2) if typ == "sinh" else (0, 2))
    n = start + 16*step
    lo = sum(x**j/factorial(j) for j in range(start, n+1, step))
    next_term = x**(n+step)/factorial(n+step)
    ratio = x**step * factorial(n+step)/factorial(n+2*step)
    return lo, lo + next_term/(1-ratio)


def decimals(x, scale=10**9):
    n = (x.numerator * scale)//x.denominator
    return float(F(n,scale)), float(F(n+1,scale))


def mad_bound():
    # Machin's identity and the alternating remainder.
    al, au = atan_interval(F(1,5), 18)
    bl, bu = atan_interval(F(1,239), 7)
    pl, pu = 16*al-4*bu, 16*au-4*bl
    lo, hi = 4/(3*pu), 4/(3*pl)
    r, d = F(51,50), F(33,20)
    sr = enclose(r, "sinh")[1]/r
    first = F(2,5)*lo - d/8
    assert first < 0
    sign_margin = lo-d/4 + r*r*first/6 - d*F(5,64)*(sr-1-r*r/6)
    cos = enclose(r,"cosh")[1]
    rise = hi * (F(3,40) + F(8,35)*(cos-1-r*r/2)/(r*r))
    ex = enclose(r*r/4,"exp")[1]
    peak = 2*ex/pl
    recenter = (d-peak)/(16*ex)
    assert sign_margin > 0 and recenter > rise
    assert 6*(3*pu/56) < r
    print("r=51/50 sign-test margin lower", decimals(sign_margin)[0])
    print("raw-rise upper", decimals(rise)[1], "recenter lower", decimals(recenter)[0])
    print("3*pi/56 enclosed in", decimals(3*pl/56)[0], decimals(3*pu/56)[1])
    def center_tv_bounds(beta):
        # EY^(2j) and E|Y|^(2j+1) from the spherical-coordinate recurrence.
        even = F(1)
        odd_lo, odd_hi = lo, hi
        num_lo = num_hi = den = F(0)
        for j in range(11):
            den += beta**(2*j)*even/factorial(2*j)
            num_lo += beta**(2*j+1)*odd_lo/factorial(2*j+1)
            num_hi += beta**(2*j+1)*odd_hi/factorial(2*j+1)
            even *= F(2*j+1,2*j+4)
            odd_lo *= F(2*j+2,2*j+5)
            odd_hi *= F(2*j+2,2*j+5)
        tail = beta**22/factorial(22)/(1-beta/23)
        return num_lo/(den+tail),(num_hi+tail)/den
    left,right=F(1685785270,10**10),F(1685785271,10**10)
    assert 14*center_tv_bounds(left)[1] < 1 < 14*center_tv_bounds(right)[0]
    print("axial 14-neighbor lower obstruction threshold in (0.1685785270,0.1685785271)")
    c = F(3533, 10**6)
    assert recenter - rise > c
    # The refined row bound is increasing throughout the verified field range.
    assert lo - c * (r / 6)**2 > 0
    def row(beta, mu):
        return 14 * (beta * mu - c * beta**3 / 3)
    left, right = F(16830,100000), F(16834,100000)
    for _ in range(35):
        mid = (left+right)/2
        if row(mid,hi) < 1:
            left = mid
        elif row(mid,lo) > 1:
            right = mid
        else:
            break
    assert row(left,hi) < 1 < row(right,lo) and 6*right < r
    print("segment-refined sufficient threshold in", decimals(left)[0], decimals(right)[1])
    # m(r)/r is a decreasing weighted average of 1/[2(j+2)].
    x = r*r/4
    weights = [x**j/(factorial(j)*factorial(j+1)) for j in range(12)]
    tail = weights[-1]*x/(12*13)/(1-x/(13*14))
    upper_var = (sum(w/F(2*(j+2)) for j,w in enumerate(weights))+tail/4)/sum(weights)
    assert upper_var < F(4898,10000)**2
    print("global directional MAD upper 0.4898; outer-region variance upper", decimals(upper_var)[1])
    return hi


def threshold(beta, theta):
    def bound(m):
        return 2304*beta*m**4 / theta**((m-1)//2)
    for m in range(4,6000):
        if (F(m+2,m)**4<theta and max(bound(m),bound(m+1))<F(1,45)):
            return m, max(bound(m),bound(m+1))
    raise ValueError("threshold out of search range")


def temporal_root(beta, mad):
    # A rational feasible time tilt certified with an upper bound on k.
    assert 0 < beta and 6*beta <= F(51,50)
    k = beta*mad
    if 14*k>=1:
        return None
    lower, upper = F(1), 1/k
    for _ in range(65):
        mid=(lower+upper)/2
        if k*(12+mid+1/mid)<=1:
            lower=mid
        else:
            upper=mid
    # Round down for an immediately reusable lower bound on theta.
    theta = F((lower*10**6).__floor__(),10**6)
    m, maximum=threshold(beta,theta)
    print(f"beta={beta} theta={float(theta):.6f} ratio upper {decimals(1/theta)[1]:.9f}",
          f"all m >= {m}, physical H_m upper {decimals(maximum)[1]:.9f}")
    return theta


def neighbors(extents):
    # Independently construct the 3 spatial plaquettes and 3 temporal rotor pairs
    # at every point of the axial-gauge lattice, then invert the incidence list.
    root=(0,0,0,0)
    target=(root,0)
    adjacent=[]
    def advance(x,axis):
        y=list(x); y[axis]=(y[axis]+1)%extents[axis]; return tuple(y)
    for x in product(*(range(k) for k in extents)):
        for i in range(3):
            terms=[((x,i),(advance(x,3),i))]
            for j in range(i+1,3):
                terms.append(((x,i),(advance(x,i),j),(advance(x,j),i),(x,j)))
            for term in terms:
                if target in term:
                    adjacent.extend(link for link in term if link!=target)
    assert len(set(adjacent))==len(adjacent)==14
    displacements=[(x[3]+extents[3]//2)%extents[3]-extents[3]//2 for x,_ in adjacent]
    assert [displacements.count(d) for d in (-1,0,1)]==[1,12,1]
    print("incidence",extents, "time offsets (-1,0,1): (1,12,1)")


if __name__=="__main__":
    haar=mad_bound()
    for shape in ((4,4,4,8),(4,5,6,9)):
        neighbors(shape)
    for beta in (F(1,10),F(13,100),F(7,50),F(4,25),F(1,6),F(21,125)):
        temporal_root(beta,haar)
