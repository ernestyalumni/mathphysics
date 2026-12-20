"""Directed positive bounds for the complete Wilson kernel on the open corner."""
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, prod

CAP = 5
UNIT = 10**14
BETA = (F(0),F(1,10),F(1,2),F(1),F(3,2),F(2),F(11949,5000))
STRIDES = (1,2,4,8,16,32,64,128,256)
EDGES = ((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
INCIDENCE = [[i for i,e in enumerate(EDGES) if v in e] for v in range(4)]

def coefficients():
    # Any three edges spanning all four vertices are a spanning tree on K4.
    trees = [k for k in combinations(range(6),3)
             if len(set().union(*(EDGES[i] for i in k)))==4]
    assert len(trees)==16
    result = []
    for labels in product(range(CAP+1),repeat=6):
        if not any(labels):
            continue
        if any(sum(labels[i] for i in row)%2 or
               2*max(labels[i] for i in row)>sum(labels[i] for i in row)
               for row in INCIDENCE):
            continue
        dims = [1+n for n in labels]
        bound = min(prod(dims),min(prod(dims[i] for i in range(6)
                                        if i not in tree)**2 for tree in trees))
        result.append((labels,bound))
    return result

def scaled_bessel(n,x):
    # I_(n+1)(2x)/x where beta=2x, with its continuous value at x=0.
    term = x**n / factorial(n+1)
    total = term
    for k in range(1,17):
        term *= x*x / (k*(k+n+1))
        total += term
    next_term = term*x*x/(17*(18+n))
    ratio = x*x/(18*(19+n))
    return total,total+next_term/(1-ratio)

def ceiling(x):
    return -(-x.numerator//x.denominator)

def tail(x,p):
    # Upper bound on sum_(n>cap) (n+1) a_n^p for integer p.
    n = CAP+1
    first = (n+1)*(x**n/factorial(n+1))**p
    ratio = F(n+2,n+1)*(x/(n+2))**p
    return F(ceiling(UNIT*first/(1-ratio)),UNIT)

def envelope(records,ratios,x,d):
    # All six local weights use the same integer scale, including label zero.
    tables = [[ceiling(UNIT*F(a,UNIT)**power) for a in ratios] for power in [d,2*d]]
    small = sum(bound * prod(tables[i//3][n] for i,n in enumerate(labels))
                for labels,bound in records)
    tails = [tail(x,power) for power in (d,2*d)]
    sums = [sum(F((n+1)*v,UNIT) for n,v in enumerate(row))+t
            for row,t in zip(tables,tails)]
    omitted = 3*tails[0]*sums[0]**2*sums[1]**3+3*tails[1]*sums[0]**3*sums[1]**2
    return F(small,UNIT**6)+omitted,omitted

def ratio_bound(lo,hi):
    return (hi-lo)/(hi+lo)

def upper_string(x,places=9):
    scale = 10**places
    a,b = divmod(ceiling(scale*x),scale)
    return f"{a}.{b:0{places}d}"

def main():
    records = coefficients()
    print("nonconstant_admissible_through_cap",len(records))
    print("beta stride epsilon_up omitted_up tv_arbitrary_up tv_electric_up arb_pass elec_pass")
    for b in BETA:
        x = b/2
        zlo,zhi = scaled_bessel(0,x)
        ratios = [UNIT]+[ceiling(UNIT*scaled_bessel(n,x)[1]/zlo) for n in range(1,CAP+1)]
        floor = 1/zhi**6
        upper = (scaled_bessel(0,b)[1]/zlo**2)**3
        for d in STRIDES:
            e,omitted = envelope(records,ratios,x,d)
            lo,hi = max(floor,1-e),min(upper,1+e)
            if d==1:
                base = F(ceiling(UNIT*ratio_bound(lo,hi)),UNIT)
            tv = base**d
            electric = min(tv,ratio_bound(lo,hi))
            print(b,d,*(upper_string(v) for v in (e,omitted,tv,electric)),
                  int(3*tv**2<=1),int(3*electric**2<=1))
if __name__=="__main__":
    main()
