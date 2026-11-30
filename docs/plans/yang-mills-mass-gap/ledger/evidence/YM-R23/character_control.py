"""Independent character expansion and bipartite contraction for the SU(2) cube audit."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from check_su2_cube import cube_histogram, trace_bounds

UNIT=10**46
POINTS=((-1,1),(0,6),(1,1))


def bessel(d,beta):
    term=(beta/2)**(d-1)/factorial(d)
    partial=term
    j=0
    while True:
        fraction=beta*beta/(4*(j+1)*(j+d+1))
        tail=term*fraction/(1-fraction)
        if tail<Q(1,UNIT**2):
            break
        term*=fraction
        partial+=term
        j+=1
    upper=partial+tail
    return (Q((partial*UNIT).__floor__(),UNIT),Q((upper*UNIT).__ceil__(),UNIT))


def character(d,c):
    if c==0:
        return (0,1,0,-1)[d%4]
    return d*c**(d-1)


def edge_intervals(beta):
    cutoff=32
    weights=[bessel(d,beta) for d in range(1,cutoff+1)]
    # exp(beta²/4) <= 2 and the remaining d²*(beta/2)^(d-1)/d! terms
    # decrease with ratio below 1/2 on the entire registered interval.
    assert Q(0)<=beta<=Q(3,25)
    tail=4*(cutoff+1)**2*(beta/2)**cutoff/factorial(cutoff+1)
    result={}
    for u,_ in POINTS:
        for v,_ in POINTS:
            a,b=-tail,tail
            for d,(low,high) in enumerate(weights,1):
                coeff=character(d,u)*character(d,v)
                s,t=sorted((coeff*low,coeff*high))
                a+=s
                b+=t
            a/=weights[0][1]
            b/=weights[0][0]
            assert 0<a<=b
            # Positive interval endpoints on a common denominator keep the
            # bipartite contraction integer-only.
            result[u,v]=((a*UNIT).__floor__(),(b*UNIT).__ceil__())
    return result


def electric(beta):
    edges=edge_intervals(beta)
    result=[]
    for high in (False,True):
        total=0
        for even in product(POINTS,repeat=4):
            term=1
            for _,multiplicity in even:
                term*=multiplicity
            for missing in range(4):
                odd_sum=0
                for odd,multiplicity in POINTS:
                    partial=multiplicity
                    for j,(u,_) in enumerate(even):
                        if j!=missing:
                            partial*=edges[u,odd][high]**2
                    odd_sum+=partial
                term*=odd_sum
            total+=term
        result.append(Q(total,8**8*UNIT**24))
    return result


if __name__ == "__main__":
    hist=cube_histogram()
    widths=[]
    for j in range(13):
        beta=Q(j,100)
        lo,hi=electric(beta)
        other_lo,other_hi=trace_bounds(beta,hist)
        assert max(lo,other_lo)<=min(hi,other_hi)
        assert hi-lo<Q(1,10**38)
        widths.append(hi-lo)
    print("All 13 independent character-tensor enclosures overlap the conjugacy-integral enclosures.")
    print("Maximum width of the independent intervals is below 1e-38.")
