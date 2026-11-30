"""Rigorous upper bound on the continuous SU(2) excited trace using a subgroup projector."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
from math import factorial

SCALE = 10**42


def rounded(x, high):
    num = x.numerator * SCALE
    den = x.denominator
    return Q((num+den-1)//den if high else num//den,SCALE)


@lru_cache(None)
def enclosure(kind,x):
    """Sum positive terms and bound the rest by decreasing term ratios."""
    if x == 0:
        return Q(1),Q(1)
    term = partial = Q(1)
    j = 0
    while True:
        if kind == "exp":
            ratio = x/(j+1)
        elif kind == "cosh":
            ratio = x*x/((2*j+1)*(2*j+2))
        elif kind == "sinhc":
            ratio = x*x/((2*j+2)*(2*j+3))
        elif kind == "b1":
            ratio = x*x/(4*(j+1)*(j+2))
        else:
            raise ValueError(kind)
        if ratio < 1 and term*ratio/(1-ratio) < Q(1,10**47):
            return rounded(partial,False),rounded(partial+term*ratio/(1-ratio),True)
        term *= ratio
        partial += term
        j += 1


def cube_histogram():
    # Cube has twelve geometric edges. Each has two periodic forward links.
    edges=[(u,u^(1<<d)) for u in range(8) for d in range(3) if u < (u^(1<<d))]
    assert len(edges)==12
    hist=Counter()
    for c in product((-1,0,1),repeat=8):
        k=2*sum(c[u]*c[v] for u,v in edges)
        ell=2*sum(c[u]==0 and c[v]==0 for u,v in edges)
        hist[k,ell]+=6**c.count(0)
    assert sum(hist.values())==8**8
    assert all(count==hist[-k,ell] for (k,ell),count in hist.items())
    # Expand cosh(k beta) sinhc(beta)^ell / b1(beta)^24 at zero.
    coefficient=sum(count*(Q(k*k,2)+Q(ell,6)-Q(24,8)) for (k,ell),count in hist.items())/8**8
    assert coefficient==Q(3,4)
    return hist


def trace_bounds(beta,hist):
    sinhc=enclosure("sinhc",beta)
    b1=enclosure("b1",beta)
    bounds=[]
    for high in (False,True):
        num=sum(count*enclosure("cosh",abs(k)*beta)[high]*sinhc[high]**ell
                for (k,ell),count in hist.items())
        bounds.append(rounded(num/(8**8*b1[not high]**24),high))
    return bounds


def decimal_string(q):
    q=rounded(q,True)
    n=q*SCALE
    assert n.denominator==1 and n>=0
    return f"{n.numerator//SCALE}.{n.numerator%SCALE:042d}"


if __name__ == "__main__":
    histogram=cube_histogram()
    print("beta\telectric_trace_lower\telectric_trace_upper\texcited_upper\tcomparison")
    for j in range(13):
        beta=Q(j,100)
        lo,hi=trace_bounds(beta,histogram)
        upper=rounded(enclosure("exp",24*beta)[1]*(hi-1),True)
        assert 1 <= lo <= hi and upper >=0
        classification = ("1/160 and 1/90" if upper <= Q(1,160)
                          else "1/90 only" if upper <= Q(1,90) else "inconclusive")
        print(beta, decimal_string(lo), decimal_string(hi), decimal_string(upper),classification,sep="\t")
