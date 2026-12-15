"""Electric two-cube inputs, exact CRT reconstruction, and independent checks."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, isqrt, prod
from pathlib import Path
import sys

UNIT = 10**45
WEIGHT = 10**22
ROUND = 10**24
PQS = (2,4,6,8,12,16)
BETAS = (5450,23898,40000)
CAPS = (5,9)
EXTRAS = (1,3,4,8)


def dimension(k):
    return sum((i+1)**2 for i in range(k+1))


@lru_cache(None)
def prime(p):
    return 2 < p < 2**26 and p%2 and all(p%i for i in range(3,isqrt(p)+1,2))


def primes(k,bound):
    order = 2*(3*k+2)
    p = ((2**26-2)//order)*order+1
    m = 1
    while m<=bound:
        assert p>2**25
        if prime(p):
            m *= p
            yield p
        p -= order


def hdata(path):
    data = {}
    for line in path.read_text().splitlines():
        if not line.startswith("row "):
            continue
        _,n,k,h,u,v,z,*_ = map(int,line.split()[1:])
        if n in BETAS:
            assert data.setdefault((n,k),(h,u)) == (h,u)
    assert set(data)=={(n,k) for n in BETAS for k in range(57)}
    return data


def entries(data):
    for k in range(10):
        yield 0,0,k,1,[[1]*(k+1)]*3
    for k in (3,5):
        yield -1,0,k,1,[[a**(k-i) for i in range(k+1)] for a in (2,3,1)]
    for n in BETAS:
        for q in PQS:
            for k in CAPS+(EXTRAS if n==23898 and q in (2,6) else ()):
                w = [WEIGHT*data[n,i][0]**q//UNIT**q for i in range(k+1)]
                assert w[0]==WEIGHT and all(x>=y>=0 for x,y in zip(w,w[1:]))
                yield n,q,k,WEIGHT,[w]*3


def write_inputs(out):
    source = out.parent/"all-spin"
    data = hdata(source/"producer.txt")
    assert data==hdata(source/"independent.txt")
    cnt = 0
    with (out/"metadata.txt").open("w") as m, (out/"input.txt").open("w") as f, \
         (out/"faults.txt").open("w") as faults:
        for index,(n,q,k,s,w) in enumerate(entries(data)):
            limit = prod(sum((i+1)**2*b for i,b in enumerate(axis))**8 for axis in w)
            h1,hnext,A = (data[n,1][0],data[n,k+1][0],data[n,k][1]) if n>0 else (0,0,0)
            print(index,n,q,k,s,limit,h1,hnext,A,file=m)
            for p in primes(k,limit):
                row = (index,k,p,*(x%p for axis in w for x in axis))
                print(*row,file=f)
                if n in (0,-1) and k in (1,3,5):
                    print(*row,file=faults)
                cnt += 1
    assert index+1==56
    print("fixtures",index+1,"prime rows",cnt)


def meta(path):
    rows = [tuple(map(int,l.split())) for l in path.read_text().splitlines()]
    assert len(rows)==56 and all(r[0]==i and len(r)==9 for i,r in enumerate(rows))
    return {r[0]:r[1:] for r in rows}


def residue(path):
    rows = {}
    for line in path.read_text().splitlines():
        j,p,*vals=map(int,line.split())
        assert prime(p) and len(vals)==8 and all(0<=v<p for v in vals)
        assert (j,p) not in rows
        rows[j,p]=tuple(vals)
    return rows


def first_mismatch(a,b):
    if set(a)!=set(b):
        raise ValueError("residue set")
    for k in a:
        if a[k]!=b[k]:
            raise ValueError((k,a[k],b[k]))


def character(f,m):
    return (-1)**((m&f).bit_count())


def restore(table,md):
    expected=set()
    for j,(n,q,k,s,limit,h1,hnext,A) in md.items():
        mod=1
        twists=[0]*8
        for p in primes(k,limit):
            expected.add((j,p))
            inv=pow(mod,-1,p)
            row=table[j,p]
            for i,t in enumerate(row):
                twists[i]+=mod*((t-twists[i])*inv%p)
            mod*=p
        assert mod>limit
        # Untwisted counts are nonnegative. Invert only after the CRT.
        counts = [sum(character(f,m)*t for m,t in enumerate(twists))*pow(8,-1,mod)%mod
                  for f in range(8)]
        assert sum(counts)==twists[0] and sum(counts)<=limit
        assert n==-1 or all(counts[f]==counts[(1<<f.bit_count())-1] for f in range(8))
        for p in primes(k,limit):
            assert all(sum(character(f,m)*counts[f] for f in range(8))%p==t
                       for m,t in enumerate(table[j,p]))
        yield j,counts
    assert set(table)==expected


def down(x):
    return ROUND*x.numerator//x.denominator


def up(x):
    return -down(-x) if x is not None else -1


def decide(l,h,d):
    s9=sum(Q((-1)**j,factorial(j)*d**j) for j in range(10))
    s10=s9+Q(1,factorial(10)*d**10)
    if l>s10:
        return 1
    if h<s9:
        return -1
    return 0


def reduce(out):
    md=meta(out/"metadata.txt")
    table=residue(out/"desktop.txt")
    bounds={}
    with (out/"producer.txt").open("w") as f,(out/"sectors.txt").open("w") as sectors:
        for j,counts in restore(table,md):
            n,q,k,s,limit,h1,hnext,A=md[j]
            print("rank",j,*counts,file=f)
            if n<=0:
                continue
            lost=24*(Q(A,UNIT)*Q(hnext+1,UNIT)**(q-1)
                     +(dimension(k)-1)*(Q(1,s)+Q(q,UNIT)))
            lower=Q(sum(counts),s**24)
            upper=lower/(1-lost) if lost<1 else None
            bounds[n,q,k]=(j,lower,upper)
            assert lower>=1
            print("trace",j,down(lower),up(upper),up(lost),
                  down(Q(h1,UNIT)**2),up(Q(h1+1,UNIT)**2),file=f)
            for flux,count in enumerate(counts):
                lo=Q(count,s**24)
                hi=lo+upper-lower if upper is not None else None
                print(j,n,q,k,flux,down(lo),up(hi),file=sectors)
        for (n,q,k),(j,lower,upper) in bounds.items():
            if k not in CAPS or q>8:
                continue
            _,twice,tu=bounds[n,2*q,k]
            if upper is None or tu is None:
                l,h=Q(0),Q(1)
            else:
                l,h=twice/upper**2,min(Q(1),tu/lower**2)
            assert 0<=l<=h<=1
            print("purity",j,down(l),up(h),decide(l,h,45),decide(l,h,80),file=f)


def read_records(path):
    out={}
    lengths={"rank":8,"trace":5,"purity":4}
    for line in path.read_text().splitlines():
        tag,j,*nums=line.split()
        assert len(nums)==lengths[tag] and (tag,int(j)) not in out
        out[tag,int(j)]=tuple(map(int,nums))
    return out


def verify(out):
    md=meta(out/"metadata.txt")
    host=residue(out/"desktop.txt")
    for name in ("laptop","quadrature"):
        other=residue(out/(name+".txt"))
        first_mismatch(host,other)
        print(name,"matched",len(other),"prime records",8*len(other),"twists")
    assert (out/"desktop.txt").read_bytes()==(out/"laptop.txt").read_bytes()
    subset={key:v for key,v in host.items() if md[key[0]][0]<=0 and md[key[0]][2] in (1,3,5)}
    changed={}
    for name in ("both-seams","short-fusion"):
        changed[name]=residue(out/(name+".txt"))
    def swap(m):
        return (m&4)+((m&1)<<1)+((m&2)>>1)
    changed["directions"]={key:tuple(row[swap(i)] for i in range(8)) for key,row in subset.items()}
    idx=next(iter(subset))
    changed["residue"]={**subset,idx:((subset[idx][0]+1)%idx[1],*subset[idx][1:])}
    for name,tab in changed.items():
        assert set(tab)==set(subset)
        try:
            first_mismatch(subset,tab)
        except ValueError:
            print("rejected",name,sum(row!=subset[key] for key,row in tab.items()))
        else:
            raise AssertionError(name)
    r=read_records(out/"producer.txt")
    other=read_records(out/"independent.txt")
    first_mismatch(r,other)
    assert len(r)==56+44+24
    print("matched",len(r),"reduction records")
    keys={(n,q,k):j for j,(n,q,k,*_) in md.items()}
    values={a:r["rank",j] for a,j in keys.items()}
    def counts(k):
        return values[0,0,k]
    old=(out.parent/"su2"/"desktop"/"electric.txt").read_text().splitlines()
    old={int(s.split()[0]):list(map(int,s.split()[1:])) for s in old}
    assert counts(1)==tuple(sum(old[i]) for i in range(8))
    assert counts(0)==(1,0,0,0,0,0,0,0)
    for n,q in ((23898,2),(23898,6)):
        j=keys[n,q,1]
        h1=md[j][5]
        w=WEIGHT*h1**q//UNIT**q
        assert values[n,q,1]==tuple(sum(c*w**d*WEIGHT**(24-d) for d,c in enumerate(old[i]))
                                   for i in range(8))
    print("C1 rank and two weighted polynomials agree")
    for k in range(10):
        print("dimension",k,dimension(k),sum(counts(k)),*(counts(k)[i] for i in (0,1,3,7)))
    for k in (3,5):
        v=values[-1,0,k]
        print("anisotropic",k,*v)
        assert len({v[1],v[2],v[4]})==3
    def trace(n,q,k):
        return r["trace",keys[n,q,k]]
    def purity(n,q,k):
        return r["purity",keys[n,q,k]]
    def loss(n,q,k):
        _,_,_,s,_,_,hnext,A=md[keys[n,q,k]]
        return 24*(Q(A,UNIT)*Q(hnext+1,UNIT)**(q-1)+(dimension(k)-1)*(Q(1,s)+Q(q,UNIT)))
    for n in BETAS:
        for q in PQS:
            lo = []
            hi = []
            for k in CAPS+(EXTRAS if n==23898 and q in (2,6) else ()):
                l,u,delta,a,b=trace(n,q,k)
                lo.append(l)
                if u>=0:
                    hi.append(u)
                assert up(loss(n,q,k))==delta
                print("trace",n,q,k,l,u,delta,a,b)
                if q<=8 and k in CAPS:
                    print("purity",n,q,k,*purity(n,q,k))
            assert hi and max(lo)<=min(hi)
            order=sorted((k,sum(c)) for (m,t,k),c in values.items() if m==n and t==q)
            assert all(x[1]<=y[1] for x,y in zip(order,order[1:]))
    def first(n,i):
        return next((q for q in (2,4,6,8) if purity(n,q,9)[i]==1),-1)
    print("C2-1",all(min(counts(k))>0 for k in range(1,10)) and sum(counts(5))>10**20)
    print("C2-2",all(first(5450,i)==2 and first(23898,i)==6 for i in (2,3)))
    print("C2-3",purity(40000,8,9)[2]==-1)
    d1=loss(23898,2,1)
    print("C2-4",loss(23898,2,9)<Q(1,10**9) and loss(23898,2,5)>Q(1,10**6)
          and (d1>=1 or sum(values[23898,2,9])*(1-d1)>sum(values[23898,2,1])))
    a,b=(sum(values[23898,6,k]) for k in CAPS)
    print("C2-5",0<=(b-a)*10**12<b)
    print("C2-6",all(purity(n,q,5)[i]*purity(n,q,9)[i]>=0
                     for n in BETAS for q in (2,4,6,8) for i in (2,3)))


if __name__=="__main__":
    assert __debug__
    actions={"create":write_inputs,"reduce":reduce,"verify":verify}
    actions[sys.argv[1]](Path(sys.argv[2]).resolve())
