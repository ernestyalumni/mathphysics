"""Finite controls for the physical SU(2) ground logarithm inequality."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product,combinations
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"magnetic"))
from response import add,match,reject

SCALE=10**20
TESTS=(F(0),F(1,256),F(1,32),F(1,16),F(1,10),F(1,8),F(1,4),F(1,3),
       F(3,8),F(39,100),F(2,5))


def casimir(i):
    return i*(i+2)


def weights(i,j,fault=""):
    c=casimir(i)+casimir(j)
    terms=[(k+1 if fault!="dimension" else 1,c-casimir(k))
           for k in range(abs(i-j),i+j+1,2)]
    if fault=="highest":
        terms=terms[:-1]
    return (sum(a for a,b in terms),sum(a*b for a,b in terms),
            sum(a*abs(b) for a,b in terms),sum(a*b*b for a,b in terms))


def tridiagonal(i,j,n):
    lo,hi=max(0,n-j),min(i,n)
    for x in range(hi-lo+2):
        f,g=1,1
        for a in range(lo,hi+1):
            b=n-a
            diagonal=x+2*(i-2*a)*(j-2*b)
            pair=16*a*(i-a+1)*(j-b)*(b+1) if a>lo else 0
            f,g=g,diagonal*g-pair*f
        yield g


def pair(i,inverse=True):
    # Expand Tr(U1 U2^-1 U3 U4^-1) before separating the two colors.
    for p,q,r,t in product(range(i+1),repeat=4):
        if inverse:
            yield (p,i-r,r,i-p),(q,i-q,t,i-t),(-1)**(p+q+r+t)
        else:
            yield (p,q,r,i-p),(q,r,t,i-t),(-1)**(t+p)


def rank_check(i,partial):
    mat=defaultdict(dict)
    for v,w,z in pair(i):
        if partial:
            v,w=(w[0],*v[1:]),(v[0],*w[1:])
        else:
            v,w=w,v
        add(mat[v],w,z)
    shapes=Counter()
    for row in mat.values():
        first=row[min(row)]
        shapes[tuple(sorted((a,x*first) for a,x in row.items()))]+=1
    supports=set()
    for row in shapes:
        for a,_ in row:
            assert a not in supports
            supports.add(a)
    # Orthogonal row classes, each a repeated signed rank-one matrix.
    rad=[len(row)*n for row,n in shapes.items()]
    assert all(isqrt(x)**2==x for x in rad)
    return len(rad),sum(map(isqrt,rad))


def grid(side):
    starts=tuple(product(range(side),repeat=3))
    def step(v,d):
        return tuple((x+int(i==d))%side for i,x in enumerate(v))
    def black(v):
        return sum(v)%2==0
    around=defaultdict(list)
    opposite=0
    for v in starts:
        for d in range(3):
            w=step(v,d)
            assert black(v)!=black(w)
            p=v if black(v) else w
            opposite+=sum(not black(step(p,a)) for a in range(3))
        for a,b in combinations(range(3),2):
            face=(v,a,b)
            for e in ((v,a),(step(v,a),b),(step(v,b),a),(v,b)):
                around[e].append(face)
    neighbors=Counter()
    hits=set()
    support=defaultdict(set)
    for e,faces in around.items():
        for p in faces:
            support[p].add(e)
        for p,q in combinations(faces,2):
            assert (p,q) not in hits and (q,p) not in hits
            hits.add((p,q))
            neighbors[p]+=1
            neighbors[q]+=1
    sig={frozenset(support[p]^support[q]) for p,q in hits}
    assert all(len(t)==6 for t in sig)
    return (len(around),len(neighbors),len(hits),min(map(len,around.values())),
            max(map(len,around.values())),min(neighbors.values()),
            max(neighbors.values()),opposite,len(sig))


def series(refine,wrong=False):
    r=[F(0),F(2)]
    for n in range(2,65):
        a=sum(r[j]*r[n-j] for j in range(1,n))/3
        if refine and n==2:
            a+=F(5 if wrong else -5,24)
        r.append(a)
    return r


def delta(x,variant):
    return 1-F(8,3)*x+variant*F(5,18)*x*x


def bound(x,variant):
    y=delta(x,variant)
    if y<=0 or x>=1:
        return -1
    z=36*y*SCALE**2
    v=isqrt(z.numerator//z.denominator)
    assert v*v<=z<(v+1)**2
    return v


def calculate():
    out={}
    for i in range(97):
        for j in range(97):
            d,v,r,z=weights(i,j)
            add(out,("fusion",i,j),(d,v,r,z))
            if i<=12 and j<=12:
                for n in range(i+j+1):
                    add(out,("block",i,j,n),tuple(tridiagonal(i,j,n)))
    for i in range(11):
        for v,w,t in pair(i):
            add(out,("pair",i,*v,*w),(t,))
    for l in (4,6,8,12):
        add(out,("grid",l),grid(l))
    for code in (0,1):
        for n,h in enumerate(series(code)):
            if n:
                add(out,("coeff",code,n),(h.numerator,h.denominator))
        for x in TESTS:
            add(out,("gap",code,x.numerator,x.denominator),(bound(x,code),))
    return out


def read(path):
    r={}
    for line in path.read_text().splitlines():
        tag,*v=line.split()
        i={"fusion":2,"block":3,"pair":9,"coeff":2,"gap":3,"grid":1}[tag]
        a=tuple(map(int,v))
        add(r,(tag,*a[:i]),a[i:])
    return r


def verify(dst):
    a=read(dst/"producer.txt")
    b=read(dst/"independent.txt")
    match(a,b)
    match(a,calculate())
    print("matched",len(a),"rows",sorted(Counter(k[0] for k in a).items()))
    best=F(0)
    where=[]
    for i,j in product(range(97),repeat=2):
        d,v,r,z=a["fusion",i,j]
        y=casimir(i)*casimir(j)
        assert d==(i+1)*(j+1) and v==0 and 3*z==4*d*y and 3*r<=d*y
        if y:
            ratio=F(3*r,d*y)
            assert (ratio==1)==(i==j==1)
            if ratio<1 and ratio>=best:
                if ratio>best:
                    where=[]
                where.append((i,j))
                best=ratio
    print("largest ratio other than (1,1)",best,where)
    for i in range(11):
        d=i+1
        assert rank_check(i,False)==(1,d*d)
        assert rank_check(i,True)==(d*d,d**3)
    print("unscaled fundamental whole and partial",rank_check(1,False),rank_check(1,True))
    for l in (4,6,8,12):
        n=3*l**3
        assert a["grid",l]==(n,n,6*n,4,4,12,12,3*n,6*n)
        print("grid",l,*a["grid",l])

    # K g_2 = (1/2) Gamma(g_1,g_1) after deletion of the constant.
    # For a repeated face Gamma(chi,chi)=12-4 chi_adj.
    p=F(12,2*12**2)
    diagonal=F(4*rank_check(2,False)[1],2*12**2)
    d,_,m,_=a["fusion",1,1]
    shared=6*F(m,2*d)*rank_check(1,False)[1]**2/12**2
    assert p==F(1,24) and diagonal==F(1,8) and shared==1
    assert diagonal+shared==F(*a["coeff",1,2])
    print("second",p,diagonal,shared,diagonal+shared)
    assert delta(F(39,100),1)>0>delta(F(2,5),1)
    for x in TESTS:
        v=tuple(a["gap",i,x.numerator,x.denominator][0] for i in (0,1))
        print("gap",x,*v)
        if x==F(1,256):
            assert min(v)*100>596*SCALE
        if x==F(1,4):
            assert min(v)>3*SCALE
        if x==F(39,100):
            assert v[0]==-1 and v[1]>0

    def fault(msg,key,row):
        reject(msg,match,{key:row},{key:b[key]})
    for flag in ("highest","dimension"):
        fault(flag,("fusion",3,4),weights(3,4,flag))
    bad={("pair",1,*v,*w):(t,) for v,w,t in pair(1,False)}
    reject("inverse",match,bad,{k:v for k,v in b.items() if k[:2]==("pair",1)})
    fault("collapsed edge",("grid",4),(3*4**3-1,*a["grid",4][1:]))
    f=series(1,True)[2]
    fault("series sign",("coeff",1,2),(f.numerator,f.denominator))
    fault("unsafe extension",("gap",1,2,5),(0,))


if __name__=="__main__":
    assert __debug__
    path=Path(sys.argv[2])
    if sys.argv[1]=="create":
        for key,v in calculate().items():
            print(*key,*v)
    elif sys.argv[1]=="verify":
        verify(path)
    else:
        raise ValueError("create or verify")
