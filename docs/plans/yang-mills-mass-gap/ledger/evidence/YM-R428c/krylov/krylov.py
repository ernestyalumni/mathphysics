"""Exact input reduction for the finite Wilson vacuum and center-sector tests."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"spectral"))
from compare import POINTS,read_prior

U=10**45
HASH="598c563178b1b64cdcbddd1b98eee9ae09a1ae29d5b7f3b0679adea7efc4555d"
D=(1000,10**6,10**9)


def ceildiv(a,b):
    return -(-a//b)


def clog(x):
    assert x>=1
    return (x-1).bit_length()


def mlog(x,y):
    assert x>=y>0
    a=x**256
    b=y**256
    r=clog(ceildiv(a,b))
    assert b<<r>=a and (r==0 or b<<(r-1)<a)
    return r


def walsh_subsets():
    # Walsh sums, including the uniform term after normalizing the trace.
    maxima=defaultdict(int)
    for mask in range(1,255):
        n=mask.bit_count()
        v=sum(abs(sum((-1)**((f&w).bit_count()) for f in range(8)
                    if mask>>f&1)) for w in range(1,8))
        maxima[n]=max(v,maxima[n])
    assert [maxima[i] for i in range(1,8)]==[7,6,9,8,9,6,7]
    assert max(max(n,8-n)+m for n,m in maxima.items())==14


def caps(p,n,rows):
    # I3 contains all ordered triples. Add only triples with largest spin k.
    V=(2*p)**3
    E=3*V
    C=0
    I=0
    g=[]
    result=[]
    for k in range(57):
        h,u,v,z=rows[k]
        g.append(h*(k+1))
        C+=g[-1]*(k+1)
        for i in range(k+1):
            for j in range(max(i,k-i),k+1):
                if (i+j+k)%2:
                    continue
                perm=1 if i==k else 3 if (i==j or j==k) else 6
                I+=perm*g[i]*g[j]*g[k]
        x,y=mlog(C,U),mlog(I,U**3)
        b0=E*x
        b1=(E-V+1)*x
        b2=3*x+(V-1)*y
        result.append((x,y,b0,b1,b2,min(b0,b1,b2)))
    return result


def cost(p,n,k,row,*,wrong_axis=False):
    _,u,v,z=row
    r=((k+1)*(k+2)*(2*k+3)//6-1) if n else 0
    a=U**2
    b=z*(u+r)
    if a<=b:
        return (None,)*3
    den=(a-b)**5
    num=min(den,v*(a**5//U)+(a+b)**5-a**5)
    def term(j):
        q=den**j
        return Q((24*p**4)*(u*num**j+r*q),U*q)
    s=term(4)
    t=term(3) if p==2 and not wrong_axis else s
    return 2*s,t+s,t+7*s/4


def steps(p,n,d,bvec):
    if n==0:
        return (0,)*5
    # Minimum j using only multiplications and the integer square root.
    z=clog(16*p*d)*256
    h=500*256
    def j(b):
        a=((b+z)*347)**2*p*d
        k=(2*h)**2
        val=isqrt((a-1)//k)+1
        assert (val-1)**2*k<a<=val**2*k
        return val
    num=(bvec[-1]+z)*347*2*p*d
    jp=ceildiv(num,h)
    assert (jp-1)*h<num<=jp*h
    return (*map(j,bvec),jp)


def directed(val):
    if val is None:
        return -1
    return ceildiv(val.numerator*10**24,val.denominator)


def archive(folder):
    path=folder.parent/"spectral"/"input.txt"
    assert sha256(path.read_bytes()).hexdigest()==HASH
    prior=read_prior(folder.parent/"all-spin")
    data={}
    for line in path.read_text().splitlines():
        p,n,k,*row=map(int,line.split())
        assert tuple(row)==prior["row",p,n,k][:4]
        assert k not in data.setdefault((p,n),{})
        data[p,n][k]=row
    assert len(data)==len(POINTS)==17 and all(len(r)==57 for r in data.values())
    return data


def records(folder):
    for (p,n),rows in archive(folder).items():
        bits=caps(p,n,rows)
        scores=[]
        for k in range(57):
            r=cost(p,n,k,rows[k])
            scores.append(r)
            yield ("row",p,n,k,*bits[k],*map(directed,r))
        for d in D:
            def first(i):
                for k,v in enumerate(scores):
                    if v[i] is not None and d*v[i]*(2 if i==0 else 1)<=1:
                        return k
                return -1
            kv,kt,kf=map(first,range(3))
            vals=(-1,)*5 if kv<0 else steps(p,n,d,bits[kv][2:])
            yield ("sel",p,n,d,kv,kt,kf,*vals)


def load(file):
    data={}
    for ln in file.read_text().splitlines():
        case,*f=ln.split()
        vals=tuple(map(int,f))
        k=(case,*vals[:3])
        assert k not in data and len(vals)=={"row":12,"sel":11}[case]
        data[k]=vals[3:]
    return data


def same(a,b):
    keys={("row",p,n,k) for p,n in POINTS for k in range(57)}
    keys.update(("sel",p,n,d) for p,n in POINTS for d in D)
    if set(a)!=keys or set(b)!=keys:
        raise ValueError("incorrect input or report keys")
    for k,row in b.items():
        if row!=a[k]:
            raise ValueError((k,row,a[k]))


def verify(folder):
    walsh_subsets()
    print("Walsh subset check 254/254 maximum 14/8")
    a,b=(load(folder/file) for file in ("producer.txt","independent.txt"))
    same(a,b)
    print("matched",len(a))
    data=archive(folder)
    ax=("row",2,5450,4)
    alt=cost(2,5450,4,data[2,5450][4],wrong_axis=True)
    ov=("row",6,23898,8)
    sel=("sel",6,23898,1000)
    for reason,k,row in (
        ("short-axis",ax,(*a[ax][:-3],*map(directed,alt))),
        ("tree-exponent",ov,(*a[ov][:4],a[ov][4]-a[ov][0],*a[ov][5:])),
        ("wrong-TV",ov,(*a[ov][:-1],a[ov][-2])),
        ("earlier-depth",sel,(*a[sel][:-2],a[sel][-2]-1,a[sel][-1]))):
        try:
            same({**a,k:row},b)
        except ValueError:
            print("rejected",reason)
        else:
            raise AssertionError(reason)
    def get(p,n,d=1000):
        return a["sel",p,n,d]
    def joint(p,n,d=10**6):
        for k in range(57):
            r,w,t=cost(p,n,k,data[p,n][k])
            if r is not None and max(2*r,w,t)*d<=1:
                return k
        raise AssertionError("no common K")
    def improves(p,n,d):
        k=get(p,n,d)[0]
        assert k>=0
        r=a["row",p,n,k]
        return r[4]<r[3]
    v,_,f,_,_,_,j,jp=get(6,23898)
    print("J1",0<=v<=8 and 0<=f<=8)
    print("J2",10000<j<1000000 and jp>100*j)
    print("J3",all(improves(p,n,d) for p,n in POINTS if n for d in D))
    print("J4",joint(2,5450)<=5<joint(6,23898))
    print("J5",get(64,40000,10**6)[-2]>10**9)
    print("J6",all(0<3*get(p,n)[-2]<2*get(p,n)[3] for p,n in POINTS[:6]))
    for p,n in POINTS:
        for d in D:
            print("choice",p,n,d,*get(p,n,d),"joint",joint(p,n,d))
    for p,n in ((2,5450),(6,23898),(64,40000),(128,80000)):
        for d in D:
            k=joint(p,n,d)
            print("fixture",p,n,k,*a["row",p,n,k])


if __name__=="__main__":
    assert __debug__
    dst=Path(sys.argv[2])
    if sys.argv[1]=="create":
        walsh_subsets()
        for rec in records(dst):
            print(*rec)
    elif sys.argv[1]=="verify":
        verify(dst)
    else:
        raise ValueError("create or verify")
