"""Exact two-time magnetic insertion, vertex checks, and electric tail accounting."""
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import isqrt, lcm, prod
from pathlib import Path
import sys

Q=10**45
S=10**22
R=10**20
K=5
TUPLES=((5450,2),(5450,4),(23898,2),(23898,4),(23898,6),(23898,8),
        (23898,12),(40000,8),(40000,16))
DOUBLE=tuple((n,q) for n,q in TUPLES if (n,2*q) in TUPLES)
ACTIVE=tuple((i,e) for i in range(6) for e in (-1,1) if i+e>=0)
SCALE=4*lcm(*((i+1)*(i+1+e) for i,e in ACTIVE))
H_SHA="9dde92046b75a19a8d5aa47b48ece29fd552e032fbf3dd7ce86d61e17003ef83"
C_SHA="f2e396a18cb5a894463846ac4fad81baec3f7a4f953a3da1260530e339bd2481"
M_SHA="cf38466fd88f0394e869eaa7f1a48bc476f21982ff4c8ab86b4d5188180b8432"


def pin(path,ref):
    if sha256(path.read_bytes()).hexdigest()!=ref:
        raise ValueError(("input hash",path))
    return path.read_text().splitlines()


def add(data,key,row):
    if key in data:
        raise ValueError(("duplicate",key))
    data[key]=row


def down(x):
    return R*x.numerator//x.denominator


def up(x):
    return -down(-x)


def series(path):
    fields={}
    for row in pin(path,H_SHA):
        tag,*v=row.split()
        if tag!="row":
            continue
        _,n,k,h,u,*rest=map(int,v)
        if k<=6:
            assert fields.setdefault((n,k),(h,u))==(h,u)
    return fields


def reference(root):
    ids={}
    for line in pin(root/"metadata.txt",M_SHA):
        key,n,q,k,s,*rest=map(int,line.split())
        if (n,q) in TUPLES and k==K:
            assert s==S
            add(ids,key,(n,q))
    data={}
    for line in pin(root/"producer.txt",C_SHA):
        if not line.startswith("rank "):
            continue
        j,*v=map(int,line.split()[1:])
        if j in ids:
            add(data,ids[j],tuple(v))
    assert set(data)==set(TUPLES)
    assert pin(root/"independent.txt",C_SHA)==pin(root/"producer.txt",C_SHA)
    return data


@lru_cache(None)
def primes(limit):
    p=((2**25-2)//34)*34+1
    ans=[]
    m=1
    while m<=limit:
        assert (p-1)%34==0 and 2**24<p<2**25
        if all(p%i for i in range(2,isqrt(p)+1)):
            ans.append(p)
            m*=p
        p-=34
    return tuple(ans)


def cases(dst):
    src=dst.parent/"all-spin"
    items=series(src/"producer.txt")
    assert items==series(src/"independent.txt")
    idx=0
    for n,q in TUPLES:
        h=tuple(items[n,i][0] for i in range(7))
        assert h[0]==Q and all(h[i]>h[i+1]>0 for i in range(6))
        tail=items[n,5][1]
        for d in range(-1,q//2+1):
            b=1 if d<0 else SCALE
            limit=4*(91*S)**24*b**4
            yield idx,(n,q,d,b,limit,h,tail)
            idx+=1


def weights(meta):
    _,q,d,b,_,h,_=meta
    normal=[S*x**q//Q**q for x in h[:6]]
    w=[]
    for i,e in ACTIVE:
        if d<0:
            w.append(0)
        else:
            a=S*h[i]**(q-d)*h[i+e]**d//Q**q
            den=4*(i+1)*(i+e+1)
            assert b%den==0
            w.append(a*(b//den))
    return normal+w


def write_case(dst):
    count=0
    with (dst/"meta.txt").open("w") as meta,(dst/"input.txt").open("w") as inp, \
         (dst/"sample.txt").open("w") as sample,(dst/"fault.txt").open("w") as fault:
        for idx,cell in cases(dst):
            n,q,d,b,limit,h,tail=cell
            print(idx,n,q,d,b,limit,*h,tail,file=meta)
            vals=weights(cell)
            for j,p in enumerate(primes(limit)):
                line=(idx,p,d,*(a%p for a in vals))
                print(*line,file=inp)
                count+=1
                if j<2:
                    print(*line,file=sample)
                    if (n,q,d)==(23898,2,0):
                        print(*line,file=fault)
    print("cases",idx+1,"prime records",count,"active denominator",SCALE)


def load_masks(path):
    data={}
    for line in path.read_text().splitlines():
        j,p,*row=map(int,line.split())
        if len(row)!=8 or not all(0<=x<p for x in row):
            raise ValueError("modular row")
        add(data,(j,p),tuple(row))
    return data


def sig(f,k):
    return (-1)**((f&k).bit_count())


def transform(x):
    return tuple(sum(a*sig(f,i) for i,a in enumerate(x)) for f in range(8))


def restore(mask,meta):
    keys={(i,p) for i,cell in meta.items() for p in primes(cell[4])}
    if set(mask)!=keys:
        raise ValueError("moduli")
    out={}
    for i,(_,_,_,_,limit,_,_) in meta.items():
        m=1
        x=[0]*8
        for p in primes(limit):
            inv=pow(m,-1,p)
            x=[a+m*((t-a)*inv%p) for a,t in zip(x,mask[i,p])]
            m*=p
        inv=pow(8,-1,m)
        v=tuple(z*inv%m for z in transform(x))
        assert m>limit and sum(v)==x[0]<=limit
        assert all(v[f]==v[((f&1)<<1)+((f&2)>>1)+(f&4)] for f in range(8))
        full=transform(v)
        for p in primes(limit):
            assert tuple(y%p for y in full)==mask[i,p]
        out[i]=v
    return out


def rot(f):
    return ((f<<1)&7)+(f>>2) if f<8 else 8


def addpair(*args):
    return tuple(map(sum,zip(*args)))


def mulpair(pair,k):
    return tuple(k*x for x in pair)


def divpair(pair,base):
    return pair[0]/base[1],pair[1]/base[0]


def direction(lo,hi):
    assert lo<=hi
    return 1 if lo>0 else -1 if hi<0 else 0


def directed(pair):
    assert pair[0]<=pair[1]
    return down(pair[0]),up(pair[1])


def totals(n,q,parts,*,bad=False):
    def term(d,f):
        mult=1 if d in (0,q//2) else (1 if bad else 2)
        g=rot(f)
        return mulpair(addpair(parts[d,f],parts[d,g],parts[d,rot(g)]),q*mult)
    coeff={}
    for f in range(9):
        coeff[f]=addpair(*(term(d,f) for d in range(q//2+1)))
        assert coeff[f][0]>=0 and coeff[f][0]<=coeff[f][1]
    assert sum(coeff[f][0] for f in range(8))==coeff[8][0]
    return coeff


def analyze(dst):
    meta=dict(cases(dst))
    raw=restore(load_masks(dst/"desktop.txt"),meta)
    electric=reference(dst.parent/"cube")
    results={}
    parts={}
    relative={}
    errs={}
    def emit(key,val):
        add(results,key,tuple(val))
    for i,cell in meta.items():
        n,q,d,b,limit,h,A=cell
        v=raw[i]
        emit(("raw",i),v)
        val=[F(x,S**24*b**4) for x in (*v,sum(v))]
        r=[min(F(1),F(x+1,Q)) for x in h]
        eps=F(1,S)+F(q,Q)
        e=F(A,Q)*r[6]**(q-1)+90*eps
        assert 0<=24*e<1
        if d<0:
            assert v==electric[n,q]
            zu=val[8]/(1-24*e)
            parts[n,q]={(-1,f):(x,x+zu-val[8]) for f,x in enumerate(val)}
            continue
        block=parts[n,q]
        zu=block[-1,8][1]
        m=q-d
        g=F(A,Q)*r[6]**(m-1)*r[5]**d
        mass=g+sum((j+1)**2*r[j]**m*r[max(0,j-1)]**d for j in range(6))
        err=4*zu*(4*(g+91*eps)*mass**3+20*e*mass**4)
        errs[n,q,d]=err
        for f,x in enumerate(val):
            pair=x,min(x+err,4*block[-1,f][1])
            block[d,f]=pair
            emit(("plane",n,q,d,f),directed(pair))
    for n,q in TUPLES:
        block=parts[n,q]
        ans=totals(n,q,block)
        for f,v in ans.items():
            base=block[-1,f]
            emit(("response",n,q,f),(*directed(base),*directed(v)))
            emit(("basis",n,q,f),(*base,*v))
            assert v==ans[rot(f)]
        relative[n,q]=divpair(ans[8],block[-1,8])
    for n,q in DOUBLE:
        l,h=relative[n,q]
        a,c=relative[n,2*q]
        val=(2*l-c,2*h-a)
        emit(("curve",n,q),(*directed(val),direction(*val)))
    return results,parts,relative,errs

def verify_vertices(dst):
    def read(name):
        a={}
        for line in (dst/name).read_text().splitlines():
            *idx,v=map(int,line.split())
            assert len(idx)==5 and v>=0
            add(a,tuple(idx),v)
        return a
    a=read("vertices.txt")
    b=read("polynomial.txt")
    keys={(i,l,e,g,k) for i,e in ACTIVE for l,g in ACTIVE
          for k in range(abs(i-l),i+l+1,2)}
    assert set(a)==keys and a==b
    for i,l,e,g,k in keys:
        if not (abs(i+e-l-g)<=k<=i+e+l+g):
            assert a[i,l,e,g,k]==0
    print("polynomial projections",len(keys))
    bad={k:v for k,v in a.items() if k[0]+k[2]<=K}
    reject("missing outgoing six",match,bad,b)


def match(a,b):
    if set(a)!=set(b):
        raise ValueError(("keys",len(a),len(b)))
    for k,v in a.items():
        if v!=b[k]:
            raise ValueError((k,v,b[k]))


def reject(msg,func,*args):
    try:
        func(*args)
    except ValueError:
        print("rejected",msg)
    else:
        raise AssertionError(msg)


def load_report(path):
    out={}
    for line in path.read_text().splitlines():
        tag,*v=line.split()
        z={"raw":1,"plane":4,"response":3,"basis":3,"curve":2}[tag]
        key=(tag,*map(int,v[:z]))
        add(out,key,tuple(map(F if tag=="basis" else int,v[z:])))
    return out


def verify(dst):
    verify_vertices(dst)
    a=load_masks(dst/"desktop.txt")
    match(a,load_masks(dst/"laptop.txt"))
    meta=dict(cases(dst))
    sample={(i,p):a[i,p] for i,v in meta.items() for p in primes(v[4])[:2]}
    match(sample,load_masks(dst/"quadrature.txt"))
    print("device masks",8*len(a),"independent quadrature masks",8*len(sample))
    for name in ("both","no-six"):
        bad=load_masks(dst/(name+".txt"))
        assert len(bad)==2 and all(k in sample for k in bad)
        reject(name,match,bad,{k:sample[k] for k in bad})
    x,parts,relative,errs=analyze(dst)
    y=load_report(dst/"independent.txt")
    match(x,load_report(dst/"producer.txt"))
    match(x,y)
    print("matched",len(x),"records,",len(TUPLES)*8,"electric control sectors")
    n,q=23898,6
    k=("plane",n,q,1,1)
    reject("plane rotation",match,{**x,k:x["plane",n,q,1,4]},y)
    k=("response",n,q,8)
    bad=totals(n,q,parts[n,q],bad=True)[8]
    reject("separation",match,{**x,k:(*x[k][:2],*directed(bad))},y)
    k=("raw",0)
    reject("corrupt count",match,{**x,k:(x[k][0]+1,*x[k][1:])},y)
    for t,j in TUPLES:
        print("total",t,j,*x["response",t,j,8],"relative",*directed(relative[t,j]))
        print("upper omission",t,j,*(up(errs[t,j,d]) for d in range(j//2+1)))
    for t,j in DOUBLE:
        print("curve",t,j,*x["curve",t,j])
    a,b=relative[n,q]
    coeff=totals(n,q,parts[n,q])[8]
    frac=divpair(mulpair(parts[n,q][0,8],3*q),coeff)
    p=parts[n,q][1,1]
    z=parts[n,q][1,4]
    print("same time",*directed(frac))
    print("in plane",*directed(p),"normal",*directed(z))
    print("C3D-1",18<a<=b<24)
    print("C3D-2",coeff[1]-coeff[0]<F(1,10**6))
    print("C3D-3",F(80,100)<frac[0]<=frac[1]<F(99,100))
    print("C3D-4",x["curve",n,q][-1]!=0)
    print("C3D-5",relative[5450,2][0]>6)
    print("C3D-6",p[1]<z[0] or z[1]<p[0])


if __name__=="__main__":
    assert __debug__
    folder=Path(sys.argv[2])
    if sys.argv[1]=="create":
        write_case(folder)
    elif sys.argv[1]=="reduce":
        out=analyze(folder)[0]
        with (folder/"producer.txt").open("w") as f,(folder/"basis.txt").open("w") as b:
            for key,row in out.items():
                print(*key,*row,file=f)
                if key[0]=="basis":
                    print(*key,*row,file=b)
    elif sys.argv[1]=="verify":
        verify(folder)
    else:
        raise ValueError("create, reduce or verify")
