"""Physical counts by degree and flux, using rooted overlap inclusion-exclusion."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
from pathlib import Path
from struct import Struct
import sys

SIDES=(4,6,8,10,12,14)
DEGS=(4,6,8,10,12)
FLUX=range(8)


def quot(x,k):
    t,r=divmod(x,k)
    if r:
        raise ValueError(("indivisible",x,k))
    return t


def require(ok,reason):
    if not ok:
        raise ValueError(reason)


def decode(L,edges):
    mask=0
    vertices=set()
    p=0
    for e,i in Counter(edges).items():
        x,a=divmod(e,3)
        assert 0<=x<L**3
        step=L**a
        last=x//step%L==L-1
        y=x+step*(1-L*last)
        vertices.update((x,y))
        mask^=(i%2*last)<<a
        p+=16**(i-1)
    return mask,p,frozenset(vertices)


def parse(path):
    w={}
    r={}
    k=defaultdict(list)
    short={}
    for line in path.read_text().splitlines():
        tag,*raw=line.split()
        L,n,f,*x=map(int,raw)
        assert L in SIDES and n in DEGS and f in FLUX
        if tag=="w":
            assert (L,n,f) not in w and len(x)==1
            w[L,n,f]=x[0]
        elif tag=="r":
            v,p,num,d=x
            key=(L,n,f,v,p)
            assert key not in r and 0<num<=d and 4<=v<=n
            assert sum((p//(16**a))%16*(a+1) for a in range(n))==n
            if n<=8:
                assert key not in short
                short[key]=[0,0]
            r[key]=num,d
        else:
            assert tag=="k" and n<=8
            v,p,d,*edges=x
            j,a,vs=decode(L,edges)
            require(j==f and a==p and len(vs)==v and 0 in vs,"seam or profile")
            assert len(edges)==n and edges==sorted(edges)
            c=short[L,n,f,v,p]
            c[0]+=1
            c[1]+=d
            k[L,n].append((f,d,vs))
    require(set(w)==set(product(SIDES,DEGS,FLUX)),"walk coverage")
    require(all(tuple(x)==r[key] for key,x in short.items()),"short rank")
    return w,r,k


def hashfile(path):
    h=sha256()
    with path.open("rb") as a:
        for part in iter(lambda:a.read(1<<20),b""):
            h.update(part)
    return h.hexdigest()


def compare_acquisitions(root):
    ref=(root/"desktop.txt").read_bytes()
    for device in ["laptop","mac"]:
        require((root/(device+".txt")).read_bytes()==ref,device+" rank table")
    h=hashfile(root/"desktop.bin")
    for device in ["desktop","laptop","mac"]:
        j=(root/(device+".digest")).read_text().split()
        require(len(j)==1 and j[0]==h,device+" canonical stream")
    return h


def check_stream(path,r):
    # Header, key order and per-class totals checked after hashing.
    maxima={}
    total=0
    with path.open("rb") as a:
        for L,n in product(SIDES,DEGS):
            block=Struct("<BBBB"+"H"*n+"I")
            m=sum(v[0] for k,v in r.items() if k[:2]==(L,n))
            left=m
            prev=None
            mx=0
            observed=defaultdict(lambda:[0,0])
            while left:
                take=min(left,65536)
                z=a.read(take*block.size)
                require(len(z)==take*block.size,"short stream")
                for v in block.iter_unpack(z):
                    assert v[:2]==(L,n)
                    key=v[4:-1]
                    assert prev is None or prev<key
                    assert key[-1]<3*L**3 and tuple(sorted(key))==key
                    prev=key
                    mx=max(mx,v[-1])
                    b=observed[v[2:4]]
                    b[0]+=1
                    b[1]+=v[-1]
                left-=take
            expected=defaultdict(lambda:[0,0])
            for k,(cnt,d) in r.items():
                if k[:2]==(L,n):
                    q=expected[k[2:4]]
                    q[0]+=cnt
                    q[1]+=d
            require(observed==expected,"binary aggregates")
            maxima[L,n]=mx
            total+=m
        require(not a.read(1),"extra stream")
    return total,maxima


def conv(x,y):
    return [sum(x[f^j]*y[j] for j in FLUX) for f in FLUX]


def major(L,w,oriented=2):
    D={0:[1]+[0]*7}
    for n in DEGS:
        y=[0]*8
        for j in DEGS:
            if n-j in D:
                c=conv([w[L,j,f] for f in FLUX],D[n-j])
                for f in FLUX:
                    y[f]+=L**3*c[f]
        D[n]=[quot(q,oriented*n) for q in y]
    return D


def connected(L,r):
    C={n:[0]*8 for n in (0,*DEGS)}
    for (l,n,f,v,_),(num,d) in r.items():
        if l==L:
            assert quot(num*L**3,v)>0
            C[n][f]+=quot(d*L**3,v)
    return C


def exclude(L,n,m,k):
    # Multiply rooted pairs by volume and divide by common-vertex count.
    x=Counter()
    for f,d,s in k[L,n]:
        for g,e,t in k[L,m]:
            x[f^g,len(s&t)]+=d*e
    return [quot(L**3*sum(x[f,j]*(840//j) for j in range(1,9)),840) for f in FLUX]


@lru_cache(None)
def shift(L,x,y):
    return sum((x//(L**a)+y//(L**a))%L*L**a for a in range(3))


def triple_contacts(L,k):
    # The simple length-four cycles are determined by their four vertices.
    root=k[L,4]
    assert all(d==1 and len(s)==4 for f,d,s in root)
    assert len(root)==len({s for f,d,s in root})
    chain,triangle=Counter(),Counter()
    for f,_,s in root:
        touch={(g,frozenset(shift(L,x,y) for y in t)) for x in s for g,_,t in root}
        for (a,u),(b,v) in product(touch,repeat=2):
            z=f^a^b
            chain[z]+=1
            if not u.isdisjoint(v):
                triangle[z]+=1
    return [quot(L**3*(3*chain[f]-triangle[f]),4) for f in FLUX]


def solve(L,w,r,k):
    C=connected(L,r)
    D=major(L,w)
    pairs={n:[0]*8 for n in (0,*DEGS)}
    triple={n:[0]*8 for n in (0,*DEGS)}
    overlap={}
    for n in (4,6,8):
        for m in (4,6,8):
            if n>m or n+m>12:
                continue
            prod=conv(C[n],C[m])
            overlap[n,m]=exclude(L,n,m,k)
            for f in FLUX:
                pairs[n+m][f]+=(1+(m!=n))*(prod[f]-overlap[n,m][f])
    raw=conv(conv(C[4],C[4]),C[4])
    single=conv(overlap[4,4],C[4])
    correction=triple_contacts(L,k)
    for f in FLUX:
        triple[12][f]=raw[f]-3*single[f]+correction[f]
    for n in (0,*DEGS):
        for f in FLUX:
            a,b,c=C[n][f],pairs[n][f],triple[n][f]
            total=int(n==f==0)+a+quot(b,2)+quot(c,6)
            assert min(a,b,c)>=0 and total<=D[n][f]
            yield ("a",L,n,f,a,b,c,total,D[n][f])


def create(root):
    compare_acquisitions(root)
    w,r,k=parse(root/"desktop.txt")
    for L in SIDES:
        for row in solve(L,w,r,k):
            print(*row)


def validate_rows(rows):
    out={}
    for row in rows:
        tag,L,n,f,c,p,t,R,D=row
        key=(L,n,f)
        require(tag=="a" and key not in out,"duplicate tag")
        require(R==int(n==f==0)+c+quot(p,2)+quot(t,6),"factorials")
        require(0<=R<=D,"upper")
        out[key]=(c,p,t,R,D)
    require(set(out)==set(product(SIDES,(0,*DEGS),FLUX)),"rank coverage")
    return out


def read(path):
    for line in path.read_text().splitlines():
        tag,*v=line.split()
        yield (tag,*map(int,v))


def negative(w,r,k,cases):
    def reject(name,func,*args):
        try:
            func(*args)
        except ValueError:
            print("rejected",name)
        else:
            raise AssertionError(name)
    def equal(x,y):
        require(x==y,"mismatch")
    side=4
    seam=next(x for x in k[side,4] if x[0]==1)
    reject("lost seam",equal,seam,(0,*seam[1:]))
    group=next(key for key,(m,d) in r.items() if key[:2]==(side,8) and d>m)
    bad={**r,group:(r[group][0],r[group][0])}
    reject("missing multiplicity",equal,connected(side,r),connected(side,bad))
    def guard(w,orient=2):
        x=major(14,w,orient)
        for n in DEGS:
            for f in FLUX:
                equal(cases[14,n,f][-1],x[n][f])
    reject("orientation",guard,w,1)
    # A one-edge tail followed by a square and the inverse tail
    # would add false closed words at n=6 without the seam check.
    bad={**w,(14,6,0):w[14,6,0]+24*4}
    reject("cyclic closure",guard,bad)
    x=cases[14,8,0]
    reject("vertex exclusion",equal,x[1],cases[14,4,0][0]**2)
    reject("factorial",equal,x[3],x[0]+x[1])
    reject("triple factorial",equal,cases[14,12,0][2],cases[14,12,0][2]//6)


def verify(root):
    h=compare_acquisitions(root)
    w,r,k=parse(root/"desktop.txt")
    count,mx=check_stream(root/"desktop.bin",r)
    a=validate_rows(read(root/"producer.txt"))
    b=validate_rows(read(root/"independent.txt"))
    require(a==b,"independent rank tables")
    c=validate_rows(row for L in SIDES for row in solve(L,w,r,k))
    require(c==a,"replay")
    print("canonical sha256",h)
    print("keys",count,"walk rows",len(w),"connected groups",len(r),
          "rooted short rows",sum(len(z) for z in k.values()),"comparisons",len(a))
    tests=[True]*6
    totals={}
    for L in SIDES:
        for n in DEGS:
            C,P,T,R,D=tot=[sum(a[L,n,f][i] for f in FLUX) for i in range(5)]
            totals[L,n]=tot
            walks=sum(w[L,n,f] for f in FLUX)
            print("L",L,"n",n,"walks",walks,"connected",C,"pairs",P,
                  "triples",T,"R",R,"D",D,"max",mx[L,n])
            if n in (4,6):
                tests[0]&=(R==D)
            if n==8:
                tests[0]&=(R<D)
            if n==4:
                tests[1]&=(a[L,4,0][3]==3*L**3 and all(
                    a[L,4,f][3]==(L**2 if L==4 and f in (1,2,4) else 0)
                    for f in range(1,8)))
            if n==6 and L>=8:
                tests[1]&=(R==a[L,6,0][3]==22*L**3)
            for f in FLUX:
                size=f.bit_count()
                if n<size*L:
                    tests[2]&=(a[L,n,f][3]==0)
                if n==size*L:
                    tests[2]&=(a[L,n,f][3]>0)
                if L==4 or n==L:
                    print("sector",L,n,f,*a[L,n,f])
            ref={(14,4):24,(14,6):264,(14,8):4584,(10,10):88566,(10,12):1752096}
            if (L,n) in ref:
                tests[3]&=(walks==ref[L,n])
        tests[4]&=(mx[L,8]>1 and mx[L,12]>2)
    R,D=totals[14,12][-2:]
    tests[5]=(20*D<21*R)
    print("rank ratio",F(D,R),"predictions",*map(int,tests))
    negative(w,r,k,a)


if __name__=="__main__":
    assert __debug__
    action,dst=sys.argv[1:]
    {"create":create,"verify":verify}[action](Path(dst))
