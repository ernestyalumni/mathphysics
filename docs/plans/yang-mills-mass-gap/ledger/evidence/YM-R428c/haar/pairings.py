"""Exact Haar pairings on the physical, doubled edges of a periodic cube."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,product
from math import factorial,prod
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"magnetic"))
from response import add,match,reject


def edge(v,a):
    return 3*v+a+1


def ends(e):
    v,a=divmod(abs(e)-1,3)
    return v,v^(1<<a)


FACES=tuple((edge(v,a),edge(v^(1<<a),b),-edge(v^(1<<b),a),-edge(v,b))
            for v in range(8) for a,b in combinations(range(3),2))
LOOPS=tuple((edge(2*j,0),edge(2*j+1,0)) for j in range(4))


def parity(word,merged=False):
    p=0
    for e in word:
        j=abs(e)
        if merged:
            j=edge(min(ends(e)),(j-1)%3)
        p^=1<<(j-1)
    return p


def diagrams(merged=False):
    fs=[parity(w,merged) for w in FACES]
    bs=[parity(w,merged) for w in LOOPS]
    targets=defaultdict(list)
    targets[0].append(-1)
    for j,v in enumerate(bs):
        targets[bs[0]^v].append(j)
    for k in (2,4):
        for ids in combinations_with_replacement(range(24),k):
            p=0
            for i in ids:
                p^=fs[i]
            for j in targets.get(p,()):
                mult=factorial(k)//prod(factorial(z) for z in Counter(ids).values())
                yield j,k,mult,*ids


def paths(no_zero=False):
    port=defaultdict(list)
    for j,w in enumerate(LOOPS):
        b=set(w)
        for i,p in enumerate(FACES):
            f=set(map(abs,p))
            same=b&f
            assert len(same)<=1
            sig=frozenset(b^f)
            if not same or not no_zero:
                port[sig,frozenset()].append((j,i))
            if same:
                port[sig,frozenset(same)].append((j,i))
    for (single,double),pairs in port.items():
        for base,i in pairs:
            if base==0:
                for j,l in pairs:
                    yield j,i,l,len(single),len(double)


def geometry(merged=False,no_zero=False):
    r={}
    for j,k,w,*ids in diagrams(merged):
        add(r,("cell",j,k,*ids),w)
    for j,i,l,a,b in paths(no_zero):
        add(r,("paths",j,i,l,a,b),1)
    return r


def other_geometry(path):
    r={}
    for line in path.read_text().splitlines():
        tag,*z=line.split()
        v=tuple(map(int,z))
        if tag=="cell":
            add(r,(tag,*v[:2],*v[3:]),v[2])
        elif tag=="paths" and len(v)==5:
            add(r,(tag,*v),1)
        else:
            raise ValueError(line)
    return r


def forest(loops):
    colors=list(range(8))
    tree=set()
    for w in loops:
        for e in w:
            a,b=(colors[x] for x in ends(e))
            if a!=b:
                tree.add(abs(e))
                colors=[a if c==b else c for c in colors]
    return tuple(tuple(e for e in w if abs(e) not in tree) for w in loops)


@lru_cache(None)
def pairings(entries):
    if not entries:
        return ((),)
    a,b,s=entries[0]
    rows=[]
    for i,(c,d,t) in enumerate(entries[1:],1):
        if s==t:
            # In the same orientation the two epsilon tensors contribute
            # x_a XOR x_c = x_b XOR x_d = 1 and (-1)^(x_a+x_b).
            tag=((a,c,1),(b,d,1))
        else:
            tag=((a,d,0),(b,c,0))
        rows.extend(tag+v for v in pairings(entries[1:i]+entries[i+1:]))
    return tuple(rows)


def assign(n,pairs):
    # Every binary word index touches two bond endpoints. Sum each
    # connected component after fixing one of its bits to zero.
    adj=[[] for _ in range(n)]
    signs=0
    for rules in pairs:
        for i,j,b in rules:
            adj[i].append((j,b))
            adj[j].append((i,b))
            if b:
                signs^=1<<i
    values=[-1]*n
    ans=1
    for i in range(n):
        if values[i]>=0:
            continue
        values[i]=0
        stack=[i]
        odd=0
        while stack:
            q=stack.pop()
            if (signs>>q)&1:
                odd^=1
                if values[q]:
                    ans=-ans
            for j,b in adj[q]:
                x=values[q]^b
                if values[j]<0:
                    stack.append(j)
                    values[j]=x
                elif values[j]!=x:
                    return 0
        if odd:
            return 0
        ans*=2
    return ans


def integral(loops,k):
    work=defaultdict(list)
    n=empty=0
    for w in loops:
        if not w:
            empty+=1
        for i,e in enumerate(w):
            work[abs(e)].append((n+i,n+((i+1)%len(w)),e>0))
        n+=len(w)
    if any(len(v)%2 for v in work.values()):
        return F(0)
    den=(1<<k)*prod(factorial(1+len(v)//2) for v in work.values())
    num=sum(assign(n,choice) for choice in product(
        *(pairings(tuple(v)) for v in work.values())))
    return F(num*(1<<empty),den)


def rows():
    for idx,(j,k,w,*ids) in enumerate(diagrams()):
        loops=tuple(FACES[i] for i in ids)
        if j>=0:
            loops+=(LOOPS[0],LOOPS[j])
        yield idx,j,k,w,tuple(ids),loops


def write(dst):
    with (dst/"input.txt").open("w") as f,(dst/"producer.txt").open("w") as out:
        for idx,j,k,w,ids,loops in rows():
            reduced=forest(loops)
            print(idx,*(",".join(map(str,u)) or "0" for u in reduced),file=f)
            a=integral(loops,k)
            b=integral(reduced,k)
            assert a==b,(idx,a,b)
            print(idx,a.numerator,a.denominator,file=out)


def answers(path,independent=False,fault=False):
    m={idx:j for idx,j,*_ in rows()}
    out={}
    for line in path.read_text().splitlines():
        idx,a,b=map(int,line.split())
        assert b>0
        t=4 if independent and not fault and m[idx]>=0 else 1
        add(out,idx,F(t*a,b))
    assert set(m)==set(out)
    return out


def verify(dst):
    a=answers(dst/"producer.txt")
    b=answers(dst/"independent.txt",True)
    match(a,b)
    g=other_geometry(dst/"geometry.txt")
    match(geometry(),g)
    sums=Counter()
    count=Counter()
    other=Counter()
    for idx,j,k,w,ids,loops in rows():
        sums[j,k]+=a[idx]*w
        other[j,k]+=b[idx]*g[("cell",j,k,*ids)]
        count[j,k]+=1
    assert sums==other
    assert sums[1,2]==sums[2,2] and sums[1,4]==sums[2,4]
    print("matched",len(a),"diagrams",len(g)-len(a),"paths")
    for k in (2,4):
        for j in range(-1,4):
            print("entry",k,j,count[j,k],sums[j,k])
        for v in (2,0,-2):
            print("mode",k,v,sums[0,k]+v*sums[1,k]+(1 if v else -1)*sums[3,k])
    cells=Counter((j,p,q) for j,_,_,p,q in paths())
    print("channels",sorted(cells.items()))
    d,e,f=(sums[j,4] for j in (0,1,3))
    print("C5a-1",tuple(sums[j,2] for j in range(-1,4))==(6,6,F(1,4),F(1,4),0))
    print("C5a-2",cells==Counter({(0,6,0):16,(0,4,0):8,(0,4,1):8,
                                  (1,4,0):4,(2,4,0):4}))
    print("C5a-3",sums[-1,4]==F(1713,16),d==sums[-1,4])
    print("C5a-4",0<d+2*e+f<160 and 0<d-f<d+2*e+f and
          0<d-2*e+f<d+2*e+f and f>0)
    reject("merged bonds",match,geometry(merged=True),g)
    reject("omitted zero",match,geometry(no_zero=True),g)
    reject("loop scale",match,a,answers(dst/"independent.txt",True,True))
    idx,j,k,w,ids,loops=next(z for z in rows() if z[1]==-1)
    wrong=((-loops[0][0],*loops[0][1:]),*loops[1:])
    reject("orientation",match,{**a,idx:integral(wrong,k)},b)


if __name__=="__main__":
    assert __debug__
    path=Path(sys.argv[2])
    if sys.argv[1]=="write":
        write(path)
    elif sys.argv[1]=="verify":
        verify(path)
    else:
        raise ValueError("write or verify")
