"""Exact compact-group/finite-group controls for site-plane dissemination and bridging."""
from fractions import Fraction as F
from itertools import combinations,product
from math import prod
from functools import reduce
from operator import xor

def gauge_test():
    pts=tuple(product((0,1),repeat=3));axes=tuple(combinations(range(3),2));nf=24
    def bit(x): return pts.index(x)
    def step(x,i):
        v=list(x);v[i]^=1;return tuple(v)
    def index(x,ij):return 3*bit(x)+axes.index(ij)
    generators=[]
    for x in pts:
        for i in range(3):
            g=0
            for j in range(3):
                if i==j:continue
                ij=tuple(sorted((i,j)))
                g^=(1<<index(x,ij))^(1<<index(step(x,j),ij))
            generators.append(g)
    curv={0}
    for g in generators:curv|={v^g for v in curv}
    assert len(curv)==2**14
    # f patterns supported on the three low faces of a template cell.
    # Physical reflection of a pattern flips the transverse face if needed.
    templates=((),((0,1),),((0,1),(0,2)),((0,1),(0,2),(1,2)))
    def counts(labels):
        mult=[0]*nf
        for x,label in zip(pts,labels):
            for i,j in templates[label]:
                k=3-i-j
                # Pull forward the low face to the appropriate high face
                # under the parity transport of that unit block.
                p=step(x,k) if x[k] else x
                mult[index(p,(i,j))]+=1
        return mult
    cache={}
    def partition(labels):
        m=counts(labels); mm=tuple(m)
        if mm in cache:return cache[mm]
        n=sum(m)
        # Original shifted finite Z2 Wilson weight is 2^(-number negative).
        # Each positive tagged plaquette costs 1/2 per copy after activation.
        masks=[sum(1<<i for i,a in enumerate(m) if a==j) for j in (1,2,3,4)]
        total=0
        for c in curv:
            exp=c.bit_count()+n-sum(j*(c&mask).bit_count() for j,mask in enumerate(masks,1))
            total+=1<<(nf+n-exp)
        value=F(total,1<<(nf+n))
        cache[mm]=value
        return value
    z=partition((0,)*8)
    full=[partition((j,)*8)/z for j in range(4)]
    state=771;strict=0
    for trial in range(32):
        labels=[]
        for i in range(8):
            state=(1103515245*state+12345)%(2**31)
            labels.append((state>>15)%4)
        left=(partition(labels)/z)**8;right=prod(full[t] for t in labels)
        assert left<=right
        strict+=left<right
    print('three-dimensional periodic gauge check',len(curv),'center curvatures, mixed chessboard tests',32,'strict',strict)
    print('single-template fully disseminated averages',*(str(a) for a in full))

def offsets():
    axes=tuple(combinations(range(4),2));dims=(4,4,4,4)
    pts=list(product(*(range(n) for n in dims)))
    def adv(x,i):
        t=list(x);t[i]=(t[i]+1)%dims[i];return tuple(t)
    state=177;z={}
    for x in pts:
        for i in range(4):
            state=(state*1103515245+12345)%(2**31);z[x,i]=(state>>19)&1
    masks=[{(0,1)},{(0,1),(2,3)},set(axes)]
    for mask in masks:
        for pert in (0,1):
            faces=[]
            for x in pts:
                for i,j in axes:
                    bit=(i,j) in mask and x[i]==dims[i]-1 and x[j]==dims[j]-1
                    bit^=pert*(z[x,i]^z[adv(x,i),j]^z[adv(x,j),i]^z[x,j])
                    if bit:faces.append((x,i,j))
            low=sum(len(pts)//(dims[i]*dims[j]) for i,j in mask)
            assert len(faces)>=low and (pert or len(faces)==low)
            counts=[]
            for off in product((0,1),repeat=4):
                n=sum(all((x[k]-off[k])%2!=0 for k in range(4) if k not in (i,j)) for x,i,j in faces)
                counts.append(n)
            assert F(sum(counts),16)==F(len(faces),4)
            print('4^4 cochain',len(mask),'marked planes, coboundary',pert,'support',len(faces),'area floor',low,'max interior after translation',max(counts))
if __name__=='__main__':
    gauge_test();offsets()
