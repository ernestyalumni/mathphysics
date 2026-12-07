"""Independent configuration-basis partition traces and integer all-period comparisons."""
from collections import Counter
from pathlib import Path
from math import ceil,log
import re,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'YM-R87'))
from orbits import lattice

def walsh(values):
    a=np.array(values,dtype=object)
    h=1
    while h<len(a):
        ab=a.reshape((-1,2,h))
        left=ab[:,0].copy(); right=ab[:,1].copy()
        ab[:,0]=left+right
        ab[:,1]=left-right
        h*=2
    return a

def raw_traces(data,weights):
    sites,reps,gauge,spatial,_=data
    edges=3*sites
    reps=np.array(reps,dtype=np.uint32)
    hist=np.zeros((len(reps),edges+1),dtype=np.uint16)
    lookup=np.array([i.bit_count() for i in range(65536)],dtype=np.uint8)
    index=np.arange(len(reps))
    for g in gauge:
        mask=reps^g
        orders=lookup[mask&65535]+lookup[mask>>16]
        hist[index,orders]+=1
    assert np.all(hist.sum(axis=1)==len(gauge))
    z={}
    for s in weights:
        powers=[s**(edges-j) for j in range(edges+1)]
        mag=np.array([powers[j] for j in spatial],dtype=object)
        rows=hist.astype(object)@np.array(powers,dtype=object)
        corr=walsh(walsh(mag)**2)
        assert all(int(x)%len(reps)==0 for x in corr)
        corr//=len(reps)
        z[s]=(2**edges*int(rows[0])*sum(mag),
              2**(2*edges)*sum(corr*rows**2))
    return z

def sufficient(b,c,h,k):
    # b,c are enclosures for r times 1e12. h is the upper bound on u_C(k) times 1e12.
    scale=10**12
    def holds(m):
        return b**m * scale > h * c**(m-k)*scale**k
    guess=max(k,ceil(log((h/scale)/(c/scale)**k)/log(b/c)))
    while not holds(guess):guess+=1
    while guess>k and holds(guess-1):guess-=1
    return guess

def main():
    directory=Path(__file__).resolve().parent
    evidence=Path(sys.argv[1]).read_text()
    weights=[2,3,4,5,8]
    zb=raw_traces(lattice((1,2,2)),weights)
    zc=raw_traces(lattice((2,2,2)),weights)
    rx=r's=(\d+) lx=(\d+) z1=(\d+) z2=(\d+) u1_upper_x1e12=(\d+) u2_upper_x1e12=(\d+)'
    rows={(int(s),int(l)):(int(z1),int(z2),int(u1),int(u2)) for s,l,z1,z2,u1,u2 in re.findall(rx,evidence)}
    assert len(rows)==10
    for s in weights:
        b1,b2=zb[s];c1,c2=zc[s]
        assert (b1,b2)==rows[s,1][:2] and (c1,c2)==rows[s,2][:2]
        x=b2*b2*c1*c1; y=b1**4*c2
        sign=(x>y)-(x<y)
        assert f"s={s} D1_sign="+{-1:"Less",0:"Equal",1:"Greater"}[sign] in evidence
        line=(directory.parent/'YM-R87'/f's{s}.txt').read_text()
        b=int(re.search(r'small_ratio_lower_x1e12=(\d+)',line)[1])
        c=int(re.search(r'large_full_ratio_upper_x1e12=(\d+)',line)[1])
        _,_,u1,u2=rows[s,2]
        cuts=[sufficient(b,c,h,k) for h,k in [(u1,1),(u2,2)]]
        print(f"s={s} direct-orbit and cycle traces identical, D1 sign {sign:+d}, D1 {log(x/y):.12g}, all m >= {min(cuts)} negative (one/two-moment cuts {cuts})")
if __name__=='__main__':main()
