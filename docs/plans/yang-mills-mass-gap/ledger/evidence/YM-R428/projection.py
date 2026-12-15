"""YM-R428. Time extent one with a compression only of the state space."""
import json
import math
from pathlib import Path
import sys
import numpy as np
from scipy.special import spherical_in, logsumexp
from numpy.polynomial import Legendre
from hot import site, stack, turn, row

def scan():
    for b in [.1,.6,1.2,1.4,1.6,2.]:
        f=Legendre([(2*i+1)*spherical_in(i,b) for i in range(4)])
        points=[-1.,1.]+[r.real for r in f.deriv().roots() if r.imag==0 and abs(r.real)<1]
        kmin=min(f(t) for t in points)
        init=site(b,3)
        small=np.linalg.eigvalsh(row(init)[0])
        for D in [9,16]:
            state=init
            for L in [2,4,8,16,32,64]:
                if L>2:
                    half,_=stack(turn(state),D)
                    state=turn(half)
                m,_,c=row(state)
                ev=np.linalg.eigvalsh((m+m.T)/2)
                asym=np.linalg.norm(m-m.T)/np.linalg.norm(m)
                total=logsumexp(L*np.log(abs(small[small!=0])))
                print(json.dumps(dict(b=b,D=D,L=L,log_total=total,log_scale=c,
                                      spec=ev.tolist(),asym=asym,kmin=kmin),
                                 allow_nan=False),flush=True)

def reduce(path,ref):
    prior=np.genfromtxt(ref,names=True,delimiter=",")
    data={}
    for line in Path(path).read_text().splitlines():
        a=json.loads(line)
        key=a["b"],a["D"],a["L"]
        assert key not in data
        data[key]=a
    assert len(data)==72
    values={}
    for b in [.1,.6,1.2,1.4,1.6,2.]:
        for d in [9,16]:
            small=data[b,d,2]
            assert np.allclose(small['spec'],data[b,9,2]['spec'],rtol=0,atol=1e-10)
            for L in [2,4,8,16,32,64]:
                a=data[b,d,L]
                s=np.sort(abs(np.array(a["spec"])))[::-1]
                assert len(s)>=2 and np.isfinite(s).all() and a["asym"]<=1e-8
                assert a["kmin"]<0 or min(a["spec"])>=-1e-8*s[0]
                total=math.fsum((x*math.exp(small["log_scale"]))**L for x in small["spec"])
                assert abs(math.log(total)-a["log_total"])<1e-8
                v=(s*math.exp(a["log_scale"]))**2/total
                rem=1.-math.fsum(v)
                assert rem>=-1e-9
                rem=max(0.,rem)
                est=.5*math.log(v[0]/v[1])
                lo=max(0.,.5*math.log(v[0]/(v[1]+rem)))
                hi=.5*math.log((v[0]+rem)/v[1])
                purity=math.fsum(v*v)
                if L==2:
                    idx=(prior["beta"]==b)&(prior["ell"]==3)&(prior["D"]==d)&(prior["L"]==L)
                    r=prior[idx][0]
                    assert rem<=1e-9 and abs(est-math.log(r['e']/r['o']))<2e-8
                values[b,d,L]=rem,est,lo,hi,purity
                print(b,d,L,rem,est,lo,hi,purity)
    for b in [.1,.6,1.2,1.4,1.6,2.]:
        for d in [9,16]:
            print("positive",b,d,[L for L in [2,4,8,16,32,64] if values[b,d,L][2]>0])
    r,_,l,_,_=values[.1,16,4]
    print("S1",l>0 and r<.01)
    r,_,l,_,_=values[2.,16,32]
    print("S2",l==0 or r>.1)
    _,_,l,u,_=values[1.4,16,32]
    print("S3",l==0 or u-l>.05)

if __name__=="__main__":
    if sys.argv[1]=="scan":
        scan()
    else:
        reduce(sys.argv[1],sys.argv[2])

