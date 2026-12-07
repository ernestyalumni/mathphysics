"""Relative-exp arithmetic enclosure for the higher-precision one-cell tiles."""
import os
os.environ['YM_HAAR_BITS']='52'
os.environ['YM_HAAR_GRID_BITS']='15'
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'YM-R83e'))
from finite_controls import read_case
from finite_results import error,expo,jnorm,show
from haar_nodes import Q,GRID

def enclosure(path):
    n,b,rr,zz,vals=read_case(path)
    assert 0<b<=6 and n<=46 and Q==2**52 and GRID==2**15
    assert max(len(rr),len(zz))<=24
    # Each positive exp and positive mixture is log-Lipschitz on its domain.
    eta=F(5000,Q)+F(2,GRID**2)
    fac=expo(eta)[1]
    additive=F(512,Q)
    poly=error(n,b)
    return b,[(max(F(0),(v-additive)/fac-poly),(v+additive)*fac+poly) for v in vals]
def report(path):
    b,ii=enclosure(path)
    lo,hi=jnorm(b)
    zz=[(a/hi**3,z/lo**3) for a,z in ii]
    rr=[(a/ii[0][1],z/ii[0][0]) for a,z in ii]
    assert all(a>0 for a,z in ii)
    assert all(rr[i][0]>rr[i+1][1] for i in (0,1,2))
    assert rr[2][0]>rr[1][1]**2 and rr[4][1]<rr[1][0]**2
    print('beta',b)
    for s,ab in enumerate(ii):
        print('pattern',s,'I',show(ab,15),'Z',show(zz[s],10),'r',show(rr[s] if s else (F(1),F(1)),10))
    single=tuple(64*x for x in zz[1])
    fac=expo(2*b)
    double=32*fac[0]*zz[4][0],32*fac[1]*zz[4][1]
    rel=(double[1]-double[0])/double[0]
    print('64 Z1',show(single,9),'32 exp(2 beta) Z_D',show(double,9),'rank-four relative width',show((rel,rel),8))
    return ii
if __name__=='__main__':
    for a in sys.argv[1:]:
        ii=report(Path(a))
        if Path(a).name=='pilot':
            ref=((356827054572,356827055243),(305529426466,305529427136),(265826897506,265826898177),(234644875374,234644876045),(261224504229,261224504899))
            for (a,b),(l,h) in zip(ii,ref):
                assert a<=F(l,10**12) and F(h,10**12)<=b
            print('52-bit control contains all five independent exact-tensor intervals')
