"""Compare all four seed-aspect formulas to direct integer graph determinants."""
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'YM-R83c'))
from projective_checks import cochains,det,gram
from center_response import S,PI,exp_i,scale,mul,inv
from critical_products import evaluate


def periodic_prime(ext):
    vs=list(product(*(range(x) for x in ext)))
    idx={p:i for i,p in enumerate(vs)}
    rows=[]
    for p in vs:
        for i in range(len(ext)):
            q=list(p);q[i]=(q[i]+1)%ext[i];z=idx[tuple(q)]
            rows.append({idx[p]:1,z:-1})
    lap=gram(rows,len(vs))
    return len(vs)*det([row[1:] for row in lap[1:]])


def encloses(iv,x):
    assert iv[0] <= S*x <= iv[1]


if __name__=='__main__':
    ext=(4,4,4,2);volume=prod(ext)
    prim=periodic_prime(ext)
    time=cochains(ext,(0,0,0,1))
    h,*coeff=evaluate(4)
    encloses(mul(PI,exp_i(scale(h,2))),F(volume,2)**3*F(time,prim)**6/2**9)
    print('full cover offset: direct untwisted cofactor and separate temporal-twist determinant agree')
    for i in range(3):
        b=tuple([1]*(i+1)+[0]*(2-i))
        den=time*cochains(ext,b+(0,))*cochains(ext,b+(1,))
        encloses(mul(mul(coeff[i],coeff[i]),inv(PI)),F(2**11*prim**6,volume**3*den**2))
        print('absolute amplitude',i+1,'agrees after squaring against exact scalar graph determinants')
