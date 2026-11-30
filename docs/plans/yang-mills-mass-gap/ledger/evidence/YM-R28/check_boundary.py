"""Contract a four-dimensional Z2 control and independently integrate its boundary responses."""
import itertools
import math
from fractions import Fraction as Q

import numpy as np
from numpy.polynomial.legendre import leggauss


def bridge_response(b,beta,outer,order):
    x,y,u,v = outer
    # Interior spins stay fixed as the two boundary actions change.
    interior = np.array(list(itertools.product((-1,1),repeat=b-1)))
    bulk = beta*(interior[:,:-1]*interior[:,1:]).sum(axis=1)
    first,last = interior[:,0],interior[:,-1]
    left,right = beta*(u-x)*first,beta*(v-y)*last
    nodes,weights = leggauss(order)
    total = 0.
    for s,ws in zip((nodes+1)/2,weights/2):
        for t,wt in zip((nodes+1)/2,weights/2):
            energy = bulk + beta*((1-s)*x+s*u)*first + beta*((1-t)*y+t*v)*last
            law = np.exp(energy-energy.max())
            law /= law.sum()
            cov = law @ (left*right) - (law@left)*(law@right)
            total += ws*wt*cov
    return total


def exact_pair_test(p,x,y):
    n = len(p)
    two = sum(p[i]*p[j]*(x[i]-x[j])*(y[i]-y[j]) for i,j in itertools.product(range(n),repeat=2))
    cov = sum(w*a*b for w,a,b in zip(p,x,y))-sum(w*a for w,a in zip(p,x))*sum(w*b for w,b in zip(p,y))
    assert two==2*cov
    return two


def check(b,r):
    z = r**b
    beta = math.atanh(r)
    listed = []
    err = 0.
    for ends in itertools.product((-1,1),repeat=4):
        x,y,u,v = ends
        a = (1+z*x*y)*(1+z*u*v)
        d = (1+z*x*v)*(1+z*u*y)
        prob = a*a/(16*(1+z*z)**2)
        ell = math.log(a/d)
        # Two orders independently exercise the mixed derivative and its orientation.
        for order in (12,20):
            err = max(err,abs(bridge_response(b,beta,ends,order)-ell))
        listed.append((prob,a,d,ell))
    assert err < 2e-11
    assert sum(t[0] for t in listed)==1
    defect = Q(0)
    linear,quadratic = [],[]
    for triple in itertools.product(listed,repeat=3):
        prob = math.prod(i[0] for i in triple)
        a = math.prod(i[1] for i in triple)
        d = math.prod(i[2] for i in triple)
        ell = sum(i[3] for i in triple)
        defect += prob*(a-d)**2/(a*a+d*d)
        linear.append(float(prob)*ell/2)
        quadratic.append(float(prob)*ell*ell/2)
    single_purity = (1+r**(4*b))/(1+r**(2*b))**2
    assert defect == 1-single_purity**3
    u,v = math.fsum(linear),math.fsum(quadratic)
    assert float(defect) <= u+1e-14 and float(defect) <= v+1e-14
    return -math.log(1-defect),float(defect),u,v,err


if __name__=="__main__":
    p = [Q(1,6),Q(1,3),Q(1,2)]
    pos = exact_pair_test(p,[-2,1,3],[-1,2,4])
    neg = exact_pair_test(p,[-2,1,3],[1,-2,-4])
    assert pos*neg<0
    assert exact_pair_test(p,[0]*3,[-1,2,4])==0
    # At one step K(x,y)=exp(beta*x*y), so the cross ratio is nontrivial
    # with no random interiors. Ignoring the mixed endpoint term would give zero.
    assert (1*1+(-1)*(-1)-1*(-1)-(-1)*1)==4
    print("b\tr\tcost\tdefect\tlinear_upper\tquadratic_upper\tmax_quad_error\twide_seed\tlinear_pass\tquadratic_pass")
    target = -math.expm1(-1/45)
    for b in (2,3,4):
        for r in (Q(3,5),Q(1,3)):
            cost,defect,u,v,err=check(b,r)
            print(b,r,f"{cost:.10f}",f"{defect:.10f}",f"{u:.10f}",f"{v:.10f}",
                  f"{err:.2e}",cost<=1/45,u<=target,v<=target,sep="\t")
