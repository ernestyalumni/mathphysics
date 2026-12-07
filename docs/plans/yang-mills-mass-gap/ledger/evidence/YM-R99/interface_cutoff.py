"""Exact checks for a normalized Wilson temporal-interface truncation."""
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial

from seam_readout import elements, inverse, mul, trace


def exp_bounds(x, order=80):
    assert x>=0
    low=sum(x**j/factorial(j) for j in range(order+1))
    tail=x**(order+1)/factorial(order+1)/(1-x/(order+2))
    return low,low+tail


def spin_terms(x, last):
    # At b=2 the coefficient multiplying chi_d is d*I_d(2).
    values=[]
    chi_prev,chi=0,F(1)
    for d in range(1,last+1):
        order=24
        partial=sum(F(1,factorial(k)*factorial(k+d)) for k in range(order+1))
        tail=F(1,factorial(order+1)*factorial(order+1+d))/(1-F(1,(order+2)*(order+2+d)))
        values.append((d*chi*partial, abs(d*chi)*tail))
        chi_prev,chi=chi,2*x*chi-chi_prev
    return values


def character_projection():
    D=24
    eps=exp_bounds(F(4))[1]/2**D
    ratios=[]
    for x in (F(-1),F(-2,3),F(1,2)):
        lo,hi=exp_bounds(2*(1+x))
        zlo,zhi=exp_bounds(F(2))
        full_lo,full_hi=lo/zhi,hi/zlo
        terms=spin_terms(x,32)
        low=sum(v for v,_ in terms[:D])
        err=sum(e for _,e in terms[:D])
        high=sum(abs(v)+e for v,e in terms[D:])
        assert low-err>0
        assert (1-eps)*full_hi <= low-err <= low+err <= (1+eps)*full_lo
        assert high/full_lo < eps
        if x==-1:
            assert sum(abs(v) for v,_ in terms[:D])/full_hi > 54
        ratios.append(((low+err)/full_lo,high/full_lo))
    grouped=F(0)
    for flags in product((0,1),repeat=3):
        if any(flags):
            r=F(1)
            for j,flag in enumerate(flags):
                r*=ratios[j][flag]
            grouped+=r
    assert grouped <= (1+2*eps)**3-(1+eps)**3
    print('SU2 b=2, D=24: grouped high-label partial upper', float(grouped),
          'local rigorous relative envelope',float(eps))


def adjacent_cuts():
    x,y=F(1,2),F(3,7)
    eps=(x-y)/(1-x)
    for fixed in (None,(1,-1)):
        pairs=[]
        for s in product((-1,1),repeat=5):
            if fixed and (s[0],s[4])!=fixed:
                continue
            full,cut=F(1),F(1)
            for i in range(5):
                face=s[i]*s[(i+1)%5]
                full*=1+x*face
                cut*=1+(y if i in (0,1) else x)*face
            # Mark explicitly crosses both adjacent interfaces at 0 and 1.
            pairs.append((full,cut,F(s[0]*s[1]+s[1]*s[2],2)))
        Z,Zcut=map(sum,zip(*[(p,q) for p,q,_ in pairs]))
        tv=sum(abs(p/Z-q/Zcut) for p,q,_ in pairs)/2
        mark=sum((p/Z-q/Zcut)*f for p,q,f in pairs)
        # M=2, so the sharp likelihood bound in (2) reduces exactly to eps.
        assert 0<tv<=eps and 0<abs(mark)<=2*tv
        print('adjacent cuts',fixed,'TV',tv,'crossing mark change',mark)


def magnetic_test():
    # Q8 in fundamental SU2, one spatial site with three noncommuting links;
    # b=log 4, L(U)^2=4^(-V(U)). All values and convolution are rational.
    def potential(a):
        return sum(1-trace(mul(mul(a[i],a[j]),mul(inverse(a[i]),inverse(a[j]))))
                   for i,j in combinations(range(3),2))
    def tilted(x):
        mass=total=F(0)
        for y in product(elements,repeat=3):
            k=F(4)**sum(trace(mul(xi,inverse(yi))) for xi,yi in zip(x,y))
            mass+=k*F(4)**(-potential(y))
            total+=k
        return mass/total
    aligned,frustrated=tilted((1,1,1)),tilted((2,3,4))
    assert aligned>frustrated>0
    print('finite Q8 transfer TL/L',aligned,frustrated)


if __name__=='__main__':
    character_projection()
    adjacent_cuts()
    magnetic_test()
    print('PASS')
