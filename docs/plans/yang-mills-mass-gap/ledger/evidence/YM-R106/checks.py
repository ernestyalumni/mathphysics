"""Exact phase-average controls for positive heat moments."""
from fractions import Fraction as F

# Extremely small but positive phase probability cannot be discarded. One
# finite signed test can average a true violation against a much larger margin.
slow, fast, q = F(9,10), F(2,5), F(3,5)
p=F(1,10**20)
def mixed(n):
    return p*(1-slow)*slow**n+(1-p)*(1-fast)*fast**n
first=next(n for n in range(300) if mixed(n+1)>q*mixed(n))
assert mixed(1)<q*mixed(0) and all(mixed(n+1)<=q*mixed(n) for n in range(first))
assert all(mixed(n+1)>q*mixed(n) for n in range(first,first+20))
print('rare positive-weight phase: first forward ratio above 3/5 at n =',first)
# Uniform characters u in [0,1], weight u on x=1-u/2 vanishes at u=0;
# a separate fixed gapped state survives in every character.
def spread(n):
    def interval_power(k):
        return (1-F(1,2)**(k+1))/F(k+1)
    return 4*(interval_power(n)-2*interval_power(n+1)+interval_power(n+2))
def polynomial_sum(n):
    from math import comb
    return sum(F(comb(n,j),2*(j+3))*(-F(1,2))**j for j in range(n+1))
assert all(spread(n)==polynomial_sum(n) for n in range(35))
assert all(spread(n+1)**2<=spread(n)*spread(n+2) for n in range(45))
for n in (10,100,1000):
    print(f'continuum characters n={n}: n³ D_n = {float(n**3*spread(n)):.7f}')
# Atom of a single character can have no atom in the barycenter, while every
# open neighborhood of an interior point still receives positive weight.
def mass_open(a,b):
    # u>0, x=1-u/2, density with total mass ∫u du.
    l=max(F(0),2*(1-b)); r=min(F(1),2*(1-a))
    return max(F(0),(r*r-l*l)/2) if r>l else F(0)
for power in range(3,10):
    r=F(1,2**power)
    assert mass_open(F(3,4)-r,F(3,4)+r)>0
assert mass_open(F(3,4),F(3,4))==0
print('every tested open neighborhood of 3/4 has weight; its singleton has none')
