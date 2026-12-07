"""Outward integral bounds for indistinguishable local readings of cyclic 4D scalar fields."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import permutations
from functools import lru_cache
getcontext().prec=22

def outer(x):
    return F(x.next_minus()),F(x.next_plus())

def add(a,b): return a[0]+b[0],a[1]+b[1]
def neg(a): return -a[1],-a[0]
def mul(a,b):
    p=[x*y for x in a for y in b]
    return min(p),max(p)
def div(a,b):
    assert b[0]*b[1]>0
    return mul(a,(1/b[1],1/b[0]))
one=(F(1),F(1));zero=(F(0),F(0))
@lru_cache(None)
def reading(r,m4):
    # r²4π² C_m(r) = ∫exp(-sqrt((mr)^2+v²))dv.
    # m^4 is an integer. Decimal's elementary sqrt and exp are correctly rounded.
    if m4==0: return one
    msqlo,msqhi=outer(D(m4).sqrt())
    A,N=28,4096
    total=zero
    # The dyadic nodes here are represented exactly in the Decimal context.
    for j in range(N+1):
        v=F(A*j,N)
        a=msqlo*r*r+v*v; b=msqhi*r*r+v*v
        def kernel(x, lower):
            xx=D(x.numerator)/D(x.denominator)
            xx=xx.next_plus() if lower else xx.next_minus()
            root=xx.sqrt()
            root=root.next_plus() if lower else root.next_minus()
            val=(-root).exp()
            return outer(val)[0 if lower else 1]
        if j: total=add(total,(kernel(b,True),0))
        if j<N: total=add(total,(0,kernel(a,False)))
    return add(mul(total,(F(A,N),F(A,N))),(0,outer((-D(A)).exp())[1]))

def det(columns):
    total=zero
    for order in permutations(range(3)):
        term=one
        for i,j in enumerate(order): term=mul(term,columns[i][j])
        inversions=sum(a>b for i,a in enumerate(order) for b in order[i+1:])
        total=add(total,neg(term) if inversions%2 else term)
    return total

def point(m4): return [one,reading(1,m4),reading(2,m4)]
basis=[point(m**4) for m in (1,2,4)]
fixed=det(basis)
assert fixed[0]*fixed[1]>0
changed=[point(x) for x in (3**4,5**4,0,3**4+5**4)]
diff=[add(add(a,b),neg(add(c,d))) for a,b,c,d in zip(*changed)]
eta=F(1,1000)
baseline=(1-2*eta)/3
print('generalized free scalar, gaps 1 and 0; equal readings at distances 1 and 2')
for i in range(3):
    replacement=basis[:];replacement[i]=diff
    coeff=div(det(replacement),fixed)
    value=add((baseline,baseline),mul((eta,eta),coeff))
    lo=value[0]*10000; hi=value[1]*10000
    a=lo.numerator//lo.denominator; b=-(-hi.numerator//hi.denominator)
    print(f'alternative basis weight {i+1} in [{a}/10000,{b}/10000]')
    assert value[0]>F(1,4)
assert 3**4+5**4==706
print('both models have five visible independent scalars and equal sum of fourth powers of mass')
# The short circle can pass a quadratic gap test at a deliberately false rate.
q,x,n=F(3,4),F(9,10),3
M=2*(n+1)
def thermal(k): return (x**k+x**(M-k))/(1+x**M)
finite=q*thermal(n)-(q+1)*thermal(n+1)+thermal(n+2)
vac=x**n*(q-x)*(1-x)
assert vac<0<finite
print('two-level control: vacuum quadratic',vac,'thermal quadratic',finite)
