from fractions import Fraction as F

def rat(x):
    return f"{x.numerator}/{x.denominator}"

def shell(x):
    return F(1,2) <= x <= F(2,3)

z = F(7,12)
lam = [(F(1),F(1)), (F(1,4),F(2)), (z,F(1,4096))]
# 64(z-1)^2(z-1/4)^2 = 4-40z+132z^2-160z^3+64z^4
coef = list(map(F,(4,-40,132,-160,64)))

for n in range(2,9):
    moments = [sum(w*x**k for x,w in lam) for k in range(5)]
    true = sum(w*x**n for x,w in lam if shell(x))
    scale = F(2,3)**n
    bound = scale*sum(a*m for a,m in zip(coef,moments))
    slack = bound-true
    inflation = scale*sum(map(abs,coef))
    broad = bound+inflation*F(1,2**20)
    narrow = bound+inflation*F(1,2**40)
    assert true <= bound <= narrow < broad
    print("FILTER",n,rat(true),rat(bound),rat(slack),rat(broad),rat(narrow))

    N = 2*n+1
    xs = ([F(j,12*(n+1)) for j in range(1,n+1)] +
          [1+F(j,n+1) for j in range(n+1)])
    w = F(1,N)
    L = []
    for i,x in enumerate(xs):                 # Vandermonde/Lagrange interpolation
        v = F(1)
        for j,y in enumerate(xs):
            if i != j:
                v *= (z-y)/(x-y)
        L.append(v)
    epsilon = min(w/v for v in L if v > 0)/2
    remaining = [w-epsilon*v for v in L]
    ok = epsilon > 0 and min(remaining) > 0 and all(
        sum(r*x**k for x,r in zip(xs,remaining))+epsilon*z**k
        == w*sum(x**k for x in xs)
        for k in range(N))
    assert ok
    print("HIDDEN",n,rat(epsilon),rat(epsilon*z**n),rat(min(remaining)))

    if n >= 3:
        bad = [(z,F(1)),(F(2),F(1))]
        invalid = sum(a*(1-x) for x,a in bad)
        true = sum(a*x**n for x,a in bad if shell(x))
        assert invalid < 0 < true
        print("INVALID",n,rat(invalid),rat(true))
