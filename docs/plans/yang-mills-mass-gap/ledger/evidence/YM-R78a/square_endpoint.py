"""Endpoint enclosure at beta=lambda=1 on one compact SU(2) square."""
from fractions import Fraction as Q
from cycle_control import bessel, decimal_interval

GRID = 10**36


def rounded(q, upper):
    n = (q*GRID).__ceil__() if upper else (q*GRID).__floor__()
    return Q(n, GRID)


def matrix(dmax, upper):
    side = int(upper)
    norm = bessel(1,1)[1-side]
    # T=V K in the character basis. Each coefficient is nonnegative here.
    eig = [rounded((bessel(d,1)[side]/norm)**4,upper) for d in range(1,dmax+1)]
    return [[rounded(sum(2*k*bessel(k,1)[side] for k in range(abs(d-e)+1,d+e,2))*eig[e-1],upper)
             for e in range(1,dmax+1)] for d in range(1,dmax+1)]


def square(a):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*a)] for row in a]


def traces(dmax):
    result=[]
    for upper in [False, True]:
        s2=square(matrix(dmax,upper))
        s4=square(s2)
        result.append([sum(s2[i][i] for i in range(dmax)),sum(s4[i][i] for i in range(dmax))])
    tail=(bessel(dmax+1,1)[1]/bessel(1,1)[0])**4/(1-Q(1,2*(dmax+2))**4)
    # ||V|| <= e < 3, ||K||=1; see the trace-norm telescope in the note.
    for j,n in enumerate((2,4)):
        result[1][j] += n*3**n*tail
    return tuple(zip(*result))


def main():
    z2,z4=traces(8)
    purity=(z4[0]/z2[1]**2,z4[1]/z2[0]**2)
    assert 0 < purity[0] < purity[1] < 1
    # For 0<x<1, x <= -log(1-x) <= x + x^2/(2(1-x)).
    deficit=(1-purity[1],1-purity[0])
    x,y=deficit
    cost=(x+x*x/2, y+y*y/(2*(1-y)))
    assert cost[1] < Q(1,45)
    # A looser truncation must agree with the finer one.
    for a,b in zip(traces(4),(z2,z4)):
        assert a[0]<=b[1] and b[0]<=a[1]
    for name,interval in [('Z2',z2),('Z4',z4),('purity',purity)]:
        print(name,decimal_interval(interval,16))
    print('cost',decimal_interval(cost,12))
    print('proved 0 < cost < 1/45 on this finite open spatial square')


if __name__=='__main__':
    main()
