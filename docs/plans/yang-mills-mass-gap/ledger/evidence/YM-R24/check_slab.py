"""Exact Gaussian-rational finite controls for the centered, normalized slab estimate."""
from fractions import Fraction as Q


def sq(z):
    return z[0]**2+z[1]**2


def stats(weights,D,B,d,r):
    n=len(weights)
    Z=sum(w**B for w in weights)
    f=tuple(sum(w**(B-d)*D[i][i][k] for i,w in enumerate(weights))/Z for k in (0,1))
    error=sq(tuple(f[k]-D[0][0][k] for k in (0,1)))
    j=sum(weights[i]**r*weights[l]**(B-2*d-r)*sq(D[i][l])
          for i in range(n) for l in range(n))/Z
    variance=j-sq(f)
    assert error <= (Z-1)*variance and variance>=0
    return error,variance,Z-1


def main():
    total=sharp=shifts=0
    for n in range(2,6):
        weights=[Q(1)]+[Q(i+1,2*i+3) for i in range(1,n)]
        for d in (1,2,3):
            for B in range(2*d+2,2*d+9):
                for r in range(1,B-2*d):
                    for code in (0,1,2):
                        D=[[(Q((3*i+2*l+code)%7-3,3),Q((2*i-l+code)%5-2,4))
                            if i==l or code else (Q(0),Q(0)) for l in range(n)] for i in range(n)]
                        a,b,u=stats(weights,D,B,d,r)
                        total+=1
                        if n==2 and code==0:
                            assert a==u*b
                            sharp+=1
                        shift=Q(7,5),Q(-2,7)
                        shifted=[[tuple(D[i][l][k]+(shift[k]*weights[i]**d if i==l else 0)
                                        for k in (0,1)) for l in range(n)] for i in range(n)]
                        assert stats(weights,shifted,B,d,r)==(a,b,u)
                        shifts+=1
    a,b,u=stats([Q(1),Q(1,2)],[[(Q(0),Q(0)),(Q(0),Q(0))],
                      [(Q(0),Q(0)),(Q(1),Q(0))]],4,1,1)
    assert a==u*b and a>u*u*b
    print(f'{total} complex rational comparisons, {sharp} two-state diagonal equality cases, {shifts} invariant scalar shifts.')
    print(f'Counterexample to replacing u by u^2: u={u}, squared error={a}, variance={b}, u^2 variance={u*u*b}.')


if __name__ == '__main__':
    main()
