"""Independent generalized eigenvalue check of the two-dimensional heat example."""
import math
import numpy as np

def heat(t):
    return math.fsum(math.exp(-(d*d-1)*t/2) for d in range(1,120))

def eigenvalue(t):
    # Omit zero-temperature normalization only after evaluating the sums.
    d=np.arange(1,120)
    z=heat(t/2)
    y=np.exp(-(d*d-1)*t/16)/z**.25
    V=np.column_stack((np.ones_like(y),y))
    A=V.T @ (y[:,None]**2 * V)
    B=V.T @ (y[:,None] * V)
    L=np.linalg.cholesky(B)
    X=np.linalg.solve(L,A)
    C=np.linalg.solve(L,X.T).T
    return np.linalg.eigvalsh(C)[-1]

def main():
    k=(1+math.sqrt(math.expm1(1/90)))**-.25
    a,b=4,5
    for _ in range(46):
        mid=(a+b)/2
        if eigenvalue(mid)>k: b=mid
        else: a=mid
    print("generalized Ritz root",format((a+b)/2,".12f"))
    print("target eigenvalue",format(k,".12f"))
    assert 4.57244173 < (a+b)/2 < 4.57244174
if __name__=="__main__":
    main()
