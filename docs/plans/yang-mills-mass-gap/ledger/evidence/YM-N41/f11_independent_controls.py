"""Prospective nonphysical F11 controls, run only after source freeze."""
from fractions import Fraction as F
from math import factorial, lcm, prod

from f11_native_flint import fmpz_mat

from f11_independent_certificate import (
    DEGREE, GROUPS, ZERO, barycentric_indices, chart_atomic, evaluate, integer_tensor,
    mapped_controls, root_layouts, split, verify_controls,
)


def integer_bernstein(group):
    scale = lcm(*(x.denominator for x in group))
    integers = [int(scale*x) for x in group]
    coefficients = [
        factorial(DEGREE)//prod(factorial(n) for n in k)
        * prod(x**n for x,n in zip(integers,k))
        for k in barycentric_indices(len(group)-1)
    ]
    if sum(coefficients) != scale**DEGREE:
        raise ValueError("multinomial normalization")
    return coefficients, scale**DEGREE


def direct_check(poly, vertices, bary):
    # Evaluate the exact reconstructed control polynomial at a barycentric
    # point. The comparison uses direct substitution in the original powers.
    control, scale=mapped_controls(vertices,integer_tensor(poly))
    weights,den=zip(*(integer_bernstein(g) for g in bary))
    n1,n2,n3=map(len,weights)
    value=sum(int(control[k,i*n2+j])*weights[0][i]*weights[1][j]*weights[2][k]
              for i in range(n1) for j in range(n2) for k in range(n3))
    point=tuple(sum(x*a for x,a in zip(lam,axis))
                for group,lam in zip(vertices,bary) for axis in zip(*group))
    if F(value, scale*prod(den))!=evaluate(poly,point):
        raise ValueError("exact independent affine tensor evaluation mismatch")


def main():
    a = [[1<<513, -(1<<70), 0], [7, -31, 2**63]]
    b = [[-(1<<449), 1], [0, -17], [23, -(1<<64)]]
    c = fmpz_mat(a) * fmpz_mat(b)
    for i in range(2):
        for j in range(2):
            if c[i,j] != sum(a[i][k]*b[k][j] for k in range(3)):
                raise ValueError("native FLINT exact signed integer adapter mismatch")
    poly={ZERO:3,(2,0,0,0,0,0):1,(0,1,2,0,0,0):-2,
          (0,0,0,1,1,3):5,(8,2,6,4,3,1):2}
    bary=((F(2,3),F(1,3)),(F(1,7),F(2,7),F(4,7)),
          (F(1,11),F(2,11),F(3,11),F(5,11)))
    endpoint=((F(0),F(1)),(F(1),F(0),F(0)),(F(0),F(0),F(1),F(0)))
    first=root_layouts()[0]
    moved=split(split(root_layouts()[-1],2,0,3,0),1,0,2,1)
    direct_check(poly,first,bary)
    direct_check(poly,moved,bary)
    direct_check(poly,moved,endpoint)
    if verify_controls(moved,integer_tensor({ZERO:1}),1)!=1:
        raise ValueError("constant positive control failed")
    try:
        verify_controls(moved,integer_tensor({ZERO:-1}),1)
    except ValueError as exc:
        if "negative exact Bernstein" not in str(exc):
            raise
    else:
        raise ValueError("signed mutation not detected")
    point=tuple(map(F,("1/3","-1/4","1/4","2/5","-1/3","1/2")))
    plus,_=chart_atomic("+++")
    minus,_=chart_atomic("-+-")
    for i in range(7):
        expected=-1 if i in (0,2) else 1
        if evaluate(plus[i],point)*expected !=evaluate(minus[i],point):
            raise ValueError("wrong stereographic scalar orientation")
    print("PASS 4 FLINT scalar products, 3 affine evaluations, constant signs, and 7 orientation checks")


if __name__=="__main__":
    main()
