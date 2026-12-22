"""Prospective nonphysical F11 controls, run only after source freeze."""
from fractions import Fraction as F
from hashlib import sha256
from math import comb, factorial, lcm, prod
from itertools import product

from f11_native_flint import fmpz_mat
from f11_native_repack import repack_second,repack_third,minimum

from f11_independent_certificate import (
    DEGREE, GROUPS, ZERO, barycentric_indices, chart_atomic, evaluate, integer_tensor,
    mapped_controls, root_layouts, split, verify_controls, scaled_integer,
    BUDGETS, EPSILON, I_ZERO, MOMENTS, signed_upper, cleared_power_polynomials, signed_lower, in_root,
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
    n1,n2,n3=2,3,4
    source=[[(-1)**(i+j+k)*((1<<450)+100*i+10*j+k)
             for j in range(n2) for k in range(n3)] for i in range(n1)]
    rotated=repack_second(fmpz_mat(source),n1,n2,n3)
    for i,j,k in product(range(n1),range(n2),range(n3)):
        if rotated[j,i*n3+k]!=source[i][j*n3+k]:
            raise ValueError("native second permutation mismatch")
    final=repack_third(rotated,n1,n2,n3)
    for i,j,k in product(range(n1),range(n2),range(n3)):
        if final[k,i*n2+j]!=source[i][j*n3+k]:
            raise ValueError("native third permutation mismatch")
    if minimum(final)!=min(value for row in source for value in row):
        raise ValueError("native exact minimum mismatch")
    print("PASS 48 signed tensor permutation entries and exact native minimum")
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
    shared = {(0,0,0,0,0,0):F(5,7), (8,0,0,0,0,0):F(-3,5),
              (1,3,5,2,1,5):F(2,11), (4,2,1,4,2,2):F(13,17),
              (0,0,8,0,8,0):F(-2), (2,0,0,1,1,2):F(3),
              (7,0,4,0,0,7):F(-19,23)}
    scale, coefficients = scaled_integer(shared)
    n1,n2,n3=map(lambda d:len(barycentric_indices(d)), GROUPS)
    for root in (0,7):
        values, factor = mapped_controls(root_layouts()[root],integer_tensor(coefficients))
        digest = sha256()
        for i in range(n1):
            for j in range(n2):
                for k in range(n3):
                    value = F(values[k,i*n2+j],scale*factor)
                    digest.update((str(value)+"\n").encode("ascii"))
        print(f"shared {root} {n1*n2*n3} {digest.hexdigest()}")
    raw = {name: {} for name in MOMENTS}
    raw["M"] = {I_ZERO:F(1)}
    raw["Z"] = {I_ZERO:F(2)}
    # A known point of root 0, namely its lower vertex.
    witness = tuple(x for group in root_layouts()[0] for x in group[0])
    target = BUDGETS["combined"]["u"]
    if not in_root(root_layouts()[0], witness):
        raise ValueError("synthetic root vertex rejected")
    upper = signed_upper(raw,"+++","u",target,witness)
    if upper >= 0:
        raise ValueError("known-negative directed upper witness not detected")
    # On chart +++, (1+a_i)/2=1/D_i. Choose Z so the cleared
    # directed lower polynomial is exactly 1, not merely pointwise positive.
    raw["Z"] = {(a,b,c,0,0,0,0):-F(comb(4,a)*comb(4,b)*comb(4,c),2**12)
                for a,b,c in product(range(5),repeat=3)}
    raw["Z"][I_ZERO] += (1+target)*(1-EPSILON)**2-EPSILON
    scale,poly = signed_lower(cleared_power_polynomials(raw,"+++"),"u",target)
    if poly != {ZERO:scale}:
        raise ValueError("known-constant cleared numerator identity failed")
    if verify_controls(root_layouts()[0],integer_tensor(poly),scale) != 1:
        raise ValueError("known-positive directed lower control failed")
    print("PASS 4 FLINT scalar products, 3 affine evaluations, 2 shared control arrays, constant signs, 7 orientation checks, combined lower/upper signs")


if __name__=="__main__":
    main()
