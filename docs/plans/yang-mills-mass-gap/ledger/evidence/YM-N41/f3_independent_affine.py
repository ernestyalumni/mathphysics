"""Independent direct-affine/falling-factorial F3 synthetic simplex reader."""
import csv
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import permutations, product
from math import comb, prod
from pathlib import Path
import sys


DIMS=(1,2,3)
BOUNDS=(((0,1),),((-1,1),(0,1)),((-1,1),(-1,1),(-1,1)))
DEGREE=4
POLY=(
    ((0,0,0,0,0,0),F(5,7)),
    ((1,1,2,0,0,1),F(-3,5)),
    ((4,0,0,2,1,1),F(2,11)),
    ((0,2,2,0,3,1),F(13,17)),
    ((2,0,3,0,0,0),F(-2)),
    ((1,0,0,1,1,2),F(3)),
)
PROBE=(
    (F(2,3),F(1,3)),
    (F(1,7),F(2,7),F(4,7)),
    (F(1,11),F(2,11),F(3,11),F(5,11)),
)
BOUNDARY=(
    (F(0),F(1)),(F(1),F(0),F(0)),(F(0),F(1),F(0),F(0))
)
HEADER=("case","root","group","i","j","child","degree","count","sha256")


def roots():
    """All coordinate-order simplices from their direct endpoint formula."""
    options=[]
    for bounds in BOUNDS:
        d=len(bounds)
        group=[]
        for permutation in permutations(range(d)):
            vertices=tuple(tuple(F(bounds[a][int(permutation.index(a)<j)])
                                 for a in range(d)) for j in range(d+1))
            group.append(vertices)
        options.append(tuple(group))
    return tuple(product(*options))


@cache
def indices(m,length):
    # Explicit lexicographic enumeration independent of sequential composition.
    return tuple(key for key in product(range(m+1),repeat=length) if sum(key)==m)


@cache
def falling(n,k):
    return prod(range(n-k+1,n+1)) if 0<=k<=n else 0


@cache
def affine_power(vertices, exponents):
    """Expand the group monomial on x=v0+sum_l (v_l-v0) u_l."""
    d=len(exponents)
    poly={(0,)*d:F(1)}
    for axis,power in enumerate(exponents):
        constant=vertices[0][axis]
        increments=tuple(v[axis]-constant for v in vertices[1:])
        for _ in range(power):
            next_poly={}
            for key,c in poly.items():
                if constant:
                    next_poly[key]=next_poly.get(key,F(0))+c*constant
                for l,delta in enumerate(increments):
                    if delta:
                        index=tuple(a+int(i==l) for i,a in enumerate(key))
                        next_poly[index]=next_poly.get(index,F(0))+c*delta
            poly={key:c for key,c in next_poly.items() if c}
    return tuple(poly.items())


@cache
def group_controls(vertices, exponents, m):
    d=len(exponents)
    poly=affine_power(vertices,exponents)
    controls=[]
    for k in indices(m,d+1):
        value=F(0)
        for alpha,c in poly:
            numerator=prod(falling(n,a) for n,a in zip(k[1:],alpha))
            if numerator:
                value+=c*F(numerator,falling(m,sum(alpha)))
        controls.append(value)
    return tuple(controls)


def tensor_controls(vertices,poly,m):
    layouts=[indices(m,d+1) for d in DIMS]
    widths=tuple(map(len,layouts))
    terms=[]
    for exponents,c in poly:
        blocks=(exponents[:1],exponents[1:3],exponents[3:])
        if any(sum(e)>m for e in blocks):
            raise ValueError("violated group degree")
        vectors=tuple(group_controls(v,e,m) for v,e in zip(vertices,blocks))
        terms.append((c,vectors))
    out=[]
    for i,j,k in product(*(range(w) for w in widths)):
        out.append(sum(c*v[0][i]*v[1][j]*v[2][k] for c,v in terms))
    return tuple(out)


def subdivide(vertices,group,i,j,child):
    """Construct child vertices directly, with no primary Bernstein recursion."""
    groups=list(vertices)
    vv=list(groups[group])
    endpoint=j if child==0 else i
    vv[endpoint]=tuple((x+y)/2 for x,y in zip(vv[i],vv[j]))
    groups[group]=tuple(vv)
    return tuple(groups)


def chart_point(vertices,probe):
    return tuple(sum(p*z for p,z in zip(group_probe,component_values))
                 for group,group_probe in zip(vertices,probe)
                 for component_values in zip(*group))


def evaluate(poly,point):
    return sum(c*prod(x**j for x,j in zip(point,e)) for e,c in poly)


@cache
def probe_weights(m,probe):
    all_groups=[]
    for lam in probe:
        weights=[]
        for k in indices(m,len(lam)):
            # Compute multinomial by repeated binomial choices.
            total=m
            multinomial=1
            for n in k:
                multinomial*=comb(total,n)
                total-=n
            weights.append(multinomial*prod(x**n for x,n in zip(lam,k)))
        all_groups.append(tuple(weights))
    return tuple(prod(w) for w in product(*all_groups))


def verify_array(controls,m,vertices,poly,probe):
    expected=evaluate(poly,chart_point(vertices,probe))
    actual=sum(x*w for x,w in zip(controls,probe_weights(m,probe)))
    if expected!=actual:
        raise ValueError("independent affine/factorial evaluation mismatch")


def canonical_digest(controls):
    result=sha256()
    for x in controls:
        result.update((str(x)+"\n").encode("ascii"))
    return result.hexdigest()


def main(output):
    root_list=roots()
    if len(root_list)!=len(set(root_list)) or len(root_list)!=12:
        raise ValueError("root coverage")
    rows=[]
    for i,vertices in enumerate(root_list):
        control=tensor_controls(vertices,POLY,DEGREE)
        for probe in (PROBE,BOUNDARY):
            verify_array(control,DEGREE,vertices,POLY,probe)
        rows.append(("root",i,-1,-1,-1,-1,DEGREE,len(control),canonical_digest(control)))
    parent=root_list[7]
    for group,d in enumerate(DIMS):
        for i in range(d):
            for j in range(i+1,d+1):
                for child in (0,1):
                    vv=subdivide(parent,group,i,j,child)
                    controls=tensor_controls(vv,POLY,DEGREE)
                    verify_array(controls,DEGREE,vv,POLY,PROBE)
                    rows.append(("child",7,group,i,j,child,DEGREE,len(controls),
                                 canonical_digest(controls)))
    for m,expected in ((4,2625),(8,66825),(12,538265)):
        count=prod(len(indices(m,d+1)) for d in DIMS)
        if count!=expected:
            raise ValueError("dimension mismatch")
    constant_poly=(((0,)*6,F(7,13)),)
    controls=tensor_controls(root_list[0],constant_poly,8)
    if len(controls)!=66825 or set(controls)!={F(7,13)}:
        raise ValueError("degree-eight constant control")
    rows.append(("constant",0,-1,-1,-1,-1,8,len(controls),canonical_digest(controls)))
    # Degree-one orientation control on first root, testing swapped child labels.
    line_poly=(((1,0,0,0,0,0),F(1)),)
    left=subdivide(root_list[0],0,0,1,0)
    right=subdivide(root_list[0],0,0,1,1)
    left_controls=tensor_controls(left,line_poly,4)
    right_controls=tensor_controls(right,line_poly,4)
    verify_array(left_controls,4,left,line_poly,BOUNDARY)
    verify_array(right_controls,4,right,line_poly,BOUNDARY)
    if (evaluate(line_poly,chart_point(left,BOUNDARY))!=F(1,2) or
        evaluate(line_poly,chart_point(right,BOUNDARY))!=1 or
        canonical_digest(left_controls)==canonical_digest(right_controls)):
        raise ValueError("child-label mutation invisible")
    if len(rows)!=33:
        raise ValueError("incomplete expected arrays")
    with output.open("x",newline="") as fp:
        writer=csv.writer(fp,lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(rows)
    print("33 normalized digest arrays: twelve roots, twenty direct children, "
          "one degree-eight constant; all affine, dimension and orientation tests PASS")


if __name__=="__main__":
    if len(sys.argv)!=2:
        sys.exit("usage: f3_independent_affine.py NEW_OUTPUT_CSV")
    main(Path(sys.argv[1]))
