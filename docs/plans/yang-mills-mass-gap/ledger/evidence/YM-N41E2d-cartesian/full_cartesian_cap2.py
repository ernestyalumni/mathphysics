#!/usr/bin/env python3
"""Physical grid20 full cap-two Cartesian oracle, independent of spin export."""

import argparse
import csv
import hashlib
import json
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial, lcm, prod
from pathlib import Path

GRID = 10**20
X = F(11949, 10000)
DEGREES = (2, 2, 2, 8)
COUNTS = (14, 14, 14, 285)
FIXTURE = ((1, 2, 2, 4), (2, 1, -4, 2), (2, -4, 2, 1))
MOMENTS = ("M", "Z", "U", "V", "U0", "V0")


def factored_series(n):
    term = X**n/factorial(n+1)
    lower = term
    for k in range(1, 49):
        term *= X*X/(k*(k+n+1))
        lower += term
    first_omitted = term*X*X/(49*(50+n))
    return lower, lower+first_omitted/(1-X*X/(50*(51+n)))


def physical_coefficients():
    den_lo, den_hi = factored_series(0)
    result = [F(1)]
    for n in range(1, 17):
        lo, hi = factored_series(n)
        a, b = lo/den_hi, hi/den_lo
        f = a*GRID
        rounded = F(f.numerator//f.denominator, GRID)
        if not (0 < rounded <= a <= b <= rounded + F(2, GRID)
                and b-a < F(1, GRID)):
            raise ValueError("Coefficient enclosure failed")
        result.append(rounded)
    return tuple(result)


def binomial(n, k):
    return comb(n, k) if 0 <= k <= n else 0


@lru_cache(maxsize=None)
def scalar_moment(coefs, degree):
    return sum((binomial(degree, (degree-n)//2) -
                binomial(degree, (degree-n)//2-1)) *
               (n+1)*coefs[n]
               for n in range(degree % 2, degree+1, 2))/2**degree


@lru_cache(maxsize=None)
def central_moment(coefs, powers):
    scalar, *vector = powers
    if any(k % 2 for k in vector):
        return F(0)
    half = sum(vector)//2
    direction = F(prod(prod(range(1, n, 2)) for n in vector),
                  prod(3+2*j for j in range(half)))
    radial = sum((-1)**k*comb(half, k)*scalar_moment(coefs, scalar+2*k)
                 for k in range(half+1))
    return direction*radial


# First, exact symbolic polynomial in six scalar invariant variables.
SZERO = (0,)*6


class ScalarPoly:
    def __init__(self, x=0):
        self.terms = x if isinstance(x, dict) else ({SZERO: F(x)} if x else {})

    @staticmethod
    def var(i):
        key = [0]*6
        key[i] = 1
        return ScalarPoly({tuple(key): F(1)})

    @staticmethod
    def cast(x):
        return x if isinstance(x, ScalarPoly) else ScalarPoly(x)

    def __add__(self, other):
        terms = self.terms.copy()
        for key, value in self.cast(other).terms.items():
            terms[key] = terms.get(key, F(0))+value
        return ScalarPoly({key: value for key, value in terms.items() if value})

    __radd__ = __add__

    def __neg__(self):
        return ScalarPoly({key: -value for key, value in self.terms.items()})

    def __sub__(self, other):
        return self+(-self.cast(other))

    def __rsub__(self, other):
        return self.cast(other)+(-self)

    def __mul__(self, other):
        terms = {}
        right = self.cast(other).terms
        for p, a in self.terms.items():
            for q, b in right.items():
                key = tuple(x+y for x, y in zip(p, q))
                terms[key] = terms.get(key, F(0))+a*b
        return ScalarPoly({key: value for key, value in terms.items() if value})

    __rmul__ = __mul__

    def power(self, n):
        return prod([self]*n, start=ScalarPoly(1))


def sphere_pairings(indices, vec_dot):
    if not indices:
        return ScalarPoly(1)
    first, rest = indices[0], indices[1:]
    return sum(vec_dot[first][x]*sphere_pairings(
        rest[:i]+rest[i+1:], vec_dot) for i, x in enumerate(rest))


def forms_moment(powers, scalars, full_dot, coefs):
    """Central law moment of several linear forms on a unit quaternion."""
    vdot = [[full_dot[i][j]-scalars[i]*scalars[j]
             for j in range(len(powers))] for i in range(len(powers))]
    value = ScalarPoly(0)
    for vector_powers in product(*(range(n+1) for n in powers)):
        degree = sum(vector_powers)
        if degree % 2:
            continue
        half = degree//2
        scalar_degree = sum(powers)-degree
        radial = sum((-1)**k*comb(half, k)*
                     scalar_moment(coefs, scalar_degree+2*k)
                     for k in range(half+1))
        if not radial:
            continue
        scalar_poly = prod((a.power(n-k) for a, n, k in
                            zip(scalars, powers, vector_powers)),
                           start=ScalarPoly(1))
        indices = tuple(i for i, k in enumerate(vector_powers) for _ in range(k))
        directions = sphere_pairings(indices, vdot)
        factor = F(prod(comb(n, k) for n, k in zip(powers, vector_powers)),
                   prod(range(3, degree+2, 2)))
        value += radial*factor*scalar_poly*directions
    return value


def symbolic_H(coefs):
    # Rim polynomial p_2, before either nonshared radial average.
    f = (1-3*coefs[2]**2, 4*coefs[1]**2, 12*coefs[2]**2)
    b, c, d = (ScalarPoly.var(i) for i in range(3))
    G3 = sum(f[i]*f[j]*forms_moment((i, j), (b, c),
                                   ((1, d), (d, 1)), coefs)
             for i, j in product(range(3), repeat=2))
    # Now c=t dot n2 and d=s dot n2. a=A0, b=B0,
    # t0=(T^T e0)_0, s0=(T^T B)_0, k=A dot t, ell=A dot s.
    a, b, t, s, k, ell = (ScalarPoly.var(i) for i in range(6))
    ndots = ((1, k, ell), (k, 1, b), (ell, b, 1))
    H = ScalarPoly(0)
    for powers, coefficient in G3.terms.items():
        pb, pc, pd, *rest = powers
        assert not any(rest) and pc+pd <= 2
        for i in range(3):
            H += coefficient*f[i]*b.power(pb)*forms_moment(
                (i, pc, pd), (a, t, s), ndots, coefs)
    # Separate degree bounds follow directly from these scalar invariants.
    for pa, pb, pt, ps, pk, pe in H.terms:
        assert pa+pk+pe <= 2
        assert pb+ps+pe <= 2
        assert pt+ps+pk+pe <= 2
        assert pa+pb+2*pt+ps+pk <= 8
    return H


# Packed 4-bit coordinate exponents, one 16-bit field per Y1,Y2,Y3,g.
# Reduction q0^2 = 1-q1^2-q2^2-q3^2 is used throughout.
SCALAR_HIGH_MASK = sum(14 << (16*i) for i in range(4))


def ip_constant(value):
    return {0: value} if value else {}


def ip_variable(group, coordinate):
    return {1 << (16*group+4*coordinate): 1}


def ip_accumulate(target, source, factor=1):
    for key, value in source.items():
        target[key] = target.get(key, 0)+factor*value


def ip_add(*terms):
    result = {}
    for p, scalar in terms:
        ip_accumulate(result, p, scalar)
    return {k: v for k, v in result.items() if v}


@lru_cache(maxsize=None)
def reduce_group(key):
    a,b,c,d = ((key >> (4*i)) & 15 for i in range(4))
    half, parity = divmod(a, 2)
    terms = []
    for i in range(half+1):
        for j in range(half-i+1):
            for k in range(half-i-j+1):
                h = i+j+k
                powers = (parity, b+2*i, c+2*j, d+2*k)
                assert max(powers) < 16
                target = sum(p << (4*n) for n,p in enumerate(powers))
                coeff = (-1)**h*factorial(half)//(
                    factorial(i)*factorial(j)*factorial(k)*factorial(half-h))
                terms.append((target, coeff))
    return tuple(terms)


def reduce_key(key):
    groups = [reduce_group((key >> (16*i)) & 65535) for i in range(4)]
    for row in product(*groups):
        yield sum(k << (16*i) for i, (k, _) in enumerate(row)), prod(v for _,v in row)


def ip_mul(left, right):
    if not left or not right:
        return {}
    result = {}
    # Separate-degree proofs guarantee that exponent sums never carry
    # across 4-bit coordinate fields for these products.
    for k, a in left.items():
        if not a:
            continue
        for l, b in right.items():
            if not b:
                continue
            key = k+l
            value = a*b
            if key & SCALAR_HIGH_MASK:
                for reduced, factor in reduce_key(key):
                    result[reduced] = result.get(reduced, 0)+factor*value
            else:
                result[key] = result.get(key, 0)+value
    return {k: v for k, v in result.items() if v}


def ip_prod(polys):
    value = {0: 1}
    for polynomial in sorted(polys, key=len):
        value = ip_mul(value, polynomial)
    return value


def quat(group):
    return tuple(ip_variable(group, i) for i in range(4))


def qconj(q):
    return (q[0], *({k:-x for k,x in p.items()} for p in q[1:]))


def qmul(x, y):
    a,b,c,d=x
    e,f,g,h=y
    return (
        ip_add((ip_mul(a,e),1),(ip_mul(b,f),-1),(ip_mul(c,g),-1),(ip_mul(d,h),-1)),
        ip_add((ip_mul(a,f),1),(ip_mul(b,e),1),(ip_mul(c,h),1),(ip_mul(d,g),-1)),
        ip_add((ip_mul(a,g),1),(ip_mul(b,h),-1),(ip_mul(c,e),1),(ip_mul(d,f),1)),
        ip_add((ip_mul(a,h),1),(ip_mul(b,g),1),(ip_mul(c,f),-1),(ip_mul(d,e),1)),
    )


def qdot(x,y):
    assert len(x)==len(y)
    return ip_add(*((ip_mul(a,b),1) for a,b in zip(x,y)))


def scalar_invariants():
    # Ancestor numerators are integers; all three ancestor denominators are 5.
    x1,x2,x3 = (tuple(ip_constant(s) for s in x) for x in FIXTURE)
    y1,y2,y3,g = (quat(i) for i in range(4))
    u1,u2 = qmul(x1,qconj(y1)), qmul(x2,qconj(y2))
    rg = qmul(g,qconj(y3))
    tg = qmul(x3,rg)
    tA = qmul(qmul(x3,u1),qconj(y3))
    a = qmul(u1,qconj(g))[0]
    b = qmul(u2,qconj(g))[0]
    t = qmul(tg,qconj(g))[0]
    s = qdot(u2,tg)
    k = qmul(tA,qconj(g))[0]
    ell = qdot(u2,tA)
    return (a,b,t,s,k,ell), (5,5,5,25,25,125)



def fixed_frame_controls(coefs, symbolic, raw, scales):
    one = (F(1), F(0), F(0), F(0))
    i = (F(0), F(1), F(0), F(0))
    j = (F(0), F(0), F(1), F(0))
    k = (F(0), F(0), F(0), F(1))
    xnums = tuple(tuple(F(v,5) for v in x) for x in FIXTURE)
    x = tuple(tuple(ip_constant(v) for v in q) for q in xnums)
    n2,n3 = quat(0),quat(1)
    f = (1-3*coefs[2]**2,4*coefs[1]**2,12*coefs[2]**2)
    fixtures = ((i,j,k,one), (xnums[0],xnums[1],xnums[2],i),
                (xnums[2],one,j,xnums[1]))
    for values in fixtures:
        y1,y2,y3,g = (tuple(ip_constant(v) for v in q) for q in values)
        frame2,frame3=qmul(n2,g),qmul(n3,g)
        arguments=(
            qmul(qmul(x[0],qconj(y1)),qconj(frame2))[0],
            qmul(qmul(x[1],qconj(y2)),qconj(frame3))[0],
            qmul(qmul(qmul(x[2],frame2),qconj(y3)),qconj(frame3))[0],
        )
        factors=[ip_add((ip_constant(f[0]),1),(z,f[1]),
                        (ip_mul(z,z),f[2])) for z in arguments]
        direct=ip_prod(factors)
        direct_value=sum(value*central_moment(coefs,exponents(key & 65535))*
                         central_moment(coefs,exponents((key>>16)&65535))
                         for key,value in direct.items())
        invariant_values=[]
        for polynomial,scale in zip(raw,scales):
            invariant_value=F(0)
            for key,value in polynomial.items():
                factors=(v**p for group,q in enumerate(values)
                         for v,p in zip(q,exponents((key>>(16*group))&65535)))
                invariant_value += value*prod(factors)
            invariant_values.append(invariant_value/scale)
        reduced_value=sum(c*prod(v**p for v,p in zip(invariant_values,exponent))
                          for exponent,c in symbolic.terms.items())
        assert reduced_value==direct_value, "Fixed-frame Cartesian control"

def exponents(key):
    return tuple((key>>(4*i)) & 15 for i in range(4))


def check_key(key):
    for group,degree in enumerate(DEGREES):
        p = exponents((key>>(16*group)) & 65535)
        if p[0] > 1 or sum(p) > degree:
            raise ValueError(f"Invalid degree in group {group}: {p}")


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(1<<20), b""):
            digest.update(data)
    return digest.hexdigest()


def generate(directory):
    directory.mkdir(exist_ok=False)
    coefs = physical_coefficients()
    symbolic = symbolic_H(coefs)
    raw, scales = scalar_invariants()
    fixed_frame_controls(coefs,symbolic,raw,scales)
    scaled = {p:c/F(prod(s**n for s,n in zip(scales,p)))
              for p,c in symbolic.terms.items()}
    denom = lcm(*(x.denominator for x in scaled.values()))
    max_powers = [max(p[j] for p in scaled) for j in range(6)]
    powers = [[{0:1}] for _ in range(6)]
    for i, n in enumerate(max_powers):
        for _ in range(n):
            powers[i].append(ip_mul(powers[i][-1],raw[i]))
    H = {}
    for p, c in sorted(scaled.items()):
        coef = c*denom
        assert coef.denominator == 1
        term = ip_prod([powers[i][n] for i,n in enumerate(p) if n])
        ip_accumulate(H, term, coef.numerator)
    H = {k:v for k,v in H.items() if v}
    assert 0 < len(H) <= prod(COUNTS)
    haar=(F(1),)+(F(0),)*16
    normalized={}
    for key,value in H.items():
        check_key(key)
        integral=prod(central_moment(haar,exponents((key>>(16*i))&65535))
                      for i in range(3))
        gkey=(key>>48)&65535
        normalized[gkey]=normalized.get(gkey,F(0))+value*integral
    assert {k:v for k,v in normalized.items() if v}=={0:denom}
    csv_path = directory/"H.csv"
    with csv_path.open("x",newline="") as out:
        writer=csv.writer(out,lineterminator="\n")
        writer.writerow(("packed_exponents","numerator"))
        writer.writerows((f"{key:016x}",H[key]) for key in sorted(H))
    manifest = {
        "format": "N41-full-cartesian-H-v1",
        "fixture_numerators": FIXTURE, "fixture_denominator": 5,
        "coefficient_grid": GRID, "coefficients": list(map(str,coefs)),
        "cap": 2, "counts": COUNTS, "denominator": str(denom),
        "support": len(H), "symbolic_terms": len(symbolic.terms),
        "H_sha256": sha(csv_path),
    }
    (directory/"manifest.json").write_text(json.dumps(manifest,sort_keys=True,indent=2)+"\n")
    print("Sealed",len(H),"exact Cartesian H coefficients in",len(symbolic.terms),
          "scalar-invariant terms.")


# Stage 2: exact integer denominator-cleared Gram contractions.
def basis(degree):
    return tuple(sorted(
        (sum(n<<(4*i) for i,n in enumerate((a,b,c,d))) for
         a,b,c,d in product(range(2),range(degree+1),range(degree+1),range(degree+1))
         if a+b+c+d <= degree))


def cleared(values):
    denom=lcm(*(v.denominator for v in values))
    return [int(v*denom) for v in values],denom


def moment_vector(keys,coefs):
    return cleared([central_moment(coefs,exponents(k)) for k in keys])


def moment_gram(keys,coefs):
    degree=len(keys)
    values=[]
    for x in keys:
        for y in keys:
            powers=tuple(a+b for a,b in zip(exponents(x),exponents(y)))
            values.append(central_moment(coefs,powers))
    data,denom=cleared(values)
    rows=[]
    for i in range(degree):
        rows.append([(j,data[i*degree+j]) for j in range(degree)
                     if data[i*degree+j]])
    return rows,denom


def axis_transform(data,shape,axis,rows):
    stride=prod(shape[axis+1:])
    size=shape[axis]
    block=size*stride
    result=[0]*len(data)
    for base in range(0,len(data),block):
        for i,row in enumerate(rows):
            output=base+i*stride
            offsets=[(base+j*stride,value) for j,value in row]
            for off in range(stride):
                result[output+off]=sum(value*data[start+off] for start,value in offsets)
    return result


def mean_transform(data,shape,axis,weights):
    stride=prod(shape[axis+1:])
    size=shape[axis]
    block=size*stride
    result=[]
    for base in range(0,len(data),block):
        offsets=[(base+i*stride,value) for i,value in enumerate(weights) if value]
        for off in range(stride):
            result.append(sum(value*data[start+off] for start,value in offsets))
    return result


def dot(x,y):
    assert len(x)==len(y)
    return sum(a*b for a,b in zip(x,y))


def quadratic(data,shape,grams):
    transformed=data
    for axis, rows in enumerate(grams):
        transformed=axis_transform(transformed,shape,axis,rows)
    return dot(data,transformed)


def yindex(key,y_lookup):
    i,j,k=(y_lookup[(key>>(16*n)) & 65535] for n in range(3))
    return (i*14+j)*14+k


def invariant_basis(y_lookup):
    ys=[quat(i) for i in range(3)]
    scalars=[q[0] for q in ys]
    vectors=[q[1:] for q in ys]
    dots=[qdot(vectors[i],vectors[j]) for i,j in ((0,1),(0,2),(1,2))]
    # Determinant of three vector rows in the same handed coordinate frame.
    signs=((0,1,2,1),(1,2,0,1),(2,0,1,1),
           (0,2,1,-1),(2,1,0,-1),(1,0,2,-1))
    omega=ip_add(*((ip_prod([vectors[0][i],vectors[1][j],vectors[2][k]]),sign)
                   for i,j,k,sign in signs))
    result=[]
    for e12,e13,e23,h in product(range(3),range(3),range(3),range(2)):
        remaining=(2-e12-e13-h,2-e12-e23-h,2-e13-e23-h)
        if min(remaining)<0:
            continue
        for a,b,c in product(*(range(n+1) for n in remaining)):
            poly=ip_prod([scalars[0]]*a+[scalars[1]]*b+[scalars[2]]*c+
                         [dots[0]]*e12+[dots[1]]*e13+[dots[2]]*e23+[omega]*h)
            result.append([(yindex(key,y_lookup),value) for key,value in poly.items()])
    assert len(result)==99
    return result


def invariant_gram_and_cross(polys,gram):
    shape=(14,14,14)
    cross=[]
    for p in polys:
        dense=[0]*prod(shape)
        for j,value in p:
            dense[j]=value
        for axis in range(3):
            dense=axis_transform(dense,shape,axis,gram)
        cross.append(dense)
    inv_gram=[[sum(v*cross_row[j] for j,v in p) for p in polys]
              for cross_row in cross]
    assert all(inv_gram[i][j]==inv_gram[j][i]
               for i in range(len(polys)) for j in range(i))
    return inv_gram,cross



def projection_controls(cross, ylookup):
    vectors=[quat(i)[1:] for i in range(3)]
    a=ip_variable(0,1)
    b=ip_variable(1,1)
    c=ip_variable(1,2)
    d=ip_variable(2,3)
    sqnorm=qdot(vectors[0],vectors[0])
    pairing=qdot(vectors[0],vectors[1])
    signs=((0,1,2,1),(1,2,0,1),(2,0,1,1),
           (0,2,1,-1),(2,1,0,-1),(1,0,2,-1))
    omega=ip_add(*((ip_prod([vectors[0][i],vectors[1][j],vectors[2][k]]),sign)
                   for i,j,k,sign in signs))
    cases=((a,{},1),(ip_mul(a,a),sqnorm,3),
           (ip_mul(a,b),pairing,3),(ip_prod([a,c,d]),omega,6))
    for original,expected,denominator in cases:
        assert len(original)==1
        key,value=next(iter(original.items()))
        assert value==1
        column=yindex(key,ylookup)
        expected_indices=[(yindex(k,ylookup),v) for k,v in expected.items()]
        for row in cross:
            assert denominator*row[column]==sum(v*row[j] for j,v in expected_indices)

def inverse_integer(matrix):
    size=len(matrix)
    rows=[[F(x) for x in row]+[F(i==j) for j in range(size)]
          for i,row in enumerate(matrix)]
    for i in range(size):
        pivot=rows[i][i]
        assert pivot>0, "Invariant Haar Gram must be positive definite"
        rows[i]=[x/pivot for x in rows[i]]
        for j in range(size):
            if i==j or not rows[j][i]:
                continue
            m=rows[j][i]
            rows[j]=[a-m*b for a,b in zip(rows[j],rows[i])]
    data,D=cleared([x for row in rows for x in row[size:]])
    inverse=[[(j,data[i*size+j]) for j in range(size) if data[i*size+j]]
             for i in range(size)]
    return inverse,D


def left_multiply_rows(data,width,rows):
    result=[]
    for row in rows:
        starts=[(j*width,v) for j,v in row]
        result.extend(sum(v*data[start+i] for start,v in starts)
                      for i in range(width))
    return result


def read_H(directory,coefs):
    manifest=json.loads((directory/"manifest.json").read_text())
    assert manifest["format"]=="N41-full-cartesian-H-v1"
    assert manifest["fixture_numerators"]==[list(x) for x in FIXTURE]
    assert manifest["fixture_denominator"]==5 and manifest["cap"]==2
    assert manifest["coefficient_grid"]==GRID
    assert manifest["coefficients"]==list(map(str,coefs))
    assert manifest["counts"]==list(COUNTS)
    path=directory/"H.csv"
    assert sha(path)==manifest["H_sha256"]
    ykeys,gkeys=basis(2),basis(8)
    assert (len(ykeys),len(gkeys))==(14,285)
    ylookup={key:i for i,key in enumerate(ykeys)}
    glookup={key:i for i,key in enumerate(gkeys)}
    data=[0]*prod(COUNTS)
    last=-1
    count=0
    with path.open() as stream:
        reader=csv.DictReader(stream)
        assert reader.fieldnames==["packed_exponents","numerator"]
        for row in reader:
            key=int(row["packed_exponents"],16)
            value=int(row["numerator"])
            assert key>last and value
            check_key(key)
            position=yindex(key,ylookup)*285+glookup[(key>>48)&65535]
            assert data[position]==0
            data[position]=value
            last=key
            count+=1
    assert count==manifest["support"] and count>0
    denom=int(manifest["denominator"])
    assert denom>0
    return data,denom,ykeys,gkeys,ylookup


def gram_contract(directory,outdir):
    outdir.mkdir(exist_ok=False)
    coefs=physical_coefficients()
    H,DH,ykeys,gkeys,ylookup=read_H(directory,coefs)
    ymean,Dymean=moment_vector(ykeys,coefs)
    gmean,Dgmean=moment_vector(gkeys,coefs)
    yg,Dyg=moment_gram(ykeys,coefs)
    gg,Dgg=moment_gram(gkeys,coefs)
    y_haar,Dyh=moment_gram(ykeys,(F(1),)+(F(0),)*16)

    # The first two moments integrate Y before forming the shared-g Gram.
    mg=H
    shape=COUNTS
    for _ in range(3):
        mg=mean_transform(mg,shape,0,ymean)
        shape=shape[1:]
    Dmg=DH*Dymean**3
    M=F(dot(mg,gmean),Dmg*Dgmean)
    Z=F(quadratic(mg,(285,),[gg]),Dmg**2*Dgg)
    hbar=mean_transform(H,COUNTS,3,gmean)
    Dhbar=DH*Dgmean
    U=F(quadratic(hbar,(14,14,14),[yg]*3),Dhbar**2*Dyg**3)
    V=F(quadratic(H,COUNTS,[yg,yg,yg,gg]),DH**2*Dyg**3*Dgg)

    # Actual common Haar-conjugation projection from its invariant subspace,
    # using Cartesian monomials and a constant positive Haar Gram.
    polys=invariant_basis(ylookup)
    gh,Qh=invariant_gram_and_cross(polys,y_haar)
    projection_controls(Qh,ylookup)
    inv,Dinv=inverse_integer(gh)
    cross=[[(j,v) for j,v in enumerate(row) if v] for row in Qh]
    rhs=left_multiply_rows(H,285,cross)
    PH=left_multiply_rows(rhs,285,inv)
    gh_sparse=[[(j,v) for j,v in enumerate(row) if v] for row in gh]
    assert left_multiply_rows(PH,285,gh_sparse)==[Dinv*v for v in rhs]
    DPH=DH*Dinv
    del H,Qh,cross,rhs
    gmag,_=invariant_gram_and_cross(polys,yg)
    gmag_sparse=[[(j,v) for j,v in enumerate(row) if v] for row in gmag]
    pbar=mean_transform(PH,(99,285),1,gmean)
    Dpbar=DPH*Dgmean
    U0=F(quadratic(pbar,(99,),[gmag_sparse]),Dpbar**2*Dyg**3)
    V0=F(quadratic(PH,(99,285),[gmag_sparse,gg]),DPH**2*Dyg**3*Dgg)
    values=(M,Z,U,V,U0,V0)
    path=outdir/"moments.csv"
    with path.open("x",newline="") as out:
        writer=csv.writer(out,lineterminator="\n")
        writer.writerow(("moment","re_num","re_den","im_num","im_den"))
        writer.writerows((label,value.numerator,value.denominator,0,1)
                         for label,value in zip(MOMENTS,values))
    (outdir/"receipt.json").write_text(json.dumps({
        "H_sha256": sha(directory/"H.csv"), "moments_sha256": sha(path),
        "invariant_dimension": len(polys), "Haar_gram_axis_denominator": str(Dyh),
        "invariant_inverse_denominator": str(Dinv),
        "coefficient_denominator": str(DH),
        "projection_normal_equations_exact": True
    },indent=2,sort_keys=True)+"\n")
    print("Six exact moments; 99-dimensional invariant Gram and exact projection equations pass.")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest="command",required=True)
    gen=commands.add_parser("generate")
    gen.add_argument("directory",type=Path)
    moments=commands.add_parser("moments")
    moments.add_argument("directory",type=Path)
    moments.add_argument("output",type=Path)
    args=parser.parse_args()
    if args.command=="generate":
        generate(args.directory)
    else:
        gram_contract(args.directory,args.output)


if __name__=="__main__":
    main()
