"""Independent direct evaluation of the N41F1 Fourier-to-chart basis.

The spin matrices and embeddings use finite binomial expansions.
No harmonic, null-vector, physical corner, or prior D0d moment source is used.
"""
import csv
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import product
from math import comb, lcm
from pathlib import Path
import sys


ZERO = (F(0), F(0))
ONE = (F(1), F(0))
EXPONENTS = ("a1", "a2", "a3", "p", "q", "r", "omega")
KEY_FIELDS = ("j1", "j2", "j3", "R1", "R2", "R3")
PART_FIELDS = ("re_num", "re_den", "im_num", "im_den")
POINTS_DIGEST = "21df3f3090b429c8ad83efe59d043f1bdcd02734b3397be9ff1184d22484e96c"
BASIS_DIGEST = "3e42e553b514b01f7d8e82f5cb8f11c10f9f681afed75f872e31bef43a115c3c"
MATRIX_DIGEST = "f0870cc52b099f33dd0ed9c3da0be692969c5fd1eba1d9374bb8e8387abb2a70"


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def times(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def scale(x, c):
    return c*x[0], c*x[1]


def power(x, n):
    result = ONE
    for _ in range(n):
        result = times(result, x)
    return result


def summation(values):
    result = ZERO
    for value in values:
        result = plus(result, value)
    return result


def multiply_many(values):
    result = ONE
    for value in values:
        result = times(result, value)
    return result


def binom(n, k):
    return comb(n, k) if 0 <= k <= n else 0


@cache
def column(n, m, r, a):
    """Direct coefficient of t^a after common raising-coordinate substitution.

    The highest polynomial is (X0 Y1-X1 Y0)^k X0^(n-k)Y0^(m-k).
    Substitute X0+tX1,Y0+tY1, and divide the t^a coefficient by binom(r,a).
    This fixes the declared E0 scale without iterating its lowering rule.
    """
    k = (n+m-r)//2
    if r not in range(abs(n-m), n+m+1, 2) or not 0 <= a <= r:
        raise ValueError("inadmissible color column")
    result = {}
    for i in range(k+1):
        for l in range(n-k+1):
            weight = ((-1)**i * comb(k, i) * comb(n-k, l)
                      * binom(m-k, a-l))
            if weight:
                index = i+l, k-i+a-l
                result[index] = result.get(index, F(0))+F(weight, comb(r, a))
    return {index: weight for index, weight in result.items() if weight}


@cache
def forward_spin(q, n):
    """Direct polynomial expansion of both transformed fundamental columns."""
    a, b, c, d = q
    A, B, C, D = (a,b), (c,d), (-c,d), (a,-b)
    coefficients = {}
    for j in range(n+1):
        for k in range(n-j+1):
            for l in range(j+1):
                term = multiply_many((power(A,n-j-k),power(C,k),
                                      power(B,j-l),power(D,l)))
                index = k+l, j
                coefficients[index] = plus(coefficients.get(index,ZERO),
                                           scale(term,comb(n-j,k)*comb(j,l)))
    return coefficients


@cache
def color_values(q, n, R):
    matrix = forward_spin(q, n)
    values = []
    for A in range(R+1):
        vec = column(n,n,R,A)
        norm = sum(F(c*c, comb(n,i)*comb(n,k))
                   for (i,k),c in vec.items())
        value = summation(scale(matrix[i,n-k],
                                c*(-1)**(n-k)/(norm*comb(n,i)))
                          for (i,k),c in vec.items())
        values.append(value)
    return tuple(values)


@cache
def singlet_dual(R, S, T, euclidean=False):
    vec = {}
    for p in range(T+1):
        for (i,j),c in column(R,S,T,p).items():
            vec[i,j,T-p] = c*(-1)**p*comb(T,p)
    metric = {A: F(1,comb(R,A[0])*comb(S,A[1])*comb(T,A[2]))
              if not euclidean else F(1) for A in vec}
    norm = sum(c*c*metric[A] for A,c in vec.items())
    return tuple((A,c*metric[A]/norm) for A,c in vec.items())


def evaluate(qs, key, euclidean=False):
    js, rs = key[:3], key[3:]
    vals = tuple(color_values(q,j,R) for q,j,R in zip(qs,js,rs))
    return summation(scale(multiply_many(vals[i][a] for i,a in enumerate(A)),w)
                     for A,w in singlet_dual(*rs,euclidean))


def fourier_keys():
    return tuple(js+rs for js in product(range(3),repeat=3)
                 for rs in product(*(range(0,2*j+1,2) for j in js))
                 if abs(rs[0]-rs[1]) <= rs[2] <= rs[0]+rs[1])


def chart_keys():
    return tuple(e for e in product(range(3),range(3),range(3),
                                    range(3),range(3),range(3),range(2))
                 if max(e[0]+e[3]+e[4]+e[6],e[1]+e[3]+e[5]+e[6],
                        e[2]+e[4]+e[5]+e[6]) <= 2)


def read_locked(path, digest, header):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"unregistered input: {path.name}")
    with path.open(newline="") as fp:
        reader = csv.reader(fp)
        if tuple(next(reader)) != header:
            raise ValueError(f"schema: {path.name}")
        return list(reader)


def load_inputs(directory):
    point_header = ("row_id","grid_index","s","u","v","w","z","h",
                    *(f"x{rim}_{i}" for rim in ("12","13","23") for i in range(4)))
    rows = read_locked(directory/"points.csv",POINTS_DIGEST,point_header)
    basis_rows = read_locked(directory/"basis.csv",BASIS_DIGEST,("column",*EXPONENTS))
    matrix_rows = read_locked(directory/"matrix.csv",MATRIX_DIGEST,
                              ("row_id",*(f"c{i:03d}" for i in range(99))))
    if any(len(rows)!=99 or any(int(row[0])!=i for i,row in enumerate(rows))
           for rows in (rows,basis_rows,matrix_rows)):
        raise ValueError("incomplete locked inputs")
    quats = tuple(tuple(tuple(map(F,row[8+4*i:12+4*i])) for i in range(3))
                  for row in rows)
    if any(sum(x*x for x in q)!=1 for qs in quats for q in qs):
        raise ValueError("nonunit input")
    basis = tuple(tuple(map(int,row[1:])) for row in basis_rows)
    if set(basis)!=set(chart_keys()):
        raise ValueError("chart key coverage")
    matrix = [list(map(F,row[1:])) for row in matrix_rows]
    return quats,basis,matrix


def chart_values(qs, exponents):
    u,v,w = (q[1:] for q in qs)
    dot = lambda a,b: sum(x*y for x,y in zip(a,b))
    cross = (v[1]*w[2]-v[2]*w[1],v[2]*w[0]-v[0]*w[2],v[0]*w[1]-v[1]*w[0])
    values = (*[q[0] for q in qs],dot(u,v),dot(u,w),dot(v,w),dot(u,cross))
    answer = []
    for degrees in exponents:
        term = F(1)
        for x,j in zip(values,degrees):
            term *= x**j
        answer.append(term)
    return answer


def bareiss(matrix, rhs):
    """Fraction-free elimination on independently row-cleared augmented rows."""
    n = len(matrix)
    m = len(rhs[0])
    a = []
    for left,right in zip(matrix,rhs):
        row = left+right
        clearing = lcm(*(x.denominator for x in row))
        a.append([x.numerator*(clearing//x.denominator) for x in row])
    previous = 1
    for k in range(n-1):
        pivot_row = next((i for i in range(k,n) if a[i][k]),None)
        if pivot_row is None:
            raise ValueError("singular chart matrix")
        if pivot_row!=k:
            a[k],a[pivot_row] = a[pivot_row],a[k]
        pivot = a[k][k]
        for i in range(k+1,n):
            factor = a[i][k]
            for j in range(k+1,n+m):
                num = pivot*a[i][j]-factor*a[k][j]
                result,remainder = divmod(num,previous)
                if remainder:
                    raise ArithmeticError("nonexact Bareiss division")
                a[i][j] = result
            a[i][k] = 0
        previous = pivot
    if a[-1][n-1]==0:
        raise ValueError("singular chart matrix")
    x = [[F(0)]*m for _ in range(n)]
    for i in range(n-1,-1,-1):
        for c in range(m):
            subtotal = sum(a[i][j]*x[j][c] for j in range(i+1,n) if x[j][c])
            x[i][c] = (a[i][n+c]-subtotal)/F(a[i][i])
    return x


def csv_parts(z):
    return tuple(y for x in z for y in (x.numerator,x.denominator))


def run(input_dir, output_dir):
    quats,basis,matrix = load_inputs(input_dir)
    keys = fourier_keys()
    if len(keys)!=len(basis) or len(keys)!=99:
        raise ValueError("expected 99 Fourier and chart keys")
    direct=[]
    for qs,expected in zip(quats,matrix):
        if chart_values(qs,basis)!=expected:
            raise ValueError("locked matrix does not match direct invariant values")
        direct.append([evaluate(qs,key) for key in keys])
    with (output_dir/"direct.csv").open("x",newline="") as fp:
        writer = csv.writer(fp,lineterminator="\n")
        writer.writerow(("row_id",*KEY_FIELDS,*PART_FIELDS))
        for i,row in enumerate(direct):
            for key,z in zip(keys,row):
                writer.writerow((i,*key,*csv_parts(z)))
    rhs = [[x for z in row for x in z] for row in direct]
    solution = bareiss(matrix,rhs)
    coeffs={}
    for i,key in enumerate(keys):
        terms={e: tuple(solution[j][2*i:2*i+2])
               for j,e in enumerate(basis) if tuple(solution[j][2*i:2*i+2])!=ZERO}
        if not terms:
            raise ValueError("zero Fourier column")
        if any(max(0,e[0]+e[3]+e[4]+e[6]-key[0],
                   e[1]+e[3]+e[5]+e[6]-key[1],
                   e[2]+e[4]+e[5]+e[6]-key[2]) for e in terms):
            raise ValueError("Fourier column exceeds separate degree")
        coeffs[key]=terms
    for i,row in enumerate(matrix):
        features=dict(zip(basis,row))
        for j,key in enumerate(keys):
            predicted=summation(scale(z,features[e]) for e,z in coeffs[key].items())
            if predicted!=direct[i][j]:
                raise ValueError("exact chart residual")
    zero=(0,)*7
    radial_exp=(2,0,0,0,0,0,0)
    radial=(2,0,0,0,0,0)
    omega=(0,0,0,0,0,0,1)
    odd=(1,1,1,2,2,2)
    metric=(1,1,0,2,2,0)
    unit=lambda i: tuple(F(int(j==i)) for j in range(4))
    plus_q=(unit(1),unit(2),unit(3))
    minus_q=(unit(1),unit(2),tuple(-x for x in unit(3)))
    orig_radial=coeffs[radial]
    if coeffs[(0,)*6]!={zero:ONE}:
        raise ValueError("constant control")
    if orig_radial!={zero:(F(-1,3),F(0)),radial_exp:(F(4,3),F(0))}:
        raise ValueError("radial trace subtraction")
    if set(coeffs[odd])!={omega}:
        raise ValueError("odd orientation support")
    z=evaluate(plus_q,odd)
    if z==ZERO or evaluate(minus_q,odd)!=scale(z,-1):
        raise ValueError("odd orientation mutation")
    if not any(evaluate(qs,metric)!=evaluate(qs,metric,True) for qs in quats):
        raise ValueError("Euclidean metric mutation invisible")
    with (output_dir/"coefficients.csv").open("x",newline="") as fp:
        writer = csv.writer(fp,lineterminator="\n")
        writer.writerow((*KEY_FIELDS,*EXPONENTS,*PART_FIELDS))
        for key,terms in coeffs.items():
            for e,z in sorted(terms.items()):
                writer.writerow((*key,*e,*csv_parts(z)))
    print("9801 direct invariant-feature checks, 9801 independent complex residuals, "
          f"{sum(map(len,coeffs.values()))} nonzero coefficients, all structural controls")


if __name__=="__main__":
    if len(sys.argv)!=3:
        sys.exit("usage: invariant_direct_check.py LOCKED_INPUT_DIR NEW_OUTPUT_DIR")
    destination=Path(sys.argv[2])
    destination.mkdir(exist_ok=False)
    run(Path(sys.argv[1]),destination)

