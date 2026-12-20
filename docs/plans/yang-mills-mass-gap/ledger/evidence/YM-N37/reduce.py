#!/usr/bin/env python3
"""Exact CRT reconstruction and N36b positive normalized Gram enclosures."""
import argparse
import csv
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import lcm, isqrt
import sys

GRID = ("0", "1/10", "1/2")
SCALES = {"0": (1, 1), "1/10": (20, 22), "1/2": (4, 6)}
SIZE = 8
TUPLES = tuple(combinations_with_replacement(range(SIZE), 4))
LENGTHS = (0, 4, 4, 6, 4, 6, 6, 6)
SORTED = {v: tuple(sorted(v)) for v in product(range(SIZE), repeat=4)}
IDENTITY = [[F(i == j) for j in range(SIZE)] for i in range(SIZE)]


def is_prime(p):
    return p > 2 and p % 2 == 1 and all(p % d for d in range(3, isqrt(p)+1, 2))


def reconstruct(path):
    rows = {}
    moduli = set()
    with open(path, newline="") as stream:
        for row in csv.DictReader(stream):
            key = (row["beta"], tuple(int(row[x]) for x in ("i","j","k","l")))
            p, residue = int(row["prime"]), int(row["residue"])
            assert key[0] in GRID and key[1] in TUPLES
            assert (key, p) not in rows and 0 <= residue < p
            rows[key, p] = residue
            moduli.add(p)
    p, q = sorted(moduli)
    assert all(k > 2**30 and k % 8 == 7 and is_prime(k) for k in (p,q))
    assert p*q > 2*16*192**3*22**6
    assert len(rows) == len(GRID)*len(TUPLES)*2
    output = {}
    for beta in GRID:
        scale, bound = SCALES[beta]
        denominator = 192**3*scale**6
        for ids in TUPLES:
            key = (beta, ids)
            x = rows[key,p]
            x += p*((rows[key,q]-x)*pow(p,-1,q)%q)
            if 2*x > p*q:
                x -= p*q
            assert abs(x) <= 16*192**3*bound**6
            output[key] = F(x, denominator)
    return output


def read_moments(path):
    matrix = {}
    with open(path, newline="") as stream:
        for row in csv.DictReader(stream):
            key = (str(F(row["beta"])), tuple(int(row[x]) for x in ("i","j","k","l")))
            assert key not in matrix and key[0] in GRID and key[1] in TUPLES
            matrix[key] = F(row["moment"])
    assert len(matrix) == len(GRID)*len(TUPLES)
    return matrix


def integerize(values):
    denominator = lcm(*(v.denominator for v in values))
    return [v.numerator*(denominator//v.denominator) for v in values], denominator


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def mv(a,v):
    return [sum(x*y for x,y in zip(row,v)) for row in a]


def scale(a,factor):
    return [[x*factor for x in row] for row in a]


def difference(a,b):
    return [[x-y for x,y in zip(r,s)] for r,s in zip(a,b)]


def positive(a):
    """Fraction-free exact Sylvester check."""
    assert all(a[i][j] == a[j][i] for i in range(SIZE) for j in range(SIZE))
    vals,_ = integerize([x for row in a for x in row])
    work = [vals[i*SIZE:(i+1)*SIZE] for i in range(SIZE)]
    prev = 1
    for k in range(SIZE):
        pivot = work[k][k]
        if pivot <= 0:
            return False
        for i in range(k+1,SIZE):
            for j in range(k+1,SIZE):
                work[i][j], rem = divmod(pivot*work[i][j]-work[i][k]*work[k][j],prev)
                assert rem == 0
        prev = pivot
    return True


def times(p,q):
    a,b,c,d=p
    e,f,g,h=q
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g+c*e+d*f-b*h,a*h+d*e+b*g-c*f)


def adjoint(q):
    return (q[0],-q[1],-q[2],-q[3])


def features(b):
    q1,q2,q3=b
    a=times(adjoint(q1),adjoint(q3))
    return [F(1),2*q1[0],2*q2[0],2*times(q1,adjoint(q2))[0],
            2*q3[0],2*a[0],2*times(adjoint(q2),q3)[0],2*times(a,q2)[0]]


def pins():
    for signs in product((1,-1),repeat=3):
        yield "".join("+" if x==1 else "-" for x in signs), tuple((F(x),F(0),F(0),F(0)) for x in signs)
    yield "generic", ((F(1,2),)*4,(F(3,5),F(4,5),F(0),F(0)),(F(0),F(1,3),F(2,3),F(2,3)))


def gram(tensor,numer,denom,n):
    radius=2*sum(abs(x) for x in denom[1:])
    if denom[0] <= radius:
        return None,None
    eps=radius/denom[0]
    num_int,num_scale=integerize(numer)
    if n==1:
        rec_int,rec_scale=[1]+[0]*7,F(1)/denom[0]
    else:
        coeff=[denom[0], *(-x for x in denom[1:])]
        rec_int,divisor=integerize(coeff)
        rec_scale=1/(F(divisor)*denom[0]**2)
    int_tensor,tensor_scale = tensor
    factor=rec_scale/(num_scale*tensor_scale)
    out=[[F(0) for _ in range(SIZE)] for _ in range(SIZE)]
    for i in range(SIZE):
        for j in range(i,SIZE):
            value=sum(num_int[k]*rec_int[l]*int_tensor[SORTED[i,j,k,l]]
                      for k in range(SIZE) for l in range(SIZE) if rec_int[l])
            out[i][j]=out[j][i]=factor*value
    return out,eps**n


def rational_tensor(moments,beta):
    values=[moments[beta,ids] for ids in TUPLES]
    scaled,denominator=integerize(values)
    return dict(zip(TUPLES,scaled)), denominator


def ceil12(x):
    units=10**12
    scaled=x*units
    k=-(-scaled.numerator//scaled.denominator)
    return f"{k//units}.{k%units:012d}"


def hellinger(beta,P):
    x=24*beta*P
    target=F(21,20)**2*((1+2*beta)**9*(1+beta)**6)**P
    term=F(1)
    lower=term
    m=1
    while True:
        term *= x/m
        lower += term
        if lower > target:
            return "FAIL"
        if x < m+2:
            upper=lower+term*x/(m+1)/(1-x/(m+2))
            if upper <= target:
                return "PASS"
        if m>=1000:
            return "UNRESOLVED"
        m+=1


def reduce(moments, writer):
    q0,eta=F(1,2),F(1,50)
    modes=[[F(i==j==0) for j in range(SIZE)] for i in range(SIZE)]
    for label in GRID:
        beta=F(label)
        S=[[moments[label, SORTED[i,j,0,0]] for j in range(SIZE)] for i in range(SIZE)]
        assert positive(S)
        e=beta/(4*(1+beta))
        C=[[e**LENGTHS[i] if i==j else F(0) for j in range(SIZE)] for i in range(SIZE)]
        A=[None,C]
        sc=mm(S,C)
        for _ in range(2,19):
            A.append(mm(A[-1],sc))
        tensor=rational_tensor(moments,label)
        for P in (9,18):
            t=P//3
            hstatus=hellinger(beta,P)
            for name,b in pins():
                assert all(sum(x*x for x in quat)==1 for quat in b)
                f=features(b)
                h=F(1)
                for quat in b:
                    h*=1+beta/2*(1+quat[0])
                c=[None]+[[h*x for x in mv(A[l],f)] for l in range(1,P+1)]
                Z=h*sum(x*y for x,y in zip(f,c[P]))
                assert Z>0
                m=[x/Z for x in mv(S,c[P-t])]
                assert sum(x*y for x,y in zip(m,c[t]))==1
                for j in (1,2):
                    assert mv(A[j],m)==[x/Z for x in c[P-t+j]]
                    assert mv(A[j],mv(S,c[t-j]))==c[t]
                for n in (1,2):
                    G0,dG=gram(tensor,c[P-t],c[t],n)
                    J1,d1=gram(tensor,c[t-1],c[P-t+1],n)
                    J2,d2=gram(tensor,c[t-2],c[P-t+2],n)
                    if any(v is None for v in (G0,J1,J2)):
                        writer.writerow((label,P,name,n,"","","","PASS","UNRESOLVED",hstatus))
                        continue
                    G=scale(G0,1/Z)
                    B1=scale(mm(mm(A[1],J1),A[1]),Z)
                    B2=scale(mm(mm(A[2],J2),A[2]),Z)
                    if beta==0:
                        assert G==IDENTITY and B1==modes and B2==modes and dG==d1==d2==0
                    # N36b (1) with reciprocal residuals in relative PSD order.
                    bound=difference(scale(B1,(1+q0)/(1-d1)),scale(B2,1/(1+d2)))
                    pencil=difference(scale(G,(q0+eta)*(1-dG)),mm(mm(G,bound),G))
                    passed=positive(G) and positive(pencil)
                    writer.writerow((label,P,name,n,ceil12(dG),ceil12(d1),ceil12(d2),
                                     "PASS","PASS" if passed else "UNRESOLVED",hstatus))
                    sys.stdout.flush()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--reference",required=True)
    parser.add_argument("--cuda")
    args=parser.parse_args()
    reference=read_moments(args.reference)
    if args.cuda:
        actual=reconstruct(args.cuda)
        assert actual==reference, "Independent tensor discrepancy"
    # Reference-only mode is development of the normalized arithmetic; final
    # claims also require the frozen modular comparison.
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(("beta","P","pin","order","deltaG_upper","delta1_upper","delta2_upper",
                     "constant","pencil","H_budget"))
    reduce(reference,writer)


if __name__=="__main__":
    main()
