"""Independent exact C0r arithmetic: explicit retained quadratic and all-axis forms."""
import csv
import sys
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt

N=10
Q=2**80
X=F(11949,10000)
SIDE=N+1
LABELS=list(product(range(SIDE),repeat=3))
FIELDS=("K","BTT_lo","BTT_hi","BTR_lo","BTR_hi","Ball_lo","Ball_hi","eta_pair_hi",
        "mT_hi","mL_hi","eta_Z_hi","Htail_hi","Hfull_hi","joined_row_hi",
        "e0_charge_hi","e_charge_hi","u_charge_hi","w0_charge_hi","w_charge_hi",
        "budget_le_0.01","c0_improved")
OLD={2:F("0.797456"),3:F("0.051205"),4:F("0.002262"),5:F("0.000072745")}


def bessel_bounds(n):
    low=sum(X**(n+2*k)/(factorial(k)*factorial(n+k+1)) for k in range(49))
    first=X**(n+98)/(factorial(49)*factorial(n+50))
    ratio=X**2/(50*(51+n))
    assert ratio<1
    return low,low+first/(1-ratio)


def grid(v,upper):
    scaled=v*Q
    num,den=scaled.numerator,scaled.denominator
    return -(-num//den) if upper else num//den


def root_grid(v,upper):
    assert v>=0
    scaled=v*Q*Q
    r=isqrt(scaled.numerator//scaled.denominator)
    if upper and F(r*r)<scaled:
        r+=1
    return r


def integrated_coefficients(upper):
    zero_lo,zero_hi=bessel_bounds(0)
    table=[Q]
    for n in range(1,2*N+1):
        lo,hi=bessel_bounds(n)
        table.append(grid(hi/zero_lo if upper else lo/zero_hi,upper))
    return [F(x,Q) for x in table]


def index(a,b,c):
    return (a*SIDE+b)*SIDE+c


def apply_axes(vec,G):
    # Use independent explicit slice contractions along each axis.
    first=[0]*len(vec)
    second=[0]*len(vec)
    final=[0]*len(vec)
    for a,b,c in LABELS:
        first[index(a,b,c)]=sum(G[a][r]*vec[index(r,b,c)] for r in range(SIDE))
    for a,b,c in LABELS:
        second[index(a,b,c)]=sum(G[b][r]*first[index(a,r,c)] for r in range(SIDE))
    for a,b,c in LABELS:
        final[index(a,b,c)]=sum(G[c][r]*second[index(a,b,r)] for r in range(SIDE))
    return final


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def endpoint(upper):
    alpha=integrated_coefficients(upper)
    w=[(n+1)*alpha[n]**2 for n in range(SIDE)]
    R=[[F(0)]*SIDE for _ in range(SIDE)]
    G=[[0]*SIDE for _ in range(SIDE)]
    for n,m in product(range(SIDE),repeat=2):
        spin=range(abs(n-m),n+m+1,2)
        assert sum(j+1 for j in spin)==(n+1)*(m+1)
        R[n][m]=sum((j+1)*alpha[j]**2 for j in spin)/((n+1)*(m+1))
        value=Q*sum((j+1)*alpha[j] for j in spin)
        assert value.denominator==1
        G[n][m]=int(value)
    for n in range(SIDE):
        assert R[n][0]==alpha[n]**2
        assert F(G[0][n],Q)==(n+1)*alpha[n]
    gamma=[root_grid((w[a]*w[b]*w[c])**2*R[a][c]*R[b][c],upper) for a,b,c in LABELS]
    transformed=apply_axes(gamma,G)
    all_integer=dot(gamma,transformed)
    weights=[G[0][a]*G[0][b]*G[0][c] for a,b,c in LABELS]
    mean_all=dot(gamma,weights)
    results={}
    for cap in range(1,6):
        low_indices=[i for i,l in enumerate(LABELS) if max(l)<=cap]
        low_set=set(low_indices)
        low=[x if i in low_set else 0 for i,x in enumerate(gamma)]
        tail=[x-y for x,y in zip(gamma,low)]
        # Direct independent retained quadratic form, with no axis intermediates.
        low_integer=0
        for i in low_indices:
            a,b,c=LABELS[i]
            for j in low_indices:
                u,v,wj=LABELS[j]
                low_integer+=gamma[i]*gamma[j]*G[a][u]*G[b][v]*G[c][wj]
        cross_integer=dot(low,transformed)-low_integer
        tail_integer=all_integer-low_integer-2*cross_integer
        tail_transformed=apply_axes(tail,G)
        assert dot(tail,tail_transformed)==tail_integer
        assert dot(low,tail_transformed)==cross_integer
        mean_low=dot(low,weights)
        mean_tail=dot(tail,weights)
        assert mean_all==mean_low+mean_tail
        assert low_integer>=0 and cross_integer>=0 and tail_integer>=0
        results[cap]=(F(tail_integer,Q**5),F(cross_integer,Q**5),F(all_integer,Q**5),
                      F(mean_tail,Q**4),F(mean_low,Q**4))
    return alpha,w,results


def main(path):
    _,_,lower=endpoint(False)
    ap,w,upper=endpoint(True)
    u_w=(N+2)*(X**(N+1)/factorial(N+2))**2/(1-X**2/((N+2)*(N+3)))
    W=sum(w)+u_w
    u_g=X**(2*N+1)/factorial(2*N+1)/(1-X/(2*N+2))
    G_star=sum((r+1)*ap[r] for r in range(2*N+1))+u_g
    O6=6*u_w*W**5*G_star**3
    u_m=(N+2)**2*(X**(N+1)/factorial(N+2))**3/(1-X**3/((N+2)**2*(N+3)))
    W_m=sum(w[n]*(n+1)*ap[n] for n in range(SIDE))+u_m
    Om=3*u_m*W_m**2
    with open(path,"x",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(FIELDS)
        for cap in range(1,6):
            lo=lower[cap]
            hi=upper[cap]
            assert all(a<=b for a,b in zip(lo,hi))
            O3=3*u_w*W**2*sum(w[:cap+1])**3*G_star**3
            BTT=hi[0]+O6
            BTR=hi[1]+O3
            Ball=hi[2]+O6
            eta=hi[0]+2*hi[1]+O6
            mt,ml=hi[3]+Om,hi[4]
            eta_z=2*mt*ml+mt*mt
            ht,hf=F(root_grid(BTT,True),Q),F(root_grid(Ball,True),Q)
            dr=2*ht*hf
            square=mt*(F(72,25)+mt)
            den=F(14,25)**2
            charges=[(eta+(1+F(".045"))*square)/den,(eta+(1+F(".09"))*square)/den,
                     (eta_z+(1+F(".05"))*square)/den,
                     (2*eta+eta_z+(1-F(".07"))*square)/den,
                     (2*eta+eta_z+(1-F(".22"))*square)/den]
            improved="" if cap==1 else int(eta<OLD[cap] and dr<OLD[cap])
            writer.writerow((cap,lo[0],BTT,lo[1],BTR,lo[2],Ball,eta,mt,ml,eta_z,ht,hf,dr,
                             *charges,int(max(charges)<=F(1,100)),improved))


if __name__=="__main__":
    main(sys.argv[1])
