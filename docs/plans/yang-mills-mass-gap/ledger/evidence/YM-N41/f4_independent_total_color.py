"""Independent exact total ancestor-color map and reduced pair reconstruction."""
import csv
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, gcd, prod
from pathlib import Path
import sys

from invariant_direct_check import ZERO,ONE,plus,times,scale,column,forward_spin,fourier_keys


RAW_HEADER=("n1","p1","q1","n2","p2","q2","n3","p3","q3")
TOTAL_HEADER=("n1","n2","n3","r1","r2","r3","ell","R","A")
MAP_HEADER=(*RAW_HEADER,"tn1","tn2","tn3","r1","r2","r3","ell","R","A","num","den")
PARTS=("re_num","re_den","im_num","im_den")
MEAN_HEADER=(*TOTAL_HEADER,*PARTS)
PAIR_HEADER=("moment",*(f"l_{k}" for k in TOTAL_HEADER),
             *(f"r_{k}" for k in TOTAL_HEADER),*PARTS)
FOURIER_HEADER=("j1","j2","j3","R1","R2","R3","moment",*PARTS)
MOMENTS=("M","Z","U","V","U0","V0")
LOCAL=tuple((n,i,j) for n in range(2) for i,j in product(range(n+1),repeat=2))
RAWS=tuple(tuple(x for local in triple for x in local)
           for triple in product(LOCAL,repeat=3))


def channels(n,m):
    return range(abs(n-m),n+m+1,2)


def split_raw(key):
    return tuple(key[i:i+3] for i in (0,3,6))


@cache
def dual(n,m,r,a,i,j):
    """Actual coefficient of weighted dual from a closed column norm."""
    vec=column(n,m,r,a)
    c=vec.get((i,j),F(0))
    if not c:
        return F(0)
    norm=sum(x*x/F(comb(n,p)*comb(m,q)) for (p,q),x in vec.items())
    return c/(norm*comb(n,i)*comb(m,j))


@cache
def local_transforms(label):
    n,i,j=label
    t=(-1)**j*comb(n,j)
    out=[]
    for r in channels(n,n):
        a=i-j+r//2
        if not 0<=a<=r:
            continue
        c=column(n,n,r,a).get((i,n-j),F(0))
        if c:
            out.append((r,a,c/t,dual(n,n,r,a,i,n-j)*t))
    return tuple(out)


def coupling(n,i,m,j):
    for r in channels(n,m):
        a=i+j-(n+m-r)//2
        if 0<=a<=r:
            c=column(n,m,r,a).get((i,j),F(0))
            if c:
                yield r,a,c,dual(n,m,r,a,i,j)


def transforms(raw):
    local=split_raw(raw)
    ns=tuple(label[0] for label in local)
    for t in product(*(local_transforms(label) for label in local)):
        (r1,a1,f1,b1),(r2,a2,f2,b2),(r3,a3,f3,b3)=t
        for ell,b,c,d in coupling(r1,a1,r2,a2):
            for R,A,e,f in coupling(ell,b,r3,a3):
                target=ns+(r1,r2,r3,ell,R,A)
                yield target,f1*f2*f3*c*e,b1*b2*b3*d*f


def map_tables():
    forward={}
    inverse={}
    for raw in RAWS:
        fwd={}
        for total,f,b in transforms(raw):
            if total in fwd:
                raise ValueError("duplicate independent coupling channel")
            fwd[total]=f
            inverse.setdefault(total,{})[raw]=b
        forward[raw]=fwd
    if len(forward)!=125 or len(inverse)!=125:
        raise ValueError("representation dimensions")
    totals=tuple(sorted(inverse))
    for raw,targets in forward.items():
        v={}
        weight=sum(i-j for _,i,j in split_raw(raw))
        for key,c in targets.items():
            if key[-1]-key[-2]//2!=weight:
                raise ValueError("coupling changed total weight")
            for image,d in inverse[key].items():
                v[image]=v.get(image,F(0))+c*d
        if {k:c for k,c in v.items() if c}!={raw:F(1)}:
            raise ValueError("raw to total composition")
    for total,targets in inverse.items():
        v={}
        for raw,c in targets.items():
            for image,d in forward[raw].items():
                v[image]=v.get(image,F(0))+c*d
        if {k:c for k,c in v.items() if c}!={total:F(1)}:
            raise ValueError("total to raw composition")
    multiplicities=tuple(sum(key[-2:]==(R,R//2) for key in totals)
                         for R in (0,2,4,6))
    if multiplicities!=(15,21,8,1):
        raise ValueError("wrong integer color multiplicity")
    return forward,inverse,totals


def add_entry(table,key,z):
    value=plus(table.get(key,ZERO),z)
    if value==ZERO:
        table.pop(key,None)
    else:
        table[key]=value


def gaussian_prod(values):
    result=ONE
    for value in values:
        result=times(result,value)
    return result


def qfix(*q):
    return tuple(F(x,5) for x in q)


Q=qfix(1,2,2,4)
P=qfix(2,1,-4,2)
V=qfix(2,-4,2,1)


def conjugated(s,x):
    M=forward_spin(s,1)
    X=forward_spin(x,1)
    sinv=(s[0],*(-v for v in s[1:]))
    R=forward_spin(sinv,1)
    out={}
    for i,j in product(range(2),repeat=2):
        value=ZERO
        for k,l in product(range(2),repeat=2):
            value=plus(value,gaussian_prod((M[i,k],X[k,l],R[l,j])))
        out[i,j]=value
    return (*out[0,0],*out[0,1])


def eval_raw(raw,qs):
    return gaussian_prod(forward_spin(q,n)[i,j]
                         for (n,i,j),q in zip(split_raw(raw),qs))


def eval_total(total,qs,inverse):
    val=ZERO
    for raw,c in inverse[total].items():
        val=plus(val,scale(eval_raw(raw,qs),c))
    return val


def rotation_controls(inverse,totals):
    qs=(Q,P,V)
    s=P
    rotated=tuple(conjugated(s,x) for x in qs)
    for key in totals:
        R,A=key[-2:]
        value=ZERO
        for B in range(R+1):
            new_key=(*key[:-1],B)
            value=plus(value,times(forward_spin(s,R)[A,B],eval_total(new_key,qs,inverse)))
        if eval_total(key,rotated,inverse)!=value:
            raise ValueError("independent coupled function equivariance")
    for R in (0,2,4,6):
        vec=column(R,R,0,0)
        center=R//2
        c=vec[center,center]
        d=dual(R,R,0,0,center,center)
        if c*d!=F(1,R+1):
            raise ValueError("coefficient Haar center diagonal")
        if R and ((0,0) in vec or d==0):
            raise ValueError("wrong center magnetic position")
    # Independent metric mutation: opposite pairs of a spin-one singlet.
    I0=column(2,2,0,0)[0,2]
    I1=column(2,2,0,0)[1,1]
    J0=dual(2,2,0,0,0,2)
    J1=dual(2,2,0,0,1,1)
    if J0/J1==I0/I1:
        raise ValueError("Euclidean coefficient metric mutation invisible")


@cache
def fused_local(left,right):
    n,i,j=left
    m,k,l=right
    out=[]
    for f,a,c,_ in coupling(n,i,m,k):
        offset=(n+m-f)//2
        b=j+l-offset
        if not 0<=b<=f:
            continue
        d=dual(n,m,f,b,j,l)
        if not d:
            continue
        for R,A,e,_ in local_transforms((f,a,b)):
            out.append((f,R,A,c*d*e))
    return tuple(out)


@cache
def invariant_singlet(rs,weights):
    R,S,T=rs
    A,B,C=weights
    if T not in channels(R,S):
        return F(0)
    p=T-C
    if not 0<=p<=T:
        return F(0)
    return column(R,S,T,p).get((A,B),F(0))*(-1)**p*comb(T,p)


def pair_to_fourier(table):
    result={}
    for (left,right),z in table.items():
        axes=tuple(fused_local(a,b) for a,b in zip(split_raw(left),split_raw(right)))
        for terms in product(*axes):
            js,rs,As=tuple(tuple(t[i] for t in terms) for i in range(3))
            c=invariant_singlet(rs,As)
            if c:
                add_entry(result,js+rs,scale(z,c*prod(t[3] for t in terms)))
    return result


def mean_to_fourier(table):
    result={}
    for raw,z in table.items():
        local=split_raw(raw)
        js=tuple(label[0] for label in local)
        for terms in product(*(local_transforms(label) for label in local)):
            rs,As=tuple(tuple(t[i] for t in terms) for i in range(2))
            c=invariant_singlet(rs,As)
            if c:
                add_entry(result,js+rs,scale(z,c*prod(t[2] for t in terms)))
    return result


def insert_outer(table,left,right,z,inverse):
    for raw_l,c in inverse[left].items():
        for raw_r,d in inverse[right].items():
            add_entry(table,(raw_l,raw_r),scale(z,c*d))


def reduced_pair_to_raw(reduced,inverse,central):
    table={}
    for (l,r),z in reduced.items():
        R,A=l[-2:]
        if r[-2:]!=(R,A) or A!=R//2:
            raise ValueError("noncentral coefficient pair")
        if central:
            insert_outer(table,l,r,scale(z,R+1),inverse)
        else:
            for B in range(R+1):
                # Coefficient-dual invariant singlet, not function-value I.
                ratio=F((-1)**((B-A)%2)*comb(R,A),comb(R,B))
                insert_outer(table,(*l[:-1],B),(*r[:-1],R-B),scale(z,ratio),inverse)
    return table


def central_controls(inverse):
    mu=(1,0,0,2,0,0,2,2,1)
    synthetic={(mu,mu):ONE}
    full=pair_to_fourier(reduced_pair_to_raw(synthetic,inverse,False))
    central=pair_to_fourier(reduced_pair_to_raw(synthetic,inverse,True))
    if not full or full!=central:
        raise ValueError("independent synthetic center projection")
    unweighted={}
    insert_outer(unweighted,mu,mu,ONE,inverse)
    if pair_to_fourier(unweighted)==full:
        raise ValueError("missing dimension factor mutation invisible")
    # An antisymmetric pair has identically zero product, but nonzero raw weight.
    l=(*mu[:-1],0)
    r=(*mu[:-1],1)
    anti={}
    insert_outer(anti,l,r,ONE,inverse)
    insert_outer(anti,r,l,scale(ONE,F(-1)),inverse)
    if not anti or pair_to_fourier(anti):
        raise ValueError("noninvariant zero-product control")
    if l[-1]+r[-1]==mu[-2]:
        raise ValueError("anti fixture has zero total weight")


def maps(output):
    forward,inverse,totals=map_tables()
    rotation_controls(inverse,totals)
    central_controls(inverse)
    output.mkdir(exist_ok=False)
    for name in ("forward","inverse"):
        with (output/(name+".csv")).open("x",newline="") as fp:
            writer=csv.writer(fp,lineterminator="\n")
            writer.writerow(MAP_HEADER)
            for raw,targets in forward.items():
                for total,f in sorted(targets.items()):
                    value=f if name=="forward" else inverse[total][raw]
                    writer.writerow((*raw,*total,value.numerator,value.denominator))
    print("125 dimensions, two exact inverse checks, all 125 rotated function "
          "values, center metric and product controls pass; "
          f"{sum(map(len,forward.values()))} nonzero entries per map")


def integer(s):
    x=int(s)
    if str(x)!=s:
        raise ValueError("noncanonical integer")
    return x


def frac(n,d):
    n,d=integer(n),integer(d)
    if d<=0 or gcd(n,d)!=1:
        raise ValueError("noncanonical rational")
    return F(n,d)


def complex_value(parts):
    return frac(*parts[:2]),frac(*parts[2:])


def read_reduced(directory,totals):
    means={}
    mean_keys=tuple(k for k in totals if k[-2:]==(0,0))
    with (directory/"reduced-mean.csv").open(newline="") as fp:
        reader=csv.reader(fp)
        if tuple(next(reader))!=MEAN_HEADER:
            raise ValueError("mean schema")
        for i,row in enumerate(reader):
            key=tuple(map(integer,row[:-4]))
            if len(row)!=len(MEAN_HEADER) or i>=len(mean_keys) or key!=mean_keys[i]:
                raise ValueError("mean key order")
            means[key]=complex_value(row[-4:])
    if len(means)!=15:
        raise ValueError("mean count")
    groups=tuple(tuple(k for k in totals if k[-2:]==(R,R//2)) for R in (0,2,4,6))
    expected=tuple((moment,l,r) for moment in MOMENTS[1:] for group in groups
                   for l in group for r in group)
    results={moment:{} for moment in MOMENTS[1:]}
    count=0
    with (directory/"reduced-pairs.csv").open(newline="") as fp:
        reader=csv.reader(fp)
        if tuple(next(reader))!=PAIR_HEADER:
            raise ValueError("pair schema")
        for i,row in enumerate(reader):
            key=(row[0],tuple(map(integer,row[1:10])),tuple(map(integer,row[10:19])))
            if len(row)!=len(PAIR_HEADER) or i>=len(expected) or key!=expected[i]:
                raise ValueError("pair key order")
            moment,l,r=key
            value=complex_value(row[-4:])
            if value!=ZERO:
                results[moment][l,r]=value
            count+=1
    if count!=5*731:
        raise ValueError("complete logical reduced entries")
    return means,results


def reconstruct(directory,output):
    _,inverse,totals=map_tables()
    means,reduced=read_reduced(directory,totals)
    raw_mean={}
    for key,z in means.items():
        for raw,c in inverse[key].items():
            add_entry(raw_mean,raw,scale(z,c))
    mean=mean_to_fourier(raw_mean)
    outputs={"M":mean}
    for moment in MOMENTS[1:]:
        full=pair_to_fourier(reduced_pair_to_raw(reduced[moment],inverse,False))
        central=pair_to_fourier(reduced_pair_to_raw(reduced[moment],inverse,True))
        if full!=central:
            raise ValueError(f"full metric and weighted center Fourier differ for {moment}")
        outputs[moment]=full
    keys=fourier_keys()
    if any(k not in keys for table in outputs.values() for k in table):
        raise ValueError("unexpected Fourier output key")
    if any(max(k[:3])>1 for k in mean):
        raise ValueError("mean exceeds cap-one degree")
    if not any(max(k[:3])==2 for moment in MOMENTS[1:] for k in outputs[moment]):
        raise ValueError("highest pair channel missing")
    with output.open("x",newline="") as fp:
        writer=csv.writer(fp,lineterminator="\n")
        writer.writerow(FOURIER_HEADER)
        for k in keys:
            for moment in MOMENTS:
                z=outputs[moment].get(k,ZERO)
                writer.writerow((*k,moment,*(part for value in z
                                              for part in (value.numerator,value.denominator))))
    print("15 reduced means and 3655 logical pair entries checked; all 594 Fourier "
          "entries reconstructed twice with exact agreement")


if __name__=="__main__":
    if len(sys.argv)==3 and sys.argv[1]=="maps":
        maps(Path(sys.argv[2]))
    elif len(sys.argv)==4 and sys.argv[1]=="reconstruct":
        reconstruct(Path(sys.argv[2]),Path(sys.argv[3]))
    else:
        sys.exit("usage: f4_independent_total_color.py maps NEW_DIR, or reconstruct REDUCED_DIR NEW_CSV")
