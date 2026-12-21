"""Directed interval cover of the exact invariant signed Wilson row polynomial."""
import argparse
import csv
import heapq
import json
import os
import sys
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from math import comb, isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'YM-N38h'))
from row_bounds import I, Q, T, ONE, ZERO, bessel, ceildiv, load_inputs

TAIL=Fraction(7116,10**6)
DICTIONARY_SHA='777ab980542e324ef884b38153ac63fd4d8943e75642f0e74d461281f5ae936b'
GEN_NAMES=('a1','a2','a3','g11','g12','g13','g22','g23','g33','T')
CAP=12000
DEPTH=36
CHECKPOINT=250
ROOT=((-Q,Q),)*6


def integer_scale(value,c):
    endpoints=(value.lo*c,value.hi*c)
    return I(min(endpoints),max(endpoints))


def rational_scale(value,c):
    a=Fraction(value.lo,Q)*c
    b=Fraction(value.hi,Q)*c
    return I.enclose(min(a,b),max(a,b))


def add_term(poly,e,value):
    combined=poly.get(e,ZERO)+value
    if combined.lo==combined.hi==0:
        poly.pop(e,None)
    else:
        poly[e]=combined


def invariant_degree(e):
    a,b,c,g11,g12,g13,g22,g23,g33,k=e
    return a+2*g11+g12+g13+k, b+2*g22+g12+g23+k, c+2*g33+g13+g23+k


def read_dictionary(path,labels):
    assert sha256(path.read_bytes()).hexdigest()==DICTIONARY_SHA
    features=[{} for _ in labels]
    with path.open(newline='') as stream:
        reader=csv.DictReader(stream)
        assert reader.fieldnames==['state',*GEN_NAMES,'coefficient']
        for row in reader:
            state=int(row['state'])
            assert 0<=state<47
            e=tuple(int(row[name]) for name in GEN_NAMES)
            c=Fraction(row['coefficient'])
            assert all(p>=0 for p in e) and e[-1]<=1 and c
            assert invariant_degree(e)==labels[state][3:]
            assert e not in features[state]
            features[state][e]=c
    assert features[0]=={(0,)*10:1}
    assert len(features)==47 and all(features)
    assert sum(map(len,features))==349
    return features


def product_features(left,right):
    result=Counter()
    for e,c in left.items():
        for f,d in right.items():
            result[tuple(a+b for a,b in zip(e,f))]+=c*d
    return {e:c for e,c in result.items() if c}


def signed_polynomial(labels,norms,features,gram):
    ratios=bessel()
    coeffs=[]
    for labels_i,norm in zip(labels,norms):
        value=I.enclose(1/norm)
        for i,n in enumerate(labels_i):
            value=value*ratios[n]
            if i>=3:
                value=value*ratios[n]
        coeffs.append(value)
    assert coeffs[0].lo==coeffs[0].hi==Q
    means=list(gram[0])
    assert means[0].lo<=Q<=means[0].hi
    means[0]=ONE
    shifted=[m*c for m,c in zip(means,coeffs)]
    shifted[0]=ONE-I.enclose(4*TAIL)
    poly={}
    for i in range(47):
        for j in range(i,47):
            value=shifted[i]*shifted[j]
            if i and j:
                cov=gram[i][j]-means[i]*means[j]
                value=value-integer_scale(coeffs[i]*coeffs[j]*cov,8)
            value=integer_scale(value,1 if i==j else 2)
            if value.lo==value.hi==0:
                continue
            for e,c in product_features(features[i],features[j]).items():
                assert all(deg<=4 for deg in invariant_degree(e))
                add_term(poly,e,rational_scale(value,c))
    return poly


# The five determinant monomials, in generator order.
DET_TERMS=(
    ((3,6,8),1),
    ((4,5,7),2),
    ((3,7,7),-1),
    ((6,5,5),-1),
    ((8,4,4),-1),
)


def algebraic_reduce(e):
    assert e[-1] in (0,1,2)
    values={}
    if e[-1]<2:
        values[e]=1
    else:
        base=list(e)
        base[-1]-=2
        for powers,c in DET_TERMS:
            new=base[:]
            for i in powers:
                new[i]+=1
            values[tuple(new)]=c
    for i,diag in enumerate((3,6,8)):
        dst=Counter()
        for exp,c in values.items():
            n=exp[diag]
            base=list(exp)
            base[diag]=0
            for j in range(n+1):
                new=base[:]
                new[i]+=2*j
                dst[tuple(new)]+=c*comb(n,j)*((-1)**j)
        values={k:v for k,v in dst.items() if v}
    return values


def reduce_polynomial(poly):
    reduced={}
    for e,c in poly.items():
        for f,n in algebraic_reduce(e).items():
            add_term(reduced,f,integer_scale(c,n))
    assert all(e[3]==e[6]==e[8]==0 and e[-1]<=1 for e in reduced)
    return reduced


def factor_keys(poly):
    terms={}
    for e,c in poly.items():
        p=e[:3]
        q=tuple(d-a for d,a in zip(invariant_degree(e),p))
        h=(e[4],e[5],e[7])
        k=e[-1]
        assert all(a>=0 and b>=0 and a+b<=4 for a,b in zip(p,q))
        add_term(terms,(*p,*q,*h,k),c)
    return terms


def signed_power(interval,n):
    if n==0:
        return ONE
    ends=(interval.lo**n,interval.hi**n)
    low=0 if n%2==0 and interval.lo<=0<=interval.hi else min(ends)
    high=max(ends)
    return I(low//Q**(n-1),ceildiv(high,Q**(n-1)))


def determinant(box):
    x,y,z=(I(lo,hi) for lo,hi in box[3:])
    return ONE+integer_scale(x*y*z,2)-signed_power(x,2)-signed_power(y,2)-signed_power(z,2)


def squared_magnitude(a,p,q):
    u=a*a
    scale=Q*Q
    return Fraction(u**p*(scale-u)**q,scale**(p+q))


def sqrt_scaled(value):
    assert value>=0
    n=value.numerator*Q*Q
    den=value.denominator
    root=isqrt(n//den)
    return root,root+(root*root*den!=n)


def positive_factor(lo,hi,p,q):
    assert 0<=lo<=hi<=Q
    if p==q==0:
        return ONE
    values=[squared_magnitude(a,p,q) for a in (lo,hi)]
    if p and q and lo*lo*(p+q)<=p*Q*Q<=hi*hi*(p+q):
        values.append(Fraction(p**p*q**q,(p+q)**(p+q)))
    return I(sqrt_scaled(min(values))[0],sqrt_scaled(max(values))[1])


@lru_cache(maxsize=8192)
def scalar_factor(lo,hi,p,q):
    assert -Q<=lo<=hi<=Q
    if lo>=0:
        return positive_factor(lo,hi,p,q)
    sign=-1 if p%2 else 1
    if hi<=0:
        return integer_scale(positive_factor(-hi,-lo,p,q),sign)
    neg=integer_scale(positive_factor(0,-lo,p,q),sign)
    pos=positive_factor(0,hi,p,q)
    return I(min(neg.lo,pos.lo),max(neg.hi,pos.hi))


def determinant_factor(det,k):
    assert det.lo>=0
    if k%2==0:
        return signed_power(det,k//2)
    return signed_power(det,k).sqrt()


def pair_product(a,b):
    vals=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1])
    return min(vals),max(vals)


def prepare(terms):
    return [(tuple(key[:3]),tuple(key[3:6]),tuple(key[6:9]),key[9],
             (value.lo,value.hi))
            for key,value in sorted(terms.items())]


def lower(prepared,mask,box,det,cache):
    total=0
    for p,q,h,k,co in prepared:
        # Both representations use identical factor intervals for equal keys.
        key=(*p,*q,*h,k)
        value=cache.get(key)
        if value is None:
            value=(1,1)
            for (lo,hi),power_a,power_r in zip(box[:3],p,q):
                factor=scalar_factor(lo,hi,power_a,power_r)
                value=pair_product(value,(factor.lo,factor.hi))
            for (lo,hi),power_b in zip(box[3:],h):
                factor=signed_power(I(lo,hi),power_b)
                value=pair_product(value,(factor.lo,factor.hi))
            factor=determinant_factor(det,k)
            value=pair_product(value,(factor.lo,factor.hi))
            if mask and k%2:
                value=(-value[1],-value[0])
            cache[key]=value
        total+=pair_product(value,co)[0]
    # Each term has seven factors, plus one dyadic coefficient.
    return total//(Q**7)


def widest(box):
    widths=[hi-lo for lo,hi in box]
    largest=max(widths)
    return widths.index(largest),largest


def children(box):
    i,width=widest(box)
    assert width>1
    lo,hi=box[i]
    mid=(lo+hi)//2
    left,right=list(box),list(box)
    left[i],right[i]=(lo,mid),(mid,hi)
    return tuple(left),tuple(right)


def write_atomic(path,payload):
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(payload,separators=(',',':'))+'\n')
    os.replace(tmp,path)


def cover(raw,reduced,path):
    passed,exterior,stopped=[],[],[]
    heap=[]
    serial=0
    processed=0
    for mask in (0,1):
        heapq.heappush(heap,(-widest(ROOT)[1],serial,mask,'',ROOT))
        serial+=1
    def snapshot():
        pending=[[m,p] for _,_,m,p,_ in sorted(heap)]
        data={'status':'PASS' if not pending and not stopped else 'UNRESOLVED',
              'processed':processed,'raw_terms':len(raw),'reduced_terms':len(reduced),
              'passed':passed,'exterior':exterior,'depth_stop':stopped,
              'pending':pending,'cap':CAP,'depth_cap':DEPTH,
              'min_pass_lower':min((r[2] for r in passed),default=None)}
        write_atomic(path,data)
    snapshot()
    while heap and processed<CAP:
        _,_,mask,node,box=heapq.heappop(heap)
        processed+=1
        det=determinant(box)
        if det.hi<0:
            exterior.append([mask,node,det.hi])
        else:
            # Only the positive semidefinite normalized Gram domain is relevant.
            det=I(max(0,det.lo),min(Q,det.hi))
            cache={}
            lo_raw=lower(raw,mask,box,det,cache)
            lo_reduced=lower(reduced,mask,box,det,cache)
            best=max(lo_raw,lo_reduced)
            if best>=0:
                passed.append([mask,node,best,lo_raw,lo_reduced])
            elif len(node)>=DEPTH:
                stopped.append([mask,node,best])
            else:
                for bit,child in zip('01',children(box)):
                    heapq.heappush(heap,(-widest(child)[1],serial,mask,node+bit,child))
                    serial+=1
        if processed%CHECKPOINT==0:
            snapshot()
    snapshot()
    print('processed',processed,'passed',len(passed),'exterior',len(exterior),
          'depth_stop',len(stopped),'pending',len(heap),
          'status','PASS' if not heap and not stopped else 'UNRESOLVED')


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('gram',type=Path)
    parser.add_argument('features',type=Path)
    parser.add_argument('invariant_dictionary',type=Path)
    parser.add_argument('cover',type=Path)
    args=parser.parse_args()
    labels,norms,_,grams=load_inputs(args.gram,args.features)
    features=read_dictionary(args.invariant_dictionary,labels)
    polynomial=signed_polynomial(labels,norms,features,grams[T])
    raw=factor_keys(polynomial)
    reduced=factor_keys(reduce_polynomial(polynomial))
    print('factor-preserving terms',len(raw),'symbolically reduced terms',len(reduced),flush=True)
    cover(prepare(raw),prepare(reduced),args.cover)


if __name__=='__main__':
    main()
