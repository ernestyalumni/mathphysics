"""Directed signed row-polynomial interval cover for N38i."""
import argparse
import heapq
import json
import os
import sys
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

# The prior exact reader supplies the frozen 80-bit interval arithmetic,
# validated feature and Gram hashes, and Bessel series.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'YM-N38h'))
from row_bounds import I, Q, T, ONE, ZERO, bessel, ceildiv, load_inputs

TAIL = Fraction(7116, 10**6)
CAP = 12000
DEPTH = 36
CHECKPOINT = 250
NVAR = 9
GROUPS = ((0, 1), (2, 3, 4), (5, 6, 7, 8))
# Three quaternion chords after the simultaneous-conjugation reduction.
RETAIN = (0, 1, 4, 5, 6, 8, 9, 10, 11)
VANISH = (2, 3, 7)
ROOT = ((0,Q), (-Q,Q), (0,Q), (-Q,Q), (-Q,Q), (-Q,Q))
DEGREE = 12
ZERO_EXP = (0,) * NVAR


def exact_scale(interval, scalar):
    ends = (interval.lo * scalar, interval.hi * scalar)
    return I(min(ends), max(ends))


def add_term(poly, exp, c):
    value = poly.get(exp, ZERO) + c
    if value.lo == value.hi == 0:
        poly.pop(exp, None)
    else:
        poly[exp] = value


def restrict_features(features):
    restricted = []
    for state in features:
        values = Counter()
        for exp, coeff in state:
            assert len(exp) == 12
            if any(exp[i] for i in VANISH):
                continue
            values[tuple(exp[i] for i in RETAIN)] += coeff
        restricted.append({exp: c for exp, c in values.items() if c})
    assert restricted[0] == {ZERO_EXP: 1}
    return restricted


def multiply_features(left, right):
    result = Counter()
    for e1, c1 in left.items():
        for e2, c2 in right.items():
            exp = tuple(a+b for a,b in zip(e1,e2))
            result[exp] += c1*c2
    return {exp:c for exp,c in result.items() if c}


def raw_polynomial(labels, norms, features, gram):
    ratios = bessel()
    co = []
    for s, norm in zip(labels, norms):
        value = I.enclose(1/norm)
        for i,n in enumerate(s):
            value = value * ratios[n]
            if i >= 3:
                value = value * ratios[n]
        co.append(value)
    assert len(co) == 47 and co[0].lo == co[0].hi == Q
    raw_features = restrict_features(features)
    means = list(gram[0])
    assert means[0].lo <= Q <= means[0].hi
    means[0] = ONE
    shifted = [c*m for c,m in zip(co,means)]
    shifted[0] = ONE - I.enclose(4*TAIL)
    out = {}
    for i in range(47):
        if not raw_features[i]:
            continue
        for j in range(i,47):
            if not raw_features[j]:
                continue
            value = shifted[i]*shifted[j]
            if i and j:
                cov = gram[i][j] - means[i]*means[j]
                value = value - exact_scale(co[i]*co[j]*cov,8)
            value = exact_scale(value,1 if i==j else 2)
            if value.lo == value.hi == 0:
                continue
            for exp,c in multiply_features(raw_features[i],raw_features[j]).items():
                assert all(sum(exp[k] for k in chord)<=4 for chord in GROUPS)
                add_term(out,exp,exact_scale(value,c))
    return out


def reduce_monomial(exp):
    """Exact sphere replacements, integer coefficients only."""
    values = {exp:1}
    for group in GROUPS:
        last = group[-1]
        steps = exp[last]//2
        for _ in range(steps):
            dst = Counter()
            for powers,c in values.items():
                base = list(powers)
                assert base[last]>=2
                base[last]-=2
                dst[tuple(base)]+=c
                for i in group[:-1]:
                    term=base[:]
                    term[i]+=2
                    dst[tuple(term)]-=c
            values={k:v for k,v in dst.items() if v}
    assert all(all(k[g[-1]]<=1 for g in GROUPS) for k in values)
    return values


def sphere_reduce(poly):
    reduced={}
    for exp,value in poly.items():
        for new,c in reduce_monomial(exp).items():
            add_term(reduced,new,exact_scale(value,c))
    return reduced


def square_range(lo,hi):
    a,b=lo*lo,hi*hi
    return (0 if lo<=0<=hi else min(a,b), max(a,b))


def divide_interval(num,den):
    """Both operands use scale Q, denominator strictly positive."""
    assert den.lo>0
    pairs=[(n*Q,d) for n in (num.lo,num.hi) for d in (den.lo,den.hi)]
    return I(min(n//d for n,d in pairs),max(ceildiv(n,d) for n,d in pairs))


def clip_unit(interval):
    lo=max(-Q,interval.lo)
    hi=min(Q,interval.hi)
    assert lo<=hi
    return I(lo,hi)


def image(mask,box):
    """None only if a parameter group misses its closed unit ball."""
    offset=0
    coords=[]
    for group_id,size in enumerate((1,2,3)):
        z=box[offset:offset+size]
        offset+=size
        sq=[square_range(lo,hi) for lo,hi in z]
        lo2=sum(lo for lo,_ in sq)
        hi2=sum(hi for _,hi in sq)
        if lo2>Q*Q:
            return None
        norm=I(lo2//Q,ceildiv(hi2,Q))
        den=ONE+norm
        # (1-norm)/(1+norm) decreases, so preserve this dependence.
        q0=I((Q-norm.hi)*Q//(Q+norm.hi),
             ceildiv((Q-norm.lo)*Q,Q+norm.lo))
        if mask>>group_id&1:
            q0=exact_scale(q0,-1)
        coords.append(clip_unit(q0))
        for lo,hi in z:
            coords.append(clip_unit(divide_interval(I(2*lo,2*hi),den)))
    assert len(coords)==NVAR
    return coords


def power_range(coords):
    """Exact unscaled powers of dyadic endpoints, for powers 0..4."""
    allpowers=[]
    for interval in coords:
        a,b=interval.lo,interval.hi
        powers=[(1,1)]
        for n in range(1,5):
            ends=(a**n,b**n)
            lo=0 if n%2==0 and a<=0<=b else min(ends)
            powers.append((lo,max(ends)))
        allpowers.append(powers)
    return allpowers


def multiply_integer_pairs(a,b):
    endpoints=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1])
    return min(endpoints),max(endpoints)


def prepare(poly):
    result=[]
    for exp,value in sorted(poly.items()):
        degree=sum(exp)
        assert degree<=DEGREE and max(exp)<=4
        result.append((exp,tuple((i,k) for i,k in enumerate(exp) if k),
                       (value.lo,value.hi),80*(DEGREE-degree)))
    return result


def lower_bound(prepared,powers,cache):
    """Sum exact signed endpoints at common degree scale Q^(DEGREE+1)."""
    lower=0
    for exp,nonzero,co,shift in prepared:
        value=cache.get(exp)
        if value is None:
            value=(1,1)
            for i,k in nonzero:
                value=multiply_integer_pairs(value,powers[i][k])
            cache[exp]=value
        lo,_=multiply_integer_pairs(value,co)
        lower+=lo<<shift
    return lower//(Q**DEGREE)


def widest(box):
    widths=[hi-lo for lo,hi in box]
    width=max(widths)
    return widths.index(width),width


def children(box):
    axis,width=widest(box)
    assert width>1
    lo,hi=box[axis]
    mid=(lo+hi)//2
    left=list(box)
    right=list(box)
    left[axis]=(lo,mid)
    right[axis]=(mid,hi)
    return tuple(left),tuple(right)


def atomic_json(path,payload):
    temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(payload,separators=(',',':'))+'\n')
    os.replace(temp,path)


def cover(raw,reduced,path):
    passed=[]
    outside=[]
    stopped=[]
    heap=[]
    serial=0
    processed=0
    for mask in range(8):
        heapq.heappush(heap,(-widest(ROOT)[1],serial,mask,'',ROOT))
        serial+=1
    def snapshot():
        pending=[[m,p] for _,_,m,p,_ in sorted(heap)]
        payload={'status':'PASS' if not pending and not stopped else 'UNRESOLVED',
                 'processed':processed,'raw_terms':len(raw),'reduced_terms':len(reduced),
                 'passed':passed,'exterior':outside,'depth_stop':stopped,
                 'pending':pending,'cap':CAP,'depth_cap':DEPTH,
                 'min_pass_lower':min((x[2] for x in passed),default=None)}
        atomic_json(path,payload)
    snapshot()
    while heap and processed<CAP:
        _,_,mask,node,box=heapq.heappop(heap)
        processed+=1
        coords=image(mask,box)
        if coords is None:
            outside.append([mask,node])
        else:
            powers=power_range(coords)
            cache={}
            lo_raw=lower_bound(raw,powers,cache)
            lo_red=lower_bound(reduced,powers,cache)
            best=max(lo_raw,lo_red)
            if best>=0:
                passed.append([mask,node,best,lo_raw,lo_red])
            elif len(node)>=DEPTH:
                stopped.append([mask,node,best])
            else:
                for bit,child in zip('01',children(box)):
                    heapq.heappush(heap,(-widest(child)[1],serial,mask,node+bit,child))
                    serial+=1
        if processed%CHECKPOINT==0:
            snapshot()
    snapshot()
    print('processed',processed,'passed',len(passed),'exterior',len(outside),
          'depth_stop',len(stopped),'pending',len(heap),
          'status','PASS' if not heap and not stopped else 'UNRESOLVED')


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('gram',type=Path)
    parser.add_argument('features',type=Path)
    parser.add_argument('cover',type=Path)
    args=parser.parse_args()
    labels,norms,features,grams=load_inputs(args.gram,args.features)
    poly=raw_polynomial(labels,norms,features,grams[T])
    reduced=sphere_reduce(poly)
    print('signed terms',len(poly),'sphere-reduced terms',len(reduced),flush=True)
    cover(prepare(poly),prepare(reduced),args.cover)

if __name__=='__main__':
    main()
