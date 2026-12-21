"""Seal independent Cartesian columns or compare two exact sealed algebraic artifacts."""
import argparse
import csv
import gzip
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from functools import cache, lru_cache
from itertools import permutations, product
from math import factorial, lcm
from pathlib import Path

import fourier_cartesian as f

HEADER="j1,j2,j3,R1,R2,R3,a1,a2,a3,p,q,r,omega,re_num,re_den,im_num,im_den".split(",")
RADIAL=(4,0,0,0,0,0)
ODD=(3,1,1,2,2,2)


def multiply(p,q):
    out=defaultdict(int)
    for i,v in p.items():
        for j,w in q.items():
            out[i+j]+=v*w
    return {k:v for k,v in out.items() if v}


# Build each invariant with group 1 in the lowest block and group 3 in the highest.
def generators():
    stride=(1,f.BLOCK,f.BLOCK**2)
    dots=[{stride[i]*axis+stride[j]*axis:1 for axis in (f.B,f.C,f.D)}
          for i,j in ((0,1),(0,2),(1,2))]
    volume={}
    axes=(f.B,f.C,f.D)
    for perm in permutations(range(3)):
        inversions=sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))
        volume[sum(s*axes[k] for s,k in zip(stride,perm))]=(-1)**inversions
    return [{s*f.A:1} for s in stride]+dots+[volume]


GENERATORS=generators()


@cache
def multinomial_reduce(n):
    # Expand d^(2h+parity)=d^parity(1-a²-b²-c²)^h by multinomials.
    h=(n//f.D)//2
    base=n-2*h*f.D
    terms=[]
    for a in range(h+1):
        for b in range(h-a+1):
            for c in range(h-a-b+1):
                rest=h-a-b-c
                coeff=(-1)**(h-rest)*factorial(h)//(factorial(a)*factorial(b)*factorial(c)*factorial(rest))
                terms.append((base+2*(a*f.A+b*f.B+c*f.C),coeff))
    return terms


def degree(e):
    a,b,c,p,q,r,o=e
    return a+p+q+o,b+p+r+o,c+q+r+o


@lru_cache(maxsize=128)
def chart_monomial(ex):
    poly={0:1}
    for gen,n in zip(GENERATORS,ex):
        for _ in range(n):
            poly=multiply(poly,gen)
    reduced=defaultdict(int)
    for mon,weight in poly.items():
        groups=[(mon//s)%f.BLOCK for s in (1,f.BLOCK,f.BLOCK**2)]
        for (x,a),(y,b),(z,c) in product(*(multinomial_reduce(g) for g in groups)):
            reduced[x+f.BLOCK*y+f.BLOCK**2*z]+=weight*a*b*c
    return {k:v for k,v in reduced.items() if v}


def expand(rows):
    den=lcm(*(x.denominator for _,re,im in rows for x in (re,im)))
    out={}
    for e,re,im in rows:
        a,b=int(re*den),int(im*den)
        for mon,v in chart_monomial(e).items():
            f.accumulate(out,mon,a*v,b*v)
    return f.canonical(out,den)


def parse_integer(s):
    n=int(s)
    if str(n)!=s:
        raise ValueError("noncanonical integer")
    return n


def columns(file):
    r=csv.reader(file)
    if next(r)!=HEADER:
        raise ValueError("wrong primary schema")
    last=None
    group=[]
    for row in r:
        if len(row)!=17:
            raise ValueError("primary record width")
        numbers=tuple(map(parse_integer,row))
        idx=numbers[:13]
        if last is not None and idx<=last:
            raise ValueError("primary key order")
        k,e=idx[:6],idx[6:]
        if min(e)<0 or e[-1] not in (0,1) or any(d>j for d,j in zip(degree(e),k[:3])):
            raise ValueError("primary monomial multidegree")
        if e[-1]!=(sum(k[3:])//2)%2:
            raise ValueError("orientation parity mismatch")
        n,d,a,b=numbers[13:]
        re,im=Fraction(n,d),Fraction(a,b)
        if (re.numerator,re.denominator,im.numerator,im.denominator)!=(n,d,a,b) or not (re or im):
            raise ValueError("noncanonical Gaussian rational or explicit zero")
        if last is not None and k!=last[:6]:
            yield last[:6],group
            group=[]
        group.append((e,re,im))
        last=idx
    if last is not None:
        yield last[:6],group


def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as fp:
        for data in iter(lambda:fp.read(1024*1024),b""):
            h.update(data)
    return h.hexdigest()


def seal(path):
    f.controls()
    terms=0
    with path.open("xb") as raw, gzip.GzipFile(filename="",mode="wb",fileobj=raw,mtime=0,compresslevel=1) as gz:
        for key in f.KEYS:
            den,poly=f.fourier(key)
            if not poly:
                raise ValueError(f"zero Fourier column {key}")
            payload=[key,den,[(m,*poly[m]) for m in sorted(poly)]]
            gz.write((json.dumps(payload,separators=(",",":"))+"\n").encode("ascii"))
            terms+=len(poly)
    print(f"columns={len(f.KEYS)} normal_form_terms={terms} sha256={digest(path)}")


def verify(artifact,artifact_seal,primary,primary_seal):
    if digest(artifact)!=artifact_seal or digest(primary)!=primary_seal:
        raise ValueError("artifact seal mismatch")
    seen=terms=chart_terms=0
    with gzip.open(artifact,"rt",encoding="ascii") as left, primary.open(newline="",encoding="ascii") as right:
        for key,line,(column,rows) in zip(f.KEYS,left,columns(right),strict=True):
            key0,den0,triples=json.loads(line)
            if key!=tuple(key0) or key!=column:
                raise ValueError(f"missing or unexpected column at {key}")
            observed={m:(a,b) for m,a,b in triples}
            if len(observed)!=len(triples) or not observed or den0<=0:
                raise ValueError("invalid independent seal contents")
            den,calculated=expand(rows)
            if den!=den0 or calculated!=observed:
                for mon in sorted(set(observed)|set(calculated)):
                    x,y=observed.get(mon,(0,0))
                    u,v=calculated.get(mon,(0,0))
                    if x*den!=u*den0 or y*den!=v*den0:
                        raise ValueError(f"column={key} monomial={mon} direct={(x,y,den0)} chart={(u,v,den)}")
                raise ValueError("canonical denominator mismatch")
            if key==RADIAL:
                altered=[r for r in rows if r[0]!=(4,0,0,0,0,0,0)]
                if len(altered)==len(rows) or expand(altered)==(den0,observed):
                    raise ValueError("quartic radial mutation undetected")
            if key==ODD:
                even=[r for r in rows if not r[0][-1]]
                if even or expand(even)==(den0,observed):
                    raise ValueError("degree-three orientation mutation undetected")
            terms+=len(observed)
            chart_terms+=len(rows)
            seen+=1
    if seen!=1359:
        raise ValueError("incomplete")
    print(f"PASS exact Cartesian comparison: columns={seen} normal_form_terms={terms} "
          f"nonzero_chart_entries={chart_terms} logical_chart_entries={seen**2}")
    print(f"independent_sha256={artifact_seal} primary_sha256={primary_seal}")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    modes=ap.add_subparsers(dest="mode",required=True)
    modes.add_parser("seal").add_argument("artifact",type=Path)
    comp=modes.add_parser("compare")
    comp.add_argument("artifact",type=Path)
    comp.add_argument("artifact_sha256")
    comp.add_argument("primary",type=Path)
    comp.add_argument("primary_sha256")
    args=ap.parse_args()
    if args.mode=="seal":
        seal(args.artifact)
    else:
        verify(args.artifact,args.artifact_sha256,args.primary,args.primary_sha256)
