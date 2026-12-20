"""Outward fixed-point enclosures for the 47-feature true Wilson row certificate."""
import argparse
import csv
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import factorial, isqrt, prod
from pathlib import Path

Q = 2**80
T = F(11949,5000)
SPATIAL = (F(0),F(3,10),F(1),F(2),T)
EDGES = ((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
TREES = [t for t in combinations(range(6),3) if len(set().union(*(EDGES[i] for i in t)))==4]
INC = [[i for i,e in enumerate(EDGES) if v in e] for v in range(4)]
FLOOR = F(307147677,10**9)
GRAM_SHA = '8d0b5a13d9b213cce2da7e6bfc958ede56ca4b5c885e7117315bf802a10cf90f'
INPUT_SHA = {'features.csv':'213c0bffcc16d64634324f3ea9b9c10df45814afd8ce8f829f115d4819138684',
             'states.csv':'eabd3fbfe65bfcadfc9ee0724e3856971bdbe808c30c19565a607894ada637d7'}

def ceildiv(a,b):
    return -((-a)//b)

class I:
    __slots__ = ('lo','hi')
    def __init__(self,lo,hi):
        assert lo<=hi
        self.lo,self.hi = lo,hi

    @staticmethod
    def enclose(a,b=None):
        x,y = F(a)*Q,F(a if b is None else b)*Q
        return I(x.numerator//x.denominator,ceildiv(y.numerator,y.denominator))

    def __add__(self,b):
        return I(self.lo+b.lo,self.hi+b.hi)

    def __sub__(self,b):
        return I(self.lo-b.hi,self.hi-b.lo)

    def __mul__(self,b):
        ends = [a*c for a in (self.lo,self.hi) for c in (b.lo,b.hi)]
        return I(min(ends)//Q,ceildiv(max(ends),Q))

    def upper_abs(self):
        return I(0,max(abs(self.lo),abs(self.hi)))

    def sqrt(self):
        assert self.hi>=0
        a,b = max(0,self.lo)*Q,self.hi*Q
        u = isqrt(b)
        return I(isqrt(a),u+(u*u<b))

ZERO,ONE = I(0,0),I(Q,Q)

def scaled(n,b):
    x=b/2
    term = x**n/factorial(n+1)
    total = term
    for k in range(1,49):
        term *= x*x/(k*(k+n+1))
        total += term
    return total,total+term*x*x/(49*(50+n))/(1-x*x/(50*(51+n)))

def bessel():
    a0,a1 = scaled(0,T)
    result = [ONE]
    for n in range(1,8):
        lo,hi = scaled(n,T)
        result.append(I.enclose(lo/a1,hi/a0))
    return result

def sup_square(s):
    dims=[n+1 for n in s]
    return min(prod(dims),min(prod(dims[e] for e in range(6) if e not in tree)**2 for tree in TREES))

def tail(ratios):
    terms=[[I.enclose(F(v.hi,Q)**p).hi for v in ratios] for p in (2,4)]
    included=0
    for s in product(range(8),repeat=6):
        if max(s)<=2 or any(sum(s[i] for i in row)%2 or
                             2*max(s[i] for i in row)>sum(s[i] for i in row) for row in INC):
            continue
        included+=sup_square(s)*prod(terms[i//3][n] for i,n in enumerate(s))
    x=T/2
    tails=[9*(x**8/factorial(9))**p/(1-F(10,9)*(x/10)**p) for p in (2,4)]
    sums=[sum(F((n+1)*c,Q) for n,c in enumerate(row))+v for row,v in zip(terms,tails)]
    return F(included,Q**6)+3*tails[0]*sums[0]**2*sums[1]**3+3*tails[1]*sums[0]**3*sums[1]**2

def winfty(s):
    x=3*s
    exp=sum(x**k/factorial(k) for k in range(65))+x**65/factorial(65)/(1-x/66)
    return exp/scaled(0,s)[0]**3

def load_inputs(gram_path,features_dir):
    for path,digest in [(gram_path,GRAM_SHA)]+[(features_dir/n,d) for n,d in INPUT_SHA.items()]:
        assert sha256(path.read_bytes()).hexdigest()==digest
    with (features_dir/'states.csv').open() as fp:
        rows=list(csv.DictReader(fp))
    labels=[tuple(map(int,r['labels'])) for r in rows]
    norms=[F(r['norm2']) for r in rows]
    features=[[] for s in labels]
    with (features_dir/'features.csv').open() as fp:
        for r in csv.DictReader(fp):
            features[int(r['state'])].append((tuple(map(int,r['exponent'])),int(r['coef_real'])))
    grams={s:[[None]*47 for i in labels] for s in SPATIAL}
    with gram_path.open() as fp:
        for r in csv.DictReader(fp):
            s,i,j=F(r['s']),int(r['i']),int(r['j'])
            assert grams[s][i][j] is None and i<=j
            grams[s][i][j]=grams[s][j][i]=I.enclose(F(r['lo']),F(r['hi']))
    assert len(labels)==47 and all(all(v is not None for v in row) for S in grams.values() for row in S)
    return labels,norms,features,grams

def fixtures(features,labels):
    unit=(1,0,0,0)
    cases=[(f'mask{m}',1,[(1-2*((m>>k)&1),0,0,0) for k in range(3)]) for m in range(8)]
    cases.extend([('B',5,[(1,2,2,4),(2,1,-4,2),(2,-4,2,1)]),
                  ('C',5,[(-4,1,2,-2),(2,4,-1,2),(-1,-2,4,2)]),
                  ('D',1,[(0,1,0,0),(0,0,1,0),(0,0,0,1)])])
    out={}
    for case,den,chords in cases:
        nums=sum(chords,())
        out[case]=[F(sum(c*prod(n**e for n,e in zip(nums,exp)) for exp,c in p),den**sum(s[3:]))
                   for p,s in zip(features,labels)]
    return out

def summarize(case,mean,variance,delta):
    std=variance.sqrt()
    ml=max(I.enclose(FLOOR).lo,mean.lo-delta.hi)
    mh=mean.hi+delta.hi
    sl=max(0,std.lo-delta.hi)
    sh=std.hi+delta.hi
    assert 0<ml<=mh
    low,high=F(sl,mh)**2,F(sh,ml)**2
    if case=='global':
        decision='GLOBAL_PASS' if high<=F(1,8) else 'UNRESOLVED'
    else:
        decision='EXCLUDES_CRITERION' if low>F(1,8) else 'LOCAL_PASS' if high<=F(1,8) else 'UNRESOLVED'
    return F(ml,Q),F(mh,Q),F(sl,Q),F(sh,Q),low,high,decision

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('gram',type=Path)
    parser.add_argument('features',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    labels,norms,features,grams=load_inputs(args.gram,args.features)
    rows=fixtures(features,labels)
    ratios=bessel()
    co=[]
    for s,norm in zip(labels,norms):
        v=I.enclose(1/norm)
        for i,n in enumerate(s):
            v=v*ratios[n]
            if i>=3:
                v=v*ratios[n]
        co.append(v)
    amplitude=[ci*I.enclose(norm*sup_square(s)).sqrt() for ci,norm,s in zip(co,norms,labels)]
    squared_tail=tail(ratios)
    with args.output.open('w',newline='') as fp:
        out=csv.writer(fp,lineterminator='\n')
        out.writerow(('s','case','delta_up','mean_lo','mean_hi','std_lo','std_hi','ratio2_lo','ratio2_hi','decision'))
        for s in SPATIAL:
            G=grams[s]
            means=G[0]
            cov=[[G[i][j]-means[i]*means[j] for j in range(47)] for i in range(47)]
            delta=I.enclose(winfty(s)*squared_tail).sqrt()
            # Constant feature has zero exact centered variance.
            mean_departure=sum((a*m.upper_abs() for a,m in zip(amplitude[1:],means[1:])),ZERO)
            global_mean=I(Q-mean_departure.hi,Q+mean_departure.hi)
            global_var=sum((amplitude[i]*amplitude[j]*cov[i][j].upper_abs()
                            for i in range(1,47) for j in range(1,47)),ZERO)
            out.writerow((s,'global',F(delta.hi,Q),*summarize('global',global_mean,global_var,delta)))
            for case,values in rows.items():
                v=[c*I.enclose(f) for c,f in zip(co,values)]
                mean=sum((a*b for a,b in zip(v,means)),ZERO)
                var=sum((v[i]*v[j]*cov[i][j] for i in range(1,47) for j in range(1,47)),ZERO)
                out.writerow((s,case,F(delta.hi,Q),*summarize(case,mean,var,delta)))
if __name__=='__main__':
    main()
