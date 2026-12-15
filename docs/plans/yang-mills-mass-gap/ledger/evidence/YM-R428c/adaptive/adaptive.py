"""Exact rank-13 adaptation for the four-site degree-one validation model."""
import csv
import hashlib
import sys
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path

TIMES=(2,4,8,16,32,64)
DEPTHS=(0,1,2,4,8,16)
QS=(2,3,4,10)
WEIGHTS=(1,3,3,6)
HEADER="q,depth,U,vac,k0,kpi,khalf,S2,S4,S8,S16,S32,S64,S128".split(",")

def blocks(q):
    """Trace the four horizontal letters by an integer automaton."""
    transitions=defaultdict(list)
    for t,b,i,j in product(range(4),repeat=4):
        v=[x for x in (t,b,i,j) if x]
        if any(v.count(x)%2 for x in set(v)):
            continue
        d={0:5*q*q,2:5*q,4:9 if len(set(v))==1 else 3}[len(v)]
        transitions[t,b,i].append((j,d))

    def entry(u,v):
        total=0
        for start in range(4):
            a={start:1}
            for s,t in zip(u,v):
                b=defaultdict(int)
                for i,w in a.items():
                    for j,d in transitions[s,t,i]:
                        b[j]+=w*d
                a=b
            total+=a.get(start,0)
        return total

    groups=defaultdict(list)
    for w in product(range(4),repeat=4):
        groups[tuple(w.count(i)%2 for i in (1,2,3))].append(w)
    for parity,words in groups.items():
        a=[[entry(u,v) for u in words] for v in words]
        assert a==list(map(list,zip(*a))) and all(a[i][i]>0 for i in range(len(a)))
        yield parity,words,a

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def mv(a,v):
    return [dot(row,v) for row in a]

def acquire(q):
    den=(5*q*q)**4
    traces=defaultdict(int)
    upper=F(0)
    values={j:{} for j in DEPTHS}
    for parity,words,matrix in blocks(q):
        seeds={}
        if parity==(0,0,0):
            seeds[0]=[int(not any(w)) for w in words]
        elif parity==(1,0,0):
            for k,profile in enumerate(((1,1,1,1),(1,-1,1,-1),(1,0,-1,0),(0,1,0,-1)),1):
                seeds[k]=[profile[w.index(1)] if w.count(0)==3 else 0 for w in words]
        ones=[1]*len(words)
        for j in range(33):
            after=mv(matrix,ones)
            if j==32:
                assert min(ones)>0
                upper=max(upper,max(F(x,y*den) for x,y in zip(after,ones)))
            ones=after
            if j<=16 and seeds:
                nexts={k:mv(matrix,v) for k,v in seeds.items()}
                if j in DEPTHS:
                    for k,v in seeds.items():
                        norm=dot(v,v)
                        assert norm>0
                        assert all(dot(v,w)==dot(v,nexts[h])==0 for h,w in seeds.items() if k!=h)
                        values[j][k]=F(dot(v,nexts[k]),norm*den)
                seeds=nexts
        for p in TIMES+(128,):
            traces[p]+=sum(dot(row,row) for row in matrix)
            if p<128:
                matrix=[mv(matrix,row) for row in matrix]
    moments=[F(traces[p],den**p) for p in TIMES+(128,)]
    for j,v in values.items():
        assert v[3]==v[4] and 0<v[0]<=upper
        yield [q,j,upper,*(v[k] for k in range(4)),*moments]

def reference(path):
    sha=Path(__file__).resolve().parents[2]/'YM-R428b'/'raw.sha256'
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==sha.read_text().split()[0]
    ref={}
    with open(path) as src:
        for x in csv.DictReader(src):
            if x['L']=='4':
                key=int(x['q']),2*int(x['m'])
                ref[key]=tuple(F(int(x[k]),int(x["scale"])) for k in ("S","A"))
    return ref

def reduce_file(src,old):
    ref=reference(old)
    rows={}
    with open(src) as f:
        data=csv.reader(f)
        assert next(data)==HEADER
        for line in data:
            assert len(line)==len(HEADER)
            q,j=map(int,line[:2])
            assert (q,j) not in rows
            rows[q,j]=list(map(F,line[2:]))
    assert set(rows)==set(product(QS,DEPTHS))
    d={}
    for q,p in product(QS,TIMES):
        selected=[]
        for j in DEPTHS:
            U,a,b,c,h,*S=rows[q,j]
            assert U==rows[q,0][0] and S==rows[q,0][5:] and U>=a>0
            s,t=S[TIMES.index(p):TIMES.index(p)+2]
            assert s>=t/(U**p) and s>=a**p
            bound=1-(a/U)**p
            if bound<=F(1,10**6):selected.append(j)
            for mode in ("all","vac"):
                v=[a,b,c,h] if mode=="all" else [a]+rows[q,0][2:5]
                y=[x**p for x in v]
                A=dot(y,WEIGHTS)
                B=dot([x*x for x in y],WEIGHTS)
                X=max(y)
                eta=s-A
                assert eta>=0 and B<=t<=B+2*X*eta+eta*eta
                if j==0 and p in (2,4):
                    assert ref[q,p]==(s,A)
                ans=eta/s,B/s**2,(B+2*X*eta+eta**2)/s**2,bound
                d[q,p,j,mode]=ans
                print(q,p,j,mode,*(x*10**14//1 for x in ans))
        print("selection",q,p,min(selected,default="-"),"purity",float(t/s**2),file=sys.stderr)
    a1=all(d[q,p,j,"all"][0]>=d[q,p,k,"all"][0] for q,p in product(QS[1:],TIMES)
           for j,k in zip(DEPTHS,DEPTHS[1:]))
    a2=d[4,64,4,"all"][0]*10<d[4,64,0,"all"][0]
    a3=all(min(d[q,p,j,"all"][3] for j in DEPTHS)<=F(1,10**6) for q,p in product(QS[1:],TIMES))
    a4=d[4,2,4,"all"][0]<d[4,2,16,"vac"][0]
    print("A1-A4",a1,a2,a3,a4,file=sys.stderr)
    print("full ahead at equal applications",
          sum(d[q,p,4,"all"][0]<d[q,p,16,"vac"][0] for q,p in product(QS,TIMES)),file=sys.stderr)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    if len(sys.argv)==1:
        writer=csv.writer(sys.stdout,lineterminator="\n")
        writer.writerow(HEADER)
        for q in QS:
            writer.writerows(acquire(q))
    else:
        reduce_file(*sys.argv[1:])
