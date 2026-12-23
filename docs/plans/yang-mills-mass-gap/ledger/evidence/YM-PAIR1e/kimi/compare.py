import csv, hashlib, itertools, json, math, sys
from pathlib import Path

HEADER = "tier,i,j,c,control,m,index,multiplicity,singular".split(",")
GRID = [(i,j,c) for i in range(12) for j in range(i,12)
        for c in (["1"] if i==0 else "-1 -3/4 -1/2 -1/4 0 1/4 1/2 3/4 1".split())]
ZERO = (0,0,"1")
CONTROL = (3,7,"-3/4")

def read(path):
    with path.open(newline="") as f:
        reader=csv.reader(f)
        assert next(reader)==HEADER
        yield from reader

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def compare(tier, primary, independent, selection):
    cap={1:8,2:10,3:12}[tier]
    keys=GRID if tier==1 else [(x['i'],x['j'],x['c']) for x in json.loads(selection.read_text())['keys']]
    cells=[(key,'main') for key in keys]
    if tier==1:
        cells.extend([(CONTROL,'swap'),(CONTROL,'reverse')])
    expected=((str(tier),str(i),str(j),c,control,str(m),str(k),str(1 if m==0 else 2))
              for (i,j,c),control in cells for m in range(cap+1)
              for k in range((cap-m+1)*(cap-m+2)//2))
    groups=[{},{}]
    previous=[None,None]
    count=0
    maximum=0.0
    max_key=None
    for a,b,key in itertools.zip_longest(read(primary),read(independent),expected):
        assert a and b and key and len(a)==len(b)==9 and tuple(a[:8])==tuple(b[:8])==key, key
        values=[float(a[-1]),float(b[-1])]
        for idx,value in enumerate(values):
            assert math.isfinite(value) and value>=0
            assert key[6]=='0' or value<=previous[idx]
            previous[idx]=value
            groups[idx].setdefault(key[1:5],[]).extend([value]*int(key[7]))
        error=abs(values[0]-values[1])
        assert error<=2e-7, (key,error)
        if error>maximum:
            maximum,max_key=error,key
        count+=1
    ranked=[]
    for group in groups:
        values={}
        for cell,v in group.items():
            v.sort(reverse=True)
            assert len(v)==sum((j+1)**2 for j in range(cap+1))
            assert abs(v[0]-1)<=1e-6 and 0<=v[1]<=.62
            values[cell]=v[1]
        if tier==1:
            ctl=tuple(map(str,CONTROL))
            assert all(abs(values[ctl+(tag,)]-values[ctl+('main',)])<=1e-8 for tag in ('swap','reverse'))
        ranked.append({key:values[tuple(map(str,key))+('main',)] for key in keys})
    order=sorted(keys,key=lambda key:-ranked[0][key])
    if tier==1:
        selected=set(order[:8])|{ZERO}
        obj={'schema':'PAIR1e-selection-v1','tier1_primary_sha256':sha(primary),
             'tier1_independent_sha256':sha(independent),'keys':[dict(i=i,j=j,c=c) for i,j,c in keys if (i,j,c) in selected]}
        with selection.open('x') as f:
            json.dump(obj,f,indent=2)
            f.write('\n')
    return {'tier':tier,'records':count,'max_absolute_difference':maximum,'max_key':max_key,
            'sha256':[sha(primary),sha(independent)],'zero':[r[ZERO] for r in ranked],
            'ranking':[dict(key=k,primary=ranked[0][k],independent=ranked[1][k]) for k in order[:9]]}

if __name__=='__main__':
    print(json.dumps(compare(int(sys.argv[1]),*(Path(p) for p in sys.argv[2:])),indent=2))
