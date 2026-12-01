"""Independently reduce archive winding tables, checking the duplicated half-period pairs."""
from pathlib import Path
from math import exp,fsum,sqrt
from statistics import mean,stdev
import argparse, csv, hashlib, json
def counts(path,n):
    total=[0]*8
    with path.open() as f:
        rows=csv.DictReader(f,delimiter='\t')
        for j,r in enumerate(rows,1):
            row=[int(r['m'+str(i)]) for i in range(8)]
            assert int(r['sweep'])==j and sum(row)==n and int(r['ties'])==0
            # The ordered endpoints at t and t+n/2 give the identical XOR mask.
            assert all(v>=0 and v%2==0 for v in row)
            total=[a+b for a,b in zip(total,row)]
    assert j==4096
    return total
def purity(row):
    # Explicitly form the compressed square-root joint-probability table and its Gram matrix.
    scale=sum(row)*8
    m=[[sqrt(row[a^b]/scale) for b in range(8)] for a in range(8)]
    return fsum(fsum(x*y for x,y in zip(i,j))**2 for i in m for j in m)
def spin(row):
    signs=[(3-2*i.bit_count())/3 for i in range(8)]
    return fsum(a*b for a,b in zip(row,signs))/sum(row)
def summarize(root):
    result=[]
    spec=[(61,'three-windings-data',8,[(4,2.4),(2,2.4),(4,0),(6,2.27),(6,2.285)]),(62,'linear-windings-data',12,[(4,2.4),(4,2.35),(4,2.50)]),(64,'midpoint-windings-data',12,[(4,2.375)])]
    for packet,folder,rep,cells in spec:
        for cell,(n,beta) in enumerate(cells):
            files=[root/folder/f'c{cell}-r{r}.tsv' for r in range(rep)]
            if not all(f.exists() for f in files):
                result.append(dict(packet=packet,n=n,beta=beta,complete=sum(f.exists() for f in files),expected=rep));continue
            allcounts=[counts(f,n) for f in files]
            statistic=purity if packet==61 else spin
            values=list(map(statistic,allcounts));mu=mean(values);se=stdev(values)/sqrt(rep)
            critical=2.364624251 if rep==8 else 2.200985160
            low,high=mu-critical*se,mu+critical*se
            lower=.122;upper=sqrt(8*(1-exp(-1/45))/7)
            result.append(dict(packet=packet,n=n,beta=beta,chains=rep,observations=rep*4096,mean=mu,se=se,ci=[low,high],pooled=statistic(list(map(sum,zip(*allcounts)))),hot_minus_cold=mean(values[::2])-mean(values[1::2]),R64_primary=(low>lower and high<upper) if packet==64 else None,R63_individual=low>lower or high< -lower if packet==64 else None,R62_individual=low>upper or high< -upper if packet in (62,64) else None,sha256=[hashlib.sha256(f.read_bytes()).hexdigest() for f in files]))
    return result
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path)
    print(json.dumps(summarize(p.parse_args().archive),indent=2))
