"""Reduce the preregistered eight-chain, three-center Wilson diagnostic."""
import argparse
import csv
from math import exp, fsum, sqrt
from pathlib import Path
from statistics import mean, stdev

CELLS = [(4,2.4),(2,2.4),(4,0.0),(6,2.27),(6,2.285)]
CRITICAL = 2.364624251
THRESHOLD = exp(-1/45)

def statistics(p):
    if len(p)!=8 or any(x<0 for x in p) or abs(fsum(p)-1)>1e-12:
        raise ValueError("expected eight normalized probabilities")
    v = [sqrt(x) for x in p]
    affinity = [fsum(v[x]*v[x^d] for x in range(8)) for d in range(8)]
    purity = fsum(a*a for a in affinity)/8
    marginal = [fsum((-1 if x & (1<<axis) else 1)*a for x,a in enumerate(p))
                for axis in range(3)]
    # Each one-bit partition is a further coarse-graining of the eight-state table.
    assert all(purity<=1-r*r/2+1e-12 for r in marginal)
    return purity, marginal

def checks():
    for weights in ([1]*8,[1]+[0]*7,[1,3]*4,[0,1,2,3,4,5,6,7]):
        p = [x/sum(weights) for x in weights]
        val,_ = statistics(p)
        matrix = [[sqrt(p[x^y]/8) for y in range(8)] for x in range(8)]
        direct = fsum(fsum(a*b for a,b in zip(row,col))**2 for row in matrix for col in matrix)
        walsh = [fsum((-1)**((x&k).bit_count())*sqrt(p[x]/8) for x in range(8)) for k in range(8)]
        assert abs(val-direct)<1e-12 and abs(val-fsum(w**4 for w in walsh))<1e-12
    assert abs(statistics([1/8]*8)[0]-1)<1e-12
    assert abs(statistics([1]+[0]*7)[0]-1/8)<1e-12
    assert abs(statistics([1/16,3/16]*4)[0]-(1-(1/2)**2/2))<1e-12

def counts(path,n):
    totals=[0]*8
    with path.open() as stream:
        rows=csv.DictReader(stream,delimiter="\t")
        last=0
        for last,row in enumerate(rows,1):
            data=[int(row[f"m{i}"]) for i in range(8)]
            if int(row["sweep"])!=last or min(data)<0 or sum(data)!=n or int(row["ties"])!=0:
                raise ValueError(f"invalid or tied observation at {path.name} sweep {last}")
            totals=[a+b for a,b in zip(totals,data)]
    if last!=4096: raise ValueError(f"unexpected length in {path.name}")
    return totals

def report(folder):
    print(f"Threshold exp(-1/45) = {THRESHOLD:.9f}")
    print("n\tbeta\tchains\tmean purity\tSE\t95% interval\tpooled purity\tcorrelations x,y,z\thot-minus-cold\tflag")
    for cell,(n,beta) in enumerate(CELLS):
        paths=[folder/f"c{cell}-r{rep}.tsv" for rep in range(8)]
        if not all(p.is_file() for p in paths):
            print(n,beta,f"{sum(p.is_file() for p in paths)}/8 complete",sep="\t")
            continue
        rows=[counts(p,n) for p in paths]
        val=[statistics([w/sum(row) for w in row])[0] for row in rows]
        merged=[sum(col) for col in zip(*rows)]
        pooled,corr=statistics([x/sum(merged) for x in merged])
        m=mean(val); se=stdev(val)/sqrt(8)
        low,high=m-CRITICAL*se,m+CRITICAL*se
        print(n,beta,",".join(f"{x:.6f}" for x in val),f"{m:.6f}",f"{se:.6f}",
              f"[{low:.6f},{high:.6f}]",f"{pooled:.6f}",",".join(f"{x:.6f}" for x in corr),
              f"{mean(val[::2])-mean(val[1::2]):.6f}",high<THRESHOLD,sep="\t")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path,nargs="?")
    args=parser.parse_args()
    checks()
    if args.folder:
        report(args.folder)
