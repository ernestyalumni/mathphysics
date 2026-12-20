"""Compare N38h primary and independent outputs using the frozen absolute tolerance."""
import csv
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import sys

TOLERANCE=F(1,10**7)
FIELDS=('delta_up','mean_lo','mean_hi','std_lo','std_hi','ratio2_lo','ratio2_hi')

def load(path):
    with path.open() as fp:
        records=list(csv.DictReader(fp))
    table={(F(r['s']),r['case']):r for r in records}
    assert len(table)==len(records)==60
    return table

def main(primary,other):
    a,b=load(primary),load(other)
    assert a.keys()==b.keys()
    print('sha256',sha256(other.read_bytes()).hexdigest())
    sign=sum(a[k]['decision']==b[k]['decision'] for k in a)
    print('matching_keys',len(a),'matching_decisions',sign)
    mismatches=0
    worst=(F(0),None,None)
    for field in FIELDS:
        diff=[(abs(F(a[k][field])-F(b[k][field])),k) for k in a]
        count=sum(error>TOLERANCE for error,k in diff)
        err,k=max(diff)
        print(field,'mismatches',count,'max_abs',format(float(err),'.12g'),'key',*k)
        mismatches+=count
        if err>worst[0]:
            worst=err,k,field
    print('total_numeric',len(a)*len(FIELDS),'failed_numeric',mismatches)
    if worst[1] is not None:
        print('worst_exact',worst[0],'key',*worst[1],worst[2])
    return int(sign!=len(a) or mismatches>0)
if __name__=='__main__':
    sys.exit(main(Path(sys.argv[1]),Path(sys.argv[2])))
