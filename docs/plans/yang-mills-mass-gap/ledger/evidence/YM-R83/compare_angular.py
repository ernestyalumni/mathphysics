"""Compare the independent direct angular integral against the interval results."""
from decimal import Decimal
import json
from pathlib import Path
import sys
root,angular=Path(sys.argv[1]),Path(sys.argv[2])
differences={}
for line in angular.read_text().splitlines():
    L,shape,h,z,unprojected=line.split()
    key=(int(L),shape,int(h))
    assert key not in differences
    low,high=map(Decimal,json.loads((root/f'L{L}-{shape}.json').read_text())['logZ'][h])
    x=Decimal(z)
    differences[key]=max(low-x,x-high,Decimal(0))
assert len(differences)==105
value,key=max((v,k) for k,v in differences.items())
assert value<Decimal('1e-11')
print(f'105 independent log traces checked. Largest distance from a certified interval {value:.3e} at L={key[0]}, shape={key[1]}, h={key[2]}.')
