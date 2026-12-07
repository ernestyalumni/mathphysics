"""Reopen the original streams and verify their N11 hashes before extracting bin means."""
from hashlib import sha256
from pathlib import Path
import sys
receipts=Path(sys.argv[1]).read_text().splitlines()
expected={int(x.split()[0]):(x.split()[1],int(x.split()[2])) for x in receipts if 'max float/decimal' in x}
result=[]
for name in sorted(sys.argv[3:]):
    p=Path(name)
    seed=int(p.name.split('-')[3])
    if seed%2: continue
    digest=sha256();n=0
    with p.open('rb') as stream:
        for line in stream:
            digest.update(line)
            if line.startswith(b'GB\t'):
                label,block,cl,count,*data=line.decode().split()
                assert int(block)==n and cl=='0' and len(data)==4 and count=='100'
                result.append('\t'.join([str(seed),block,count]+data));n+=1
    assert (digest.hexdigest(),n)==expected[seed]
    print(seed,n,digest.hexdigest())
assert len({row.split('\t')[0] for row in result})==6
Path(sys.argv[2]).write_text('\n'.join(result)+'\n')
