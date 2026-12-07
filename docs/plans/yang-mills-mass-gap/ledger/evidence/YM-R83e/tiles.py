"""Pack or unpack the reviewed integer rule and tiles without binary lookup tables."""
from pathlib import Path
import sys
from finite_controls import read_case

CASES=('pilot0','pilot64','b025','b1','b2','b4')
def pack(raw,names=CASES):
    for name in names:
        path=raw/name
        n,b,rr,zz,vals=read_case(path)
        for line in (path/'nodes.txt').read_text().splitlines():
            print(name,'nodes',line)
        for i in range(len(zz)):
            print(name,'tile',(path/f'tile-{i}.txt').read_text().strip())
def unpack(file,raw,names=CASES):
    raw.mkdir(exist_ok=True)
    cases={name:[] for name in names}
    for line in file.read_text().splitlines():
        name,kind,rest=line.split(' ',2)
        assert name in cases
        path=raw/name
        path.mkdir(exist_ok=True)
        if kind=='nodes':
            cases[name].append(rest)
        else:
            assert kind=='tile'
            tile=int(rest.split()[0])
            assert 0<=tile<128
            (path/f'tile-{tile}.txt').write_text(rest+'\n')
    for name,rows in cases.items():
        (raw/name/'nodes.txt').write_text('\n'.join(rows)+'\n')
        read_case(raw/name)
if __name__=='__main__':
    if sys.argv[1]=='pack': pack(Path(sys.argv[2]),sys.argv[3:] or CASES)
    elif sys.argv[1]=='unpack': unpack(Path(sys.argv[2]),Path(sys.argv[3]),sys.argv[4:] or CASES)
    else: raise ValueError('expected pack or unpack')
