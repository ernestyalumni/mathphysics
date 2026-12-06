import concurrent.futures
import math
import os
from pathlib import Path
import subprocess
import tempfile

base = Path(__file__).parent
z = [-.125233408511,-3/32,-2/32,-1/32,0,1/32,2/32,3/32,.125233408511]
beta = 2.3467
def values(i,r,b):
    return i - 4 + r - 1.5 + ((b % 3)-1)*0.25

with tempfile.TemporaryDirectory(prefix="ym-fifo-") as td:
    d=Path(td)
    manifest=[]
    for i in range(9):
        for r in range(4):
            for suffix in ('fine','old'):
                os.mkfifo(d/f'{i}-{r}.{suffix}')
            manifest.append(f'{i} {r} {156020000+i*100+r} {i}-{r}.fine {i}-{r}.old')
    (d/'manifest').write_text('\n'.join(manifest))
    def emit(i,r,block):
        path=d/f"{i}-{r}.{'old' if block==100 else 'fine'}"
        with path.open('w') as f:
            f.write(f'# twist_node sides=[12, 12, 12, 6] beta=2.3467 axes=0 z={z[i]} seed={156020000+i*100+r} replica={r} burn=3000 meas=150000 overrelax=1 block={block} stack=144\nblock\tplain\tintegrated\n')
            f.flush()
            for b in range(1500):
                v=values(i,r,b)
                if block==1:
                    f.writelines(f'{100*b+j}\t{v+(-1)**j}\t{v+0.125}\n' for j in range(100))
                else:
                    f.write(f'{b}\t{v}\t{v+0.125}\n')
            f.write('# done seconds=0 plaquette=0.5\n')
    proc=subprocess.Popen([base/'reduce',d/'manifest'],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        for i in range(9):
            for r in range(4):
                a,b=ex.submit(emit,i,r,1),ex.submit(emit,i,r,100)
                a.result(timeout=30); b.result(timeout=30)
    out,err=proc.communicate(timeout=20)
    assert proc.returncode==0,err
    print(out.rstrip())
    total=0
    plain=0
    for i,x in enumerate(z):
        left=0 if i==0 else (z[i-1]-x)/2
        right=0 if i==8 else (z[i+1]-x)/2
        possible=[values(i,r,b)+sign for r in range(4) for b in range(3) for sign in (-1,1)]
        def moment(dx): return sum(math.exp(beta*dx*v) for v in possible)/len(possible)
        total+=math.log(moment(left)/moment(right))
        plain-=beta*(right-left)*sum(possible)/len(possible)
    got=[float(line.split()[1]) for line in out.splitlines()[2:5]]
    assert max(abs(x-y) for x,y in zip(got,[total,total-plain,total-plain+beta*(z[-1]-z[0])*.125])) < 1e-9
    print("passed independent finite-stream prediction on all 5,400,000 configuration rows")

