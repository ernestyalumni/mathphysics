"""One niced worker, no scheduler. Pilot first, resume on explicit channel ranges."""
import hashlib
import os
import subprocess
import sys
import time
from pathlib import Path

def main():
    name, phase = sys.argv[1:3]
    assert name in ('angular','newton')
    assert phase in ('pilot','first','rest','last')
    cases={'pilot': [(8,0),(128,0)],
           'first': [(L,i) for L in (8,128) for i in range(1,6)],
           'rest': [(L,i) for L in (12,16) for i in range(6)],
           'last': [(L,i) for L in (32,64) for i in range(6)]}
    root = Path(name)
    program = str((Path('build')/name).resolve())
    root.mkdir(exist_ok=True)
    for u,i in cases[phase]:
        for mode in ('down','up'):
            start = time.monotonic()
            output = root/f'L{u}-{mode}-{i:02d}.bin'
            temp = output.with_suffix('.part')
            assert not output.exists() and not temp.exists()
            with open(output.with_suffix('.log'),'xb') as log:
                subprocess.run([program, str(u),mode,str(i),str(temp)],
                               stderr=log,check=True,timeout=1600)
            assert temp.stat().st_size == 32+4*524288
            os.rename(temp,output)
            digest=hashlib.sha256(output.read_bytes()).hexdigest()
            print(output, digest, f'{time.monotonic()-start:.3f} s', flush=True)

if __name__=='__main__':
    main()
