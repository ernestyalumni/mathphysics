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
    assert phase in ('pilot','half','quarter','quarter-first','quarter-rest')
    cases = {'pilot':[(2,0),(4,0)],
             'half':[(2,i) for i in range(1,6)],
             'quarter':[(4,i) for i in range(1,18)],
             'quarter-first':[(4,i) for i in range(1,9)],
             'quarter-rest':[(4,i) for i in range(9,18)]}
    root = Path(name)
    program = str((Path('build')/name).resolve())
    root.mkdir(exist_ok=True)
    for u,i in cases[phase]:
        for mode in ('down','up'):
            start = time.monotonic()
            output = root/f'u{u}-{mode}-{i:02d}.bin'
            temp = output.with_suffix('.part')
            assert not output.exists() and not temp.exists()
            with open(output.with_suffix('.log'),'xb') as log:
                subprocess.run([program, str(u),mode,str(i),str(temp)],
                               stderr=log,check=True,timeout=1600)
            assert temp.stat().st_size == 32+4*({2:131072,4:98304}[u])
            os.rename(temp,output)
            digest=hashlib.sha256(output.read_bytes()).hexdigest()
            print(output, digest, f'{time.monotonic()-start:.3f} s', flush=True)

if __name__=='__main__':
    main()
