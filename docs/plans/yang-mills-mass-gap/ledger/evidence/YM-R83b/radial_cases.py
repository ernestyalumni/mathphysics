"""Bound the three-toron constant at increasingly fine resolutions."""
import os
from pathlib import Path
import subprocess
import sys

root=Path(__file__).resolve().parent
for size in [64,256,1024,4096,16384,32768]:
    out=root/f'radial-{size}.txt'
    if not out.exists():
        gen=subprocess.Popen([sys.executable,'radii_table.py',str(size)],stdout=subprocess.PIPE)
        try:
            value=subprocess.run(['./radial_integral'],stdin=gen.stdout,stdout=subprocess.PIPE,check=True).stdout
        finally:
            gen.stdout.close()
            rc=gen.wait()
        if rc: raise RuntimeError(rc)
        temp=out.with_suffix('.next')
        temp.write_bytes(value)
        os.replace(temp,out)
    print(out.read_text().strip(),flush=True)
