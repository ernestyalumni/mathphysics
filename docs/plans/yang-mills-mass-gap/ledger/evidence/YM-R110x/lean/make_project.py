"""YM-R110x: put the changed November source and the files of this repository into one Lake project.

usage: python3 -I make_project.py SOURCE EVIDENCE OUT [--check]

SOURCE    the directory `lean` of the November source at the pin (it is only read)
EVIDENCE  the directory ledger/evidence of this repository, with the folders YM-R110x, YM-R110xa, ..., YM-R110xm
OUT       a directory that does not exist yet
--check   only look at the imports and write nothing

The project is a copy of the source with the 19 files of `patch_source.py` changed, one more directory `TorusGap` and one more
library in lakefile.toml.  Then, with the network for the first two steps:

    cd OUT
    lake exe cache get          # compiled Mathlib
    lake build TorusGap         # about 5,300 modules; with 8 cores plan for several hours, and for 4 GB per process

There are two last files.  Theorem.lean prints the axioms of the theorem.  AuditFinal.lean (YM-R110xi) prints them again and
lists which changed declarations of the source the proof uses.
"""
from pathlib import Path
import re, shutil, subprocess, sys

args = [a for a in sys.argv[1:] if a != '--check']
check = '--check' in sys.argv
source, evidence, out = (Path(a) for a in args)
here = Path(__file__).resolve().parent
ROOTS = ('Theorem', 'AuditFinal')
LIBS = ('Mathlib', 'Lean', 'Batteries', 'Aesop', 'Init', 'Std', 'Qq', 'ProofWidgets', 'Plausible')

# our files, by module name
ours = {}
for folder in sorted(evidence.glob('YM-R110x*/lean')):
    for f in sorted(folder.glob('*.lean')):
        if f.stem in ours:
            sys.exit(f'two files with the name {f.name}: {ours[f.stem]} and {f}')
        ours[f.stem] = f

def imports(path):
    return re.findall(r'^import\s+(\S+)', path.read_text(), re.M)

used, order, missing, of_source = set(), [], set(), set()
def visit(name, chain=()):
    if name in used:
        return
    if name in chain:
        sys.exit('circular import: ' + ' '.join(chain + (name,)))
    for m in imports(ours[name]):
        if m in ours:
            visit(m, chain + (name,))
        elif m.split('.')[0] in LIBS:
            pass
        elif (source / (m.replace('.', '/') + '.lean')).is_file():
            of_source.add(m)
        else:
            missing.add((name, m))
    used.add(name); order.append(name)
for root in ROOTS:
    visit(root)
if missing:
    sys.exit('imports that were not found: ' + ', '.join(f'{b} (in {a})' for a, b in sorted(missing)))
print(f'{len(order)} files of this repository, in this order:', *order)
print(f'they import {len(of_source)} modules of the source:', *sorted(of_source))
print('not needed for the theorem:', *sorted(set(ours) - used))
if check:
    sys.exit(0)

out.mkdir(parents=True)
for item in source.iterdir():
    if item.name in ('.lake', 'build'):
        continue
    (shutil.copytree if item.is_dir() else shutil.copy2)(item, out / item.name)
patch = out / 'patch-of-YM-R110x'
patch.mkdir()
subprocess.run([sys.executable, '-I', str(here / 'patch_source.py'), str(source), str(patch)], check=True)
n = 0
for f in patch.rglob('*.lean'):
    target = out / f.relative_to(patch)
    assert target.is_file(), target
    shutil.copy2(f, target); n += 1
assert n == 19, n
shutil.rmtree(patch)
(out / 'TorusGap').mkdir()
for name in order:
    shutil.copy2(ours[name], out / 'TorusGap' / f'{name}.lean')
with open(out / 'lakefile.toml', 'a') as f:
    f.write(f'\n[[lean_lib]]\nname = "TorusGap"\nsrcDir = "TorusGap"\nroots = {str(list(ROOTS)).replace(chr(39), chr(34))}\n')
print(f'project written to {out}: {n} changed files of the source, {len(order)} files in TorusGap')
