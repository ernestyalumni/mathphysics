#!/usr/bin/env python3
"""YM-R110ye: the registered full run over all files behind the joint theorem.  What is run and what counts as a pass: REGISTRATION.md.

  full_run.py collect REPO FILES SRC          take the files from their commits into the new folder SRC and compare the SHA-256 sums
  full_run.py compile FILES SRC OUT [JOBS]    compile all of them into the new folder OUT, in the order of the imports
  full_run.py check   FILES OUT               read the logs: errors, `sorry`, axioms
  full_run.py replay  FILES OUT LOGS [JOBS]   the kernel checker over the same objects, after the control

FILES has lines "SHA256 MODULE COMMIT PATH".  In `replay` the modules of the source that are listed in replay-extra.txt are checked too.

compile and replay call Lean in a container without a network; the names are not part of this repository and come from the environment:
  YM_CONTAINER   its name
  YM_IN_SRC, YM_IN_OUT        SRC and OUT as the container sees them
  YM_IN_LIB                   objects of the changed source
  YM_IN_PACKAGES, YM_PACKAGES the packages (Mathlib and what it needs), as the container and as this script see them
  YM_IN_CONTROL               folder with BadControl.olean
"""
import hashlib, os, re, subprocess, sys, time
from pathlib import Path

OK = {'propext', 'Classical.choice', 'Quot.sound'}
KILLED = (137, 139, 247)
env = os.environ.get

def table(path):
    return [l.split() for l in open(path) if l.strip() and not l.startswith('#')]
def sha(b):
    return hashlib.sha256(b).hexdigest()
def now():
    return time.strftime('%H:%M:%S', time.gmtime())
class Log:
    def __init__(self, path): self.f = open(path, 'w')
    def __call__(self, t): self.f.write(t + '\n'); self.f.flush(); print(t, flush=True)

def collect(repo, files, src):
    os.makedirs(src)
    for s, m, c, p in table(files):
        b = subprocess.run(['git', '-C', repo, 'show', f'{c}:{p}'], capture_output=True, check=True).stdout
        if sha(b) != s: sys.exit(f'{m}: the sum of {c}:{p} is {sha(b)}, not {s}')
        Path(src, m + '.lean').write_bytes(b)
    print(len(table(files)), 'files taken from their commits; all sums agree')

def lean_path():
    return ':'.join([env('YM_IN_OUT'), env('YM_IN_LIB')] +
        [f'{env("YM_IN_PACKAGES")}/{p}/.lake/build/lib/lean' for p in sorted(os.listdir(env('YM_PACKAGES')))])
def docker(cwd, path, *cmd):
    return ['docker', 'exec', '-w', cwd, '-e', 'LEAN_PATH=' + path, '-e', 'LEAN_NUM_THREADS=1', env('YM_CONTAINER'), 'nice', '-n', '19', *cmd]

def compile_all(files, src, out, jobs=3):
    t = table(files); names = [m for _, m, _, _ in t]; deps = {}; heavy = set()
    for s, m, _, _ in t:
        b = Path(src, m + '.lean').read_bytes()
        if sha(b) != s: sys.exit(f'{m}: not the file of the list')
        imp = re.findall(r'^import +(\S+)', b.decode(), re.M)
        deps[m] = {i for i in imp if i in names}
        if any(i.startswith(('YM.MergeProof', 'YM.PhysicalNext', 'YM.UVExtension', 'YM.RGComparison')) for i in imp): heavy.add(m)
        for i in imp:
            if i not in names and not i.startswith(('Mathlib', 'YM.', 'Lean')): sys.exit(f'{m} imports {i}, which is not in the list')
    grew = True
    while grew:
        grew = False
        for m in names:
            if m not in heavy and deps[m] & heavy: heavy.add(m); grew = True
    os.makedirs(out); os.chmod(out, 0o777)
    say = Log(f'{out}/run.log')
    say(f'# start {time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())} UTC, {len(names)} files, at most {jobs} at a time, at most one of the {len(heavy)} that load the whole source')
    say('# ' + subprocess.run(docker('/', lean_path(), 'lean', '--version'), capture_output=True, text=True).stdout.strip())
    done, run, again, k, failed = set(), {}, set(), 0, False
    while len(done) < len(names):
        for m, (p, t0) in list(run.items()):
            r = p.poll()
            if r is None: continue
            del run[m]
            if r == 0: k += 1; done.add(m); say(f'{now()} PASS {k} {m} ({time.time() - t0:.0f} s)')
            elif r in KILLED and m not in again: again.add(m); say(f'# {now()} killed (exit {r}), to be repeated alone: {m}')
            else: failed = True; say(f'FAIL {m} exit {r}'); say(open(f'{out}/{m}.log').read()[:3000])
        if failed:
            if not run: break
            time.sleep(1); continue
        alone = any(m in again for m in run)
        for m in names:
            if alone or len(run) >= jobs: break
            if m in done or m in run or not deps[m] <= done: continue
            if m in heavy and any(x in heavy for x in run): continue
            if m in again and run: continue
            run[m] = subprocess.Popen(docker(env('YM_IN_SRC'), lean_path(), 'lean', '-j', '1', '-D', 'maxHeartbeats=0', '-D', 'maxRecDepth=4096',
                '-o', f'{env("YM_IN_OUT")}/{m}.olean', m + '.lean'), stdout=open(f'{out}/{m}.log', 'w'), stderr=subprocess.STDOUT), time.time()
            if m in again: alone = True
        time.sleep(.3)
    say('FAILED' if failed else f'ALL PASS {len(done)} {time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())} UTC')

def check(files, out):
    n = lines = none = 0; bad = []
    for _, m, _, _ in table(files):
        p = Path(out, m + '.log')
        if not p.exists() or not Path(out, m + '.olean').exists(): bad.append((m, 'no log or no object')); continue
        n += 1; t = p.read_text()
        for x in re.finditer(r"'([^']+)' depends on axioms: \[([^\]]*)\]", t):
            lines += 1; a = {y.strip() for y in x.group(2).split(',') if y.strip()}
            if not a <= OK: bad.append((m, x.group(1), sorted(a)))
        none += len(re.findall('does not depend on any axioms', t))
        bad += [(m, w) for w in ('error:', 'sorry', 'admit') if w in t]
    print(f'{n} files with log and object; {lines} lines on axioms, all within propext, Classical.choice, Quot.sound; {none} theorems without an axiom; problems: {bad}')
    return not bad

def replay(files, out, logs, jobs=2):
    names = [m for _, m, _, _ in table(files)]
    extra = [l.strip() for l in open(Path(__file__).resolve().parent / 'replay-extra.txt') if l.strip()]
    os.makedirs(logs); say = Log(f'{logs}/replay.log')
    def start(m, first=''):
        return subprocess.Popen(docker('/', first + lean_path(), 'leanchecker', '-v', m), stdout=open(f'{logs}/{m}.log', 'w'), stderr=subprocess.STDOUT), time.time()
    say(f'# start {time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())} UTC, {len(names)} of our modules and {len(extra)} of the source, at most {jobs} at a time')
    p, _ = start('BadControl', env('YM_IN_CONTROL') + ':'); r = p.wait(); t = open(f'{logs}/BadControl.log').read()
    if r == 0 or 'found a problem' not in t: say('CONTROL FAILED: the module with the false theorem was accepted, or the checker did not run: ' + t[:500]); return
    say(f'{now()} control: the module with the false theorem is refused')
    todo, run, k, bad, again = names + extra, {}, 0, [], set(); total = len(todo)
    while todo or run:
        for m, (p, t0) in list(run.items()):
            r = p.poll()
            if r is None: continue
            del run[m]; t = open(f'{logs}/{m}.log').read()
            if r == 0 and f'replaying {m}' in t: k += 1; say(f'{now()} REPLAY {k} {m} ({time.time() - t0:.0f} s)')
            elif r in KILLED and m not in again: again.add(m); todo.append(m); say(f'# {now()} killed (exit {r}), to be repeated alone: {m}')
            else: bad.append(m); say(f'BAD {m} exit {r}: {t[:600]}')
        alone = any(m in again for m in run)
        while todo and len(run) < jobs and not alone:
            if todo[0] in again and run: break
            m = todo.pop(0); run[m] = start(m); alone = m in again
        time.sleep(.3)
    say((f'ALL REPLAYED {k}' if not bad and k == total else f'PROBLEMS: {bad}') + time.strftime(' %Y-%m-%d %H:%M:%S', time.gmtime()) + ' UTC')

if __name__ == '__main__':
    what, *a = sys.argv[1:]
    if what == 'collect': collect(*a)
    elif what == 'compile': compile_all(*a[:3], *(int(x) for x in a[3:]))
    elif what == 'check': sys.exit(0 if check(*a) else 1)
    elif what == 'replay': replay(*a[:3], *(int(x) for x in a[3:]))
    else: sys.exit(__doc__)
