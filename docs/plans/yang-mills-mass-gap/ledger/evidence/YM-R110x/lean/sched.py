#!/usr/bin/env python3
"""Compile an import closure of the pinned source inside the offline Lean container.

Usage (in the container): sched.py JOBS [FIRST [ALONE]]
/nov: directory lean of the pinned source, /patch: the changed files, /packages: the compiled packages (read-only);
/order/edges.txt: "dependency module"; /order/mods.txt: the closure; /out: results.
FIRST: a file with module names that are compiled as early as possible.
ALONE: a file with module names that are compiled first of all and while nothing else runs.
A module that is killed by a signal (memory limit of the container) is repeated once, alone.
A module starts when all its imports have an object, the one with the longest chain above it first. Modules with an
object are skipped, so an interrupted run can be continued. After a failure all modules that do not need the failed
one are still compiled. No option for the kernel or for axioms is passed to Lean."""
import glob, heapq, os, subprocess, sys, time

jobs, first, alone = int(sys.argv[1]), set(), set()
R = os.environ.get("SCHED_ROOT", "")          # only for a test outside the container
if len(sys.argv) > 2:
    first = set(open(sys.argv[2]).read().split())
if len(sys.argv) > 3:
    alone = set(open(sys.argv[3]).read().split())
log = open(R + "/out/compile.log", "a", buffering=1)
def say(*a): print(time.strftime("%m-%dT%H:%M:%S", time.gmtime()), *a, file=log)

mods = open(R + "/order/mods.txt").read().split()
deps, users = {m: set() for m in mods}, {m: [] for m in mods}
for line in open(R + "/order/edges.txt"):
    d, m = line.split()
    if d not in deps[m]:
        deps[m].add(d); users[d].append(m)
order, left = [], {m: len(deps[m]) for m in mods}
stack = [m for m in mods if not left[m]]
while stack:
    m = stack.pop(); order.append(m)
    for u in users[m]:
        left[u] -= 1
        if not left[u]: stack.append(u)
assert len(order) == len(mods), "cycle"
height = {}
for m in reversed(order):
    height[m] = 1 + max((height[u] for u in users[m]), default=0)

path = lambda m: m.replace(".", "/")
obj = lambda m: f"{R}/out/lib/{path(m)}.olean"
env = dict(os.environ, LEAN_NUM_THREADS="1",
           LEAN_PATH=":".join(["/out/lib"] + glob.glob("/packages/*/.lake/build/lib/lean")))
done = {m for m in mods if os.path.exists(obj(m))}
wait = {m: len(deps[m] - done) for m in mods}
key = lambda m: (m not in alone, m not in first, -height[m], m)
ready = [key(m) for m in mods if m not in done and not wait[m]]
heapq.heapify(ready)
os.makedirs(R + "/out/log", exist_ok=True)
running, failed, new, start = {}, [], 0, time.time()
say(f"=== scheduler: {len(mods)} modules, {len(done)} have an object, {jobs} processes")

while ready or running:
    while ready and len(running) < jobs and not any(r[1] in alone for r in running.values()):
        if ready[0][-1] in alone and running: break
        m = heapq.heappop(ready)[-1]
        root = R + ("/patch" if os.path.exists(f"{R}/patch/{path(m)}.lean") else "/nov")
        os.makedirs(os.path.dirname(obj(m)), exist_ok=True)
        out = open(f"{R}/out/log/{m}.log", "w")
        p = subprocess.Popen(["nice", "-n", "19", "lean", "-j", "1", "-D", "maxHeartbeats=0", "-D", "maxRecDepth=4096",
                              "-o", obj(m) + ".part", path(m) + ".lean"], cwd=root, env=env, stdout=out,
                             stderr=subprocess.STDOUT)
        out.close(); running[p.pid] = (p, m, root)
    pid, status = os.wait()
    if pid not in running: continue
    p, m, root = running.pop(pid); p.returncode = status
    if status == 0:
        os.replace(obj(m) + ".part", obj(m)); done.add(m); new += 1
        if root == R + "/patch": say("ok, changed file:", m)
        if m in alone: say("ok, compiled alone:", m)
        for u in users[m]:
            wait[u] -= 1
            if not wait[u]: heapq.heappush(ready, key(u))
        if new % 100 == 0: say(f"{len(done)} of {len(mods)} modules, {(time.time() - start) / new:.2f} s per module")
    else:
        if os.WIFSIGNALED(status) and m not in alone:
            alone.add(m); heapq.heappush(ready, key(m)); say("killed by signal", os.WTERMSIG(status), "- is repeated alone:", m)
        else:
            failed.append(m); say("FAIL", m, "status", status)
        try: os.remove(obj(m) + ".part")
        except FileNotFoundError: pass

errors = sorries = 0
for m in mods:
    try: text = open(f"{R}/out/log/{m}.log").read()
    except FileNotFoundError: continue
    errors += ": error" in text; sorries += "sorry" in text.lower()
say(f"=== end: {len(done)} of {len(mods)} modules have an object, {len(failed)} failed, "
    f"{len(mods) - len(done) - len(failed)} not tried; logs with an error: {errors}, logs that mention sorry: {sorries}")
