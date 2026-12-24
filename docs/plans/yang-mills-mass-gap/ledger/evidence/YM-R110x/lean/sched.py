#!/usr/bin/env python3
"""Compile an import closure of the pinned source inside the offline Lean container.

Usage (in the container): sched.py JOBS [FIRST]
/nov: directory lean of the pinned source, /patch: the changed files, /packages: the compiled packages (read-only);
/order/edges.txt: "dependency module"; /order/mods.txt: the closure; /out: results.
FIRST: a file with module names that are compiled as early as possible.
A module starts when all its imports have an object, the one with the longest chain above it first. Modules with an
object are skipped, so an interrupted run can be continued. After a failure all modules that do not need the failed
one are still compiled. No option for the kernel or for axioms is passed to Lean."""
import glob, heapq, os, subprocess, sys, time

jobs, first = int(sys.argv[1]), set()
if len(sys.argv) > 2:
    first = set(open(sys.argv[2]).read().split())
log = open("/out/compile.log", "a", buffering=1)
def say(*a): print(time.strftime("%m-%dT%H:%M:%S", time.gmtime()), *a, file=log)

mods = open("/order/mods.txt").read().split()
deps, users = {m: set() for m in mods}, {m: [] for m in mods}
for line in open("/order/edges.txt"):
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
obj = lambda m: f"/out/lib/{path(m)}.olean"
env = dict(os.environ, LEAN_NUM_THREADS="1",
           LEAN_PATH=":".join(["/out/lib"] + glob.glob("/packages/*/.lake/build/lib/lean")))
done = {m for m in mods if os.path.exists(obj(m))}
wait = {m: len(deps[m] - done) for m in mods}
ready = [(m not in first, -height[m], m) for m in mods if m not in done and not wait[m]]
heapq.heapify(ready)
os.makedirs("/out/log", exist_ok=True)
running, failed, new, start = {}, [], 0, time.time()
say(f"=== scheduler: {len(mods)} modules, {len(done)} have an object, {jobs} processes")

while ready or running:
    while ready and len(running) < jobs:
        m = heapq.heappop(ready)[2]
        root = "/patch" if os.path.exists(f"/patch/{path(m)}.lean") else "/nov"
        os.makedirs(os.path.dirname(obj(m)), exist_ok=True)
        out = open(f"/out/log/{m}.log", "w")
        p = subprocess.Popen(["nice", "-n", "19", "lean", "-j", "1", "-D", "maxHeartbeats=0", "-D", "maxRecDepth=4096",
                              "-o", obj(m) + ".part", path(m) + ".lean"], cwd=root, env=env, stdout=out,
                             stderr=subprocess.STDOUT)
        out.close(); running[p.pid] = (p, m, root)
    pid, status = os.wait()
    if pid not in running: continue
    p, m, root = running.pop(pid); p.returncode = status
    if status == 0:
        os.replace(obj(m) + ".part", obj(m)); done.add(m); new += 1
        if root == "/patch": say("ok, changed file:", m)
        for u in users[m]:
            wait[u] -= 1
            if not wait[u]: heapq.heappush(ready, (u not in first, -height[u], u))
        if new % 100 == 0: say(f"{len(done)} of {len(mods)} modules, {(time.time() - start) / new:.2f} s per module")
    else:
        failed.append(m); say("FAIL", m)
        try: os.remove(obj(m) + ".part")
        except FileNotFoundError: pass

errors = sorries = 0
for m in mods:
    try: text = open(f"/out/log/{m}.log").read()
    except FileNotFoundError: continue
    errors += ": error" in text; sorries += "sorry" in text.lower()
say(f"=== end: {len(done)} of {len(mods)} modules have an object, {len(failed)} failed, "
    f"{len(mods) - len(done) - len(failed)} not tried; logs with an error: {errors}, logs that mention sorry: {sorries}")
