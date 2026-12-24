#!/usr/bin/env python3
"""Import closures in the source at the pin, from the list of import lines made by git grep.
Reads the source as data only (no code of the source is run)."""
import sys, collections, json
base = sys.argv[1]
imports = collections.defaultdict(set)
files = {}
for line in open(base + "/files.txt"):
    f = line.strip()
    mod = f[len("lean/"):-len(".lean")].replace("/", ".")
    files[mod] = f
for line in open(base + "/imports.txt"):
    # FETCH_HEAD:lean/A/B.lean:12:import X.Y
    parts = line.rstrip("\n").split(":", 3)
    f, text = parts[1], parts[3]
    mod = f[len("lean/"):-len(".lean")].replace("/", ".")
    for m in text[len("import "):].split():
        imports[mod].add(m)

def closure(roots):
    seen, todo = set(), list(roots)
    while todo:
        m = todo.pop()
        if m in seen or m not in files:
            continue
        seen.add(m)
        todo.extend(imports[m])
    return seen

A = ["YM.RG.Block", "YM.RG.History", "YM.Gauge.Casimir", "YM.Next.RANK.Determinant", "YM.RG.PathActions",
     "YM.Vac.Caps", "YM.RG.Push", "YM.Trace2.BareEstimate", "YM.Wilson.Symmetry"]
B = ["YM.MergeProof.North.Bardo", "YM.PhysicalNext.RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP.Pane.Divisors"]
for r in A + B:
    print("root", r, "exists:", r in files)
cA, cB = closure(A), closure(B)
print("modules of the source:", len(files))
print("closure A (everything after the existence):", len(cA))
print("closure B (existence):", len(cB))
print("A subset of B:", cA <= cB, " A minus B:", len(cA - cB))
for m in sorted(cA - cB)[:40]:
    print("   only in A:", m)
print("closure of YM.RG.History alone:", len(closure(["YM.RG.History"])))
json.dump({"A": sorted(cA), "B": sorted(cB), "H": sorted(closure(["YM.RG.History"])),
           "files": files}, open(base + "/closures.json", "w"))
