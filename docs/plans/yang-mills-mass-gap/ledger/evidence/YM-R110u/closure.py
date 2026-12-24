"""YM-R110u: which modules of the November source lie in the part that the patched build compiles.

Input (stdin): the output of
    git grep -n "^import " <pin> -- lean
run in a checkout of the source at the pin c1bb5a5566b2bad9d593980d470439f815895317.
Each line reads  <rev>:lean/A/B.lean:<line>:import X.Y .
Output: sizes of import closures and a membership table.  Nothing is compiled; this is a
reading of the import statements only.
"""
import sys

graph = {}
for line in sys.stdin:
    parts = line.rstrip("\n").split(":", 3)
    if len(parts) != 4 or not parts[3].startswith("import "):
        continue
    path = parts[1]
    if not (path.startswith("lean/") and path.endswith(".lean")):
        continue
    module = path[len("lean/"):-len(".lean")].replace("/", ".")
    target = parts[3][len("import "):].split()[0]
    graph.setdefault(module, set()).add(target)


def closure(root):
    seen, stack = set(), [root]
    while stack:
        m = stack.pop()
        if m in seen:
            continue
        seen.add(m)
        stack.extend(x for x in graph.get(m, ()) if x not in seen)
    return {m for m in seen if not m.startswith(("Mathlib", "Init", "Lean", "Std", "Batteries", "Aesop", "Qq"))}


BARDO = "YM.MergeProof.North.Bardo"
NOEL = "YM.MergeProof.Noel"
EXIST = "Comparators.Existence.Solution"
bardo, noel, exist = closure(BARDO), closure(NOEL), closure(EXIST)
print(f"modules with imports read: {len(graph)}")
print(f"closure of {BARDO}: {len(bardo)}")
print(f"closure of {NOEL}: {len(noel)} ({len(noel - bardo)} beyond Bardo)")
print(f"closure of {EXIST}: {len(exist)} ({len(exist - bardo)} beyond Bardo)")
print()
rows = [
    ("uniform bound on insertions (Wcmain)", "YM.Extraction.Center"),
    ("proof of Wcmain (centered)", "YM.Extra.MULTISOURCE_BOUNDS.Application"),
    ("chessboard norm (rootTest)", "YM.Cells.Tiling"),
    ("chessboard theorem (tiles)", "YM.Cells.Chess"),
    ("tiling centered at a site", "YM.Cells.Packing"),
    ("order of the limits (late, upper)", "YM.Extraction.Orders"),
    ("lattice moments of tokens (numeric)", "YM.Extraction.LatticeFamily"),
    ("weak comparison (CompleteWeak, sponsored)", "YM.MergeProof.East.Gran"),
    ("Granular, realizes_stations", "YM.Next.UV_STRESS.Granular"),
    ("Balances", "YM.Next.UV_STRESS.Glide"),
    ("Wheel, inspection, Spots", "YM.Next.UV_STRESS.Fringe"),
    ("Station, Admissible, Stations", "YM.Next.UV_STRESS.Station"),
    ("free table (standard)", "YM.Cells.Corrected"),
    ("transfer of a token (TransferData.Based)", "YM.Source.Insertion"),
    ("family, tokens, Makes", "YM.Source.Construction"),
    ("Chateau.reception", "YM.MergeProof.Almandine"),
    ("Velour", "YM.MergeProof.North.Bonus"),
    ("himalayas", BARDO),
    ("noel", NOEL),
    ("first extension (short-distance jets)", "YM.Pert.FirstTarget"),
    ("Maxwell limit of the public statement", "YangMills.WilsonProof.SampledCoordinates"),
    ("unpatched file with a changed statement", "YM.MS.Color.Only"),
    ("unpatched file with a changed statement", "YM.MS.Color.Triple"),
    ("unpatched file with a changed statement", "YM.RegulatorIR.Pupil.Earned"),
    ("unpatched file with a changed statement", "YM.RG08.Rudder.Loop.Console"),
    ("unpatched file with a changed statement", "YM.MSbar.Chord.Beds"),
]
print(f"{'content':45s} {'module':50s} {'Bardo':6s} {'Noel':6s} {'existence':9s}")
for what, m in rows:
    known = m in graph
    f = lambda s: ("yes" if m in s else "no") if known else "?"
    print(f"{what:45s} {m:50s} {f(bardo):6s} {f(noel):6s} {f(exist):9s}")
