"""Verify the three recorded replays without running Lean or executing staging code.

Pass the pinned October source root. Optional arguments are the two regenerated
staging directories, followed by the three fresh transcripts in increasing order.
"""
import hashlib
import sys
from pathlib import Path


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def check(data, fingerprint):
    require(hashlib.sha256(data).hexdigest() == fingerprint, "digest " + fingerprint)
    return data


def verify(root, data):
    here = Path(__file__).resolve().parent
    ev = here.parent
    author = ev / "YM-R134L"
    for rel, first, last in [
        ("YM/Complex/Holder.lean", "abbrev M (", "/-- Multiplicative inputs"),
        ("YM/Complex/Holder.lean", "def combine", "lemma contract_mul"),
        ("YM/Lattice/Site.lean", "abbrev Side", "abbrev Site"),
        ("YM/Space/Index.lean", "abbrev Axis", "abbrev SpaceAxis"),
        ("YM/Slice/Levels.lean", "abbrev Flat", "abbrev Row"),
        ("YM-R54/GraphCollision.lean", "abbrev Z ", "theorem rectangular_collision"),
    ]:
        text = ((root if rel.startswith("YM/") else ev) / rel).read_text(encoding="utf-8")
        require(text.count(first) == text.count(last) == 1, rel)
        require(text.index(first) < text.index(last), rel + " order")
    source = check((author / "lean-audit.txt").read_bytes(),
                   "b5b9242e9001e225e33e1c786ef717d452b8e3448f9ff031a5ee196baa770317")
    old = source.rsplit(b"ACCEPTED ", 1)[0].replace(b"COMPILED ", b"CHECKED ")
    first = old + (here / "endpoint.txt").read_bytes()
    both = (here / "orientations.txt").read_bytes()
    prefix = first.removesuffix(b"PASS 27 files\n")
    cut = both.index(b"CHECKED OneLink\n") + len(b"CHECKED OneLink\n")
    second = prefix + both[:cut] + b"PASS 28 files\n"
    third = prefix + both
    logs = [first, second, third]
    for k, (log, sha, n) in enumerate(zip(logs, [
        "746e1aa76c089fe738b5fdb97fcbbbaa4cd4ec11cea5360f3101b52b194e0510",
        "eb9614bcab1dd8efd7858977acd462ffce28738495cc358ee59e571b15307d33",
        "400184356f5612d77501abe872f03dd234296a724ca846aa7a73b2d85ba346c3",
    ], [62, 67, 71])):
        check(log, sha)
        require(log.count(b"\nCHECKED ") == 27 + k, "module count")
        require(log.endswith(f"PASS {27+k} files\n".encode()), "completion")
        require(log.count(b"depends on axioms:") + log.count(b"does not depend on any axioms")
                == n, "report count")
    for name in ["RawEndpoint", "OneLink", "AxisProbe"]:
        body = (here / (name + ".lean")).read_bytes()
        line = f"{hashlib.sha256(body).hexdigest()}  {name}.lean\n".encode()
        require(third.count(line) == 1, name)
        for row in body.decode().splitlines():
            if row.startswith("#print axioms "):
                label = row.split()[-1]
                standard = ("propext, Quot.sound" if label == "distinct_neighbor"
                            else "propext, Classical.choice, Quot.sound")
                text = f"'YMR134.Audit.{label}' depends on axioms: [{standard}]\n"
                require(third.count(text.encode()) == 1, label)
    check((here / "semantic.sh").read_bytes(),
          "beb4dbda87d1ff46f2c4c761ccece8db890c2d54fbf4e02890d62dbbcb7d60ba")
    check((here / "axis.sh").read_bytes(),
          "3ed854d6a1f05062f31daccf752d3a3426336e9d2a3a691ede2181aacfc58dc2")
    print("PASS six ordered cut pairs and all archived transcript digests (27, 28, 29)")
    if data:
        from runpy import run_path
        compare = run_path(str(here / "compare.py"))["compare"]
        for stage in data[:2]:
            compare(root, stage, data[2])
        for path, log in zip(data[2:], logs):
            require(path.read_bytes() == log, path.name)
        print("PASS both staging directories and all three external transcripts")


if __name__ == "__main__":
    if len(sys.argv) not in [2, 7]:
        raise SystemExit("Usage: verify.py OCTOBER [STAGE1 STAGE2 LOG27 LOG28 LOG29]")
    verify(Path(sys.argv[1]), list(map(Path, sys.argv[2:])))
