"""Read-only comparison of source markers, staged digests and replay records.

Pass the October source root, staged folder and replay transcript, in that order.
This script does not execute the stage, the proof assistant or any input.
"""
import ast
import hashlib
import re
import sys
from pathlib import Path


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path, expected):
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == expected, f"hash mismatch for {path.name}")
    return raw.decode("utf-8")


def compare(pin, staged, report):
    here = Path(__file__).resolve().parent
    evidence = here.parent
    author = evidence / "YM-R134L"
    stage = digest(author / "stage.py",
                   "e11a852866e6782d333bfb1b18030f01a52f5c43e746ff339b89332cb8976740")
    original = digest(author / "lean-audit.txt",
                      "b5b9242e9001e225e33e1c786ef717d452b8e3448f9ff031a5ee196baa770317")
    digest(here / "check.sh",
           "c9265065e39a9172a445dd2111cd31c9552d9e1774fe04a2ab2a8d28a34dac87")
    probe = digest(here / "RawEndpoint.lean",
                   "c371b9688e7b83b58a339d7a3d32fefbcb663c061a4d03f912a896b83603457e")
    tables = {n.targets[0].id: ast.literal_eval(n.value) for n in ast.parse(stage).body
              if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)}
    src = {}
    for key, base, count in [("PIN", pin, 10), ("PLAN", evidence, 8)]:
        require(len(tables[key]) == count, key)
        for path, value in tables[key].items():
            require(path not in src, "duplicate input")
            src[path] = digest(base / path, value)
    markers = [
        ("YM/Analysis/Quadrature.lean", "measurable_pi_lambda _ fun", 2),
        ("YM-R54/GraphTorus.lean", "/-- On a cubic transverse slice", 1),
        ("YM-R56/WilsonRecursion.lean", "theorem native_moments", 1),
        ("YM-R57/IsotropicBox.lean", "theorem short_isotropic", 1),
    ]
    for path, token, times in markers:
        require(src[path].count(token) == times, "staging marker in " + path)

    staged_names = {p.name for p in staged.glob("*.lean")}
    author_names = {p.name for p in author.glob("*.lean")}
    require(len(staged_names) == 16 and len(author_names) == 10, "source counts")
    require(not staged_names & author_names, "ambiguous module")
    hashes = re.findall(r"^([0-9a-f]{64})  (\w+\.lean)$", original, re.MULTILINE)
    require(len(hashes) == 26, "digest count")
    require({name for _, name in hashes} == staged_names | author_names, "module set")
    for value, name in hashes:
        root = staged if name in staged_names else author
        digest(root / name, value)

    head, end = original.rsplit("ACCEPTED ", 1)
    require(end == "Wilson declarations with standard foundations\n", "author terminal line")
    trailer = (here / "endpoint.txt").read_text(encoding="utf-8")
    audit = digest(report, "746e1aa76c089fe738b5fdb97fcbbbaa4cd4ec11cea5360f3101b52b194e0510")
    require(audit == head.replace("COMPILED ", "CHECKED ") + trailer, "replay difference")
    require(audit.count("\nCHECKED ") == 27 and audit.endswith("PASS 27 files\n"), "compilation")
    require(audit.count("depends on axioms:") + audit.count("does not depend on any axioms") == 62,
            "axiom counts")
    for name in re.findall(r"^#print axioms (\w+)$", probe, re.MULTILINE):
        expected = f"'YMR134.Audit.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]"
        require(trailer.count(expected) == 1, name)
    print("PASS 18 pinned inputs, 16 staged modules, 10 author modules and 1 endpoint probe")
    print("PASS 58 common axiom reports and 4 new reports")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("Usage: compare.py OCTOBER STAGED REPLAY")
    compare(*(Path(x) for x in sys.argv[1:]))
