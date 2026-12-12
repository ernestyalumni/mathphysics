"""Compare the complete R143 replay transcript with its exact input sources.

This is a consistency check. Kernel verification is performed by check.sh.
Run with the evidence directory, the staged source directory, and a log.
"""
import re
from hashlib import sha256
from pathlib import Path
from sys import argv

evidence, staged, log = map(Path, argv[1:])
check = (evidence / "YM-R143/check.sh").read_text()
block = check.split("for source in \\\n", 1)[1].split("\ndo\n", 1)[0]
modules = [line.strip().removesuffix(" \\") for line in block.splitlines()]
allowed = {"propext", "Classical.choice", "Quot.sound"}
expected_header = (
    "Lean (version 4.35.0, x86_64-unknown-linux-gnu, "
    "commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)"
)
body = log.read_text().splitlines()
lines = iter(body)


def expect(wanted):
    actual = next(lines, None)
    if actual != wanted:
        raise ValueError(f"Expected {wanted!r}, found {actual!r}")


def axioms(line, decl):
    match = re.fullmatch(
        r"'([^']+)' (?:depends on axioms: \[([^\]]+)\]|does not depend on any axioms)",
        line,
    )
    if not match:
        raise ValueError(f"Expected axiom report for {decl}, found {line!r}")
    qualified, names = match.groups()
    if not (qualified == decl or qualified.endswith("." + decl)):
        raise ValueError(f"Expected {decl}, found {qualified}")
    if names and not set(names.split(", ")).issubset(allowed):
        raise ValueError(f"Unexpected axioms for {decl}: {names}")
    return qualified


expect(expected_header)
seen = set()
printed = []
new = 0
for module in modules:
    root = evidence if "/" in module else staged
    path = root / (module + ".lean")
    if path.name in seen:
        raise ValueError(f"Duplicate staged name: {path.name}")
    seen.add(path.name)
    raw = path.read_bytes()
    expect(f"{sha256(raw).hexdigest()}  {path.name}")
    targets = re.findall(r"^#print axioms (\S+)$", raw.decode(), re.MULTILINE)
    for target in targets:
        found = axioms(next(lines, ""), target)
        if found in printed:
            raise ValueError(f"Duplicate declaration: {found}")
        printed.append(found)
    if module.startswith("YM-R143/"):
        scopes = []
        names = []
        for row in raw.decode().splitlines():
            if row.startswith("namespace "):
                scopes.append(row.split()[1])
            elif row.startswith("end ") and scopes and scopes[-1] == row.split()[1]:
                scopes.pop()
            elif row.startswith("#print axioms "):
                names.append(".".join([*scopes, row.split()[2]]))
        if printed[-len(names):] != names:
            raise ValueError(f"Unexpected declaration names in {module}")
        if not targets:
            raise ValueError(f"Missing declarations for {module}")
        new += len(targets)
    expect(f"COMPILED {path.name}")

expect("PASS YM-R143")
if next(lines, None) is not None:
    raise ValueError("Unexpected trailing output")
source = (evidence / "YM-R134S/lean-audit.txt").read_text().splitlines()
prefix = source[: source.index("COMPILED RawWilson.lean") + 1]
if body[: len(prefix)] != prefix:
    raise ValueError("The first 43 modules differ from the R134S transcript")
if len(seen) != 52 or new != 44:
    raise ValueError("Incomplete R143 transcript")
for decl in (
    "aligned_bound",
    "Charges.average",
    "independent_overlap",
    "integrated_overlap",
    "total_bound",
    "strip_bound",
    "Fold.chain_nn",
    "Wilson.raw_as_integrals",
    "Wilson.Model.lower",
    "Wilson.excludes_raw",
    "Wilson.excludes_fast",
):
    if "YMR143." + decl not in printed:
        raise ValueError(f"Missing YMR143.{decl}")
print(f"PASS {len(seen)} source hashes, {len(printed)} axiom reports, {new} in R143")
print(f"{sha256(log.read_bytes()).hexdigest()}  {log.name}")
