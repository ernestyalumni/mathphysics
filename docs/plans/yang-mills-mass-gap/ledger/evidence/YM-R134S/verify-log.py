"""Compare the complete R134S replay transcript with its exact input sources.

This is a consistency check. Kernel verification is performed by check.sh.
Run with the evidence directory, the staged source directory, and a log.
"""
import re
from hashlib import sha256
from pathlib import Path
from sys import argv

evidence, staged, log = map(Path, argv[1:])
check = (evidence / "YM-R134S/check.sh").read_text()
block = check.split("for source in \\\n", 1)[1].split("\ndo\n", 1)[0]
modules = [line.strip().removesuffix(" \\") for line in block.splitlines()]
allowed = {"propext", "Classical.choice", "Quot.sound"}
expected_header = (
    "Lean (version 4.35.0, x86_64-unknown-linux-gnu, "
    "commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)"
)
lines = iter(log.read_text().splitlines())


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
        printed.append(axioms(next(lines, ""), target))
    if module.startswith("YM-R134S/"):
        if not targets:
            raise ValueError(f"Missing declarations for {module}")
        new += len(targets)
    expect(f"COMPILED {path.name}")

expect("PASS YM-R134S")
if next(lines, None) is not None:
    raise ValueError("Unexpected trailing output")
if "YMR134S.finite_support_wilson_heat" not in printed:
    raise ValueError("The finite-support theorem is absent")
print(f"PASS {len(seen)} source hashes, {len(printed)} axiom reports, {new} in R134S")
print(f"{sha256(log.read_bytes()).hexdigest()}  {log.name}")
