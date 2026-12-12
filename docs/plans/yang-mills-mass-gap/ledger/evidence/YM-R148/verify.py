"""Check source ordering, hashes, axiom names, completion and shared replay.

Use the evidence root, the staged dependencies and the full log. Also provide
the preceding main and bounded-source replay records. No Lean invocation here.
"""
import re
from hashlib import sha256
from pathlib import Path
from sys import argv


def require(condition, why):
    if not condition:
        raise ValueError(why)


def common(lines):
    for line in lines:
        if line.startswith("COMPILED "):
            yield "CHECKED " + line.split()[1].removesuffix(".lean")
        elif not line.startswith("PASS "):
            yield line


def verify(evidence, staged, log, previous, bounded):
    driver = (Path(__file__).parent / "check.sh").read_text(encoding="utf-8")
    names = driver.split("for group in ", 1)[1].split("\ndo\n", 1)[0].replace("\\", " ").split()
    text = log.read_bytes()
    lines = text.decode().splitlines()
    require(lines[0] == "Lean (version 4.35.0, x86_64-unknown-linux-gnu, "
            "commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)", "version")
    seen = set()
    count = 0
    stream = iter(lines[1:])
    for group in names:
        root = evidence if "/" in group else staged
        p = root / (group + ".lean")
        raw = p.read_bytes()
        require(p.name not in seen, "repeated module")
        seen.add(p.name)
        require(next(stream) == f"{sha256(raw).hexdigest()}  {p.name}", p.name)
        decls = re.findall(r"^#print axioms (\S+)$", raw.decode(), re.MULTILINE)
        if "/" in group:
            require(decls, "empty coverage in " + group)
        for decl in decls:
            row = next(stream)
            match = re.fullmatch(r"'([^']+)' (?:depends on axioms: \[([^\]]+)\]"
                                 r"|does not depend on any axioms)", row)
            require(match, row)
            name, axioms = match.groups()
            require(name == decl or name.endswith("." + decl), row)
            if axioms:
                require(set(axioms.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, row)
            count += 1
        require(next(stream) == "CHECKED " + p.stem, p.name)
    require(list(stream) == [f"PASS {len(seen)} files"], "trailing log")
    require(len(seen) == 85 and count == 265, "report counts")
    if previous:
        before = previous.read_bytes()
        require(sha256(before).hexdigest() ==
                "ea30a2faec53f8286c1a018d1e7d2231b6aec5b5f577224fa079bdab6376fe0a", "base")
        require(list(common(before.decode().splitlines())) == lines[:1 + 2*72 + 212], "base mismatch")
        print("PASS 72 shared source digests and 212 shared reports")
    other = bounded.read_bytes()
    require(sha256(other).hexdigest() ==
            "ff06937d4e6a27a9431b7a099d0a79b99a993de7680ab4629f9f7b99009ad05e",
            "bounded-source replay digest")
    ref = list(common(other.decode().splitlines()))
    onset = 1 + 2*72 + 212
    for item in ("EntryBounds", "TourBounds", "SpatialInsertions"):
        end = ref.index("CHECKED " + item)
        start = next(j for j, row in enumerate(ref) if row.endswith("  " + item + ".lean"))
        block = ref[start:end+1]
        require(lines[onset:onset+len(block)] == block, "mismatch " + item)
        onset += len(block)
    require(onset == 1 + 2*75 + 227, "bounded-source report count")
    print("PASS 3 bounded-source digests and 15 reports")
    print("PASS", len(seen), "sources,", count, "reports,", sha256(text).hexdigest())


if __name__ == "__main__":
    if len(argv) != 6:
        raise SystemExit("Usage: verify.py EVIDENCE STAGED LOG R147_LOG R134B_LOG")
    verify(*map(Path, argv[1:]))
