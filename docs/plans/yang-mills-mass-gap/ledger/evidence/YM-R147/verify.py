"""Check source ordering, hashes, axiom names, completion and shared replay.

Use the evidence root, the staged dependencies and the full log. An optional
fourth argument is the preceding audit record. No Lean invocation here.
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


def verify(evidence, staged, log, previous=None):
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
    require(len(seen) == 72 and count == 212, "report counts")
    if previous:
        before = previous.read_bytes()
        require(sha256(before).hexdigest() ==
                "6ce468aeffd51b92df62e81fdd780879b1f7180dabd1542a5cbd61c9ba2ed041", "base")
        require(list(common(before.decode().splitlines())) == lines[:1 + 2*65 + 194], "base mismatch")
        print("PASS 65 shared source digests and 194 shared reports")
    print("PASS", len(seen), "sources,", count, "reports,", sha256(text).hexdigest())


if __name__ == "__main__":
    if len(argv) not in [4, 5]:
        raise SystemExit("Usage: verify.py EVIDENCE STAGED LOG [PREVIOUS]")
    verify(*map(Path, argv[1:]))
