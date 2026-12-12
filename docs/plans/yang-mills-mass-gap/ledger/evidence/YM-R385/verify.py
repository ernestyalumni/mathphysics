"""Audit the complete transcript against the R168 baseline and pinned additions.

Supply the combined evidence tree, the fresh stage and the transcript, in that order.
This verifier inspects data only. Run the compiler separately in the pinned image.
"""
import re
from hashlib import sha256
from pathlib import Path
from sys import argv

BASE = "6fbd24ea6f65c31a3eb353fb17103277adc49494ae56f9c244437968d222f8f9"
EXTRA = {
    "RateAxis": "d89e75c37f25c50ee8f9edf687f54d0033d288c1a898bc9c4ef49a034ccd79ae",
    "Propagate": "206458ed4f626c418768fbf07032840122afb60e5121ce3083bda5a67c354fa4",
    "TraceLimit": "711cc584b9f45633179850cdbd3a3284203849d803fe3512a1c4de779b4d5fbd",
    "WilsonStretch": "cb8e9e85a19eee4e11737653c5967c1fbe9dc6d3e285134e621dcd7f4126b66f"
}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def verify(evidence, stage, log):
    driver = Path(__file__).with_name("check.sh").read_text(encoding="utf-8")
    groups = driver.split("for group in ", 1)[1].split("\ndo\n", 1)[0].replace("\\", " ").split()
    require(len(groups) == 41 and groups[37:] == ["YM-R385/" + n for n in EXTRA], "order")
    data = log.read_bytes()
    raw = data.splitlines(keepends=True)
    end = 1 + 2 * 37 + 123
    baseline = b"".join(raw[:end]) + b"PASS 37 files\n"
    require(sha256(baseline).hexdigest() == BASE, "R168 replay")
    print("PASS shared 37 sources and 123 reports")
    stream = iter(raw[1:])
    seen = set()
    count = 0
    for idx, group in enumerate(groups):
        path = (evidence if "/" in group else stage) / (group + ".lean")
        source = path.read_bytes()
        digest = sha256(source).hexdigest()
        require(path.stem not in seen, "duplicate")
        seen.add(path.stem)
        require(next(stream) == f"{digest}  {path.name}\n".encode(), path.name)
        names = re.findall(r"^#print axioms (\S+)$", source.decode(), re.MULTILINE)
        if idx >= 37:
            require(digest == EXTRA[path.stem] and names, "addition " + path.stem)
        for name in names:
            line = next(stream)
            if idx >= 37:
                expected = f"'YMR385.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]\n"
                require(line == expected.encode(), name)
            else:
                require(b"depends on axioms:" in line or b"does not depend on any axioms" in line,
                        "base coverage")
            count += 1
        require(next(stream) == f"CHECKED {path.stem}\n".encode(), path.name)
        if idx == 36:
            require(count == 123, "base count")
    require(count == 148 and list(stream) == [b"PASS 41 files\n"], "counts or EOF")
    print("PASS", len(seen), "sources,", count, "reports,", sha256(data).hexdigest())


if __name__ == "__main__":
    verify(*map(Path, argv[1:]))
