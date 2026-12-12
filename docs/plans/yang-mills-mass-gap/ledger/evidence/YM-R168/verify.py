"""Audit the complete transcript against the R165 baseline and pinned additions.

Supply the combined evidence tree, the fresh stage and the transcript, in that order.
This verifier inspects data only. Run the compiler separately in the pinned image.
"""
import re
from hashlib import sha256
from pathlib import Path
from sys import argv

BASE = "711fa8d91f4ab2b231568861c4132b4d0f089050688a8e75f1882d9d1289adb3"
EXTRA = {
    "OneAxis": "dbed1c180bea79916828d32ba8bc76d29169c9fba45cb53821e779dacb9a2abd",
    "Pressure": "497a690309d498cb038c4d5b221c73b3f17d7073b75b8c181d7ef9787fd814b4",
    "LimitBoxes": "2211d6502cf409410c7c617a9e21d501217910a733639c030d345c9469d36762",
    "NativePressure": "c889e0d8a014841ddd70bebc0b691b6edf25e0fa957c54cb2b98c9e9fb94b50b",
    "Uniform": "69ab3e9f46e49c859183ab6213889cb3352c18895457d6fd5dd779c024f9f2f3",
}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def verify(evidence, stage, log):
    driver = Path(__file__).with_name("check.sh").read_text(encoding="utf-8")
    groups = driver.split("for group in ", 1)[1].split("\ndo\n", 1)[0].replace("\\", " ").split()
    require(len(groups) == 37 and groups[32:] == ["YM-R168/" + n for n in EXTRA], "order")
    data = log.read_bytes()
    raw = data.splitlines(keepends=True)
    end = 1 + 2 * 32 + 85
    baseline = b"".join(raw[:end]) + b"PASS 32 files\n"
    require(sha256(baseline).hexdigest() == BASE, "R165 replay")
    print("PASS shared 32 sources and 85 reports")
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
        if idx >= 32:
            require(digest == EXTRA[path.stem] and names, "addition " + path.stem)
        for name in names:
            line = next(stream)
            if idx >= 32:
                expected = f"'YMR168.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]\n"
                require(line == expected.encode(), name)
            else:
                require(b"depends on axioms:" in line or b"does not depend on any axioms" in line,
                        "base coverage")
            count += 1
        require(next(stream) == f"CHECKED {path.stem}\n".encode(), path.name)
        if idx == 31:
            require(count == 85, "base count")
    require(count == 123 and list(stream) == [b"PASS 37 files\n"], "counts or EOF")
    print("PASS", len(seen), "sources,", count, "reports,", sha256(data).hexdigest())


if __name__ == "__main__":
    verify(*map(Path, argv[1:]))
