"""Audit the complete transcript against the R134Lr baseline and pinned additions.

Supply the combined evidence tree, the fresh stage and the transcript, in that order.
This verifier inspects data only. Run the compiler separately in the pinned image.
"""
import re
from hashlib import sha256
from pathlib import Path
from sys import argv

BASE = "400184356f5612d77501abe872f03dd234296a724ca846aa7a73b2d85ba346c3"
EXTRA = {
    "ConvexAxis": "969f03202266aebb7ee1ae65b71c67b0ab10380ec6a78a560f076433a7644a7f",
    "Spatial": "bf52b8dc9076772de4f380a43c8b55c02e980dac8a98ac0de613bdc90fa5a2c6",
    "Density": "1a0768b6df78251a357da870724e5ff4242a214f9d3dfda37490c9b871ed992f",
}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def verify(evidence, stage, log):
    driver = Path(__file__).with_name("check.sh").read_text(encoding="utf-8")
    groups = driver.split("for group in ", 1)[1].split("\ndo\n", 1)[0].replace("\\", " ").split()
    require(len(groups) == 32 and groups[29:] == ["YM-R165/" + n for n in EXTRA], "order")
    data = log.read_bytes()
    raw = data.splitlines(keepends=True)
    end = 1 + 2 * 29 + 71
    baseline = b"".join(raw[:end]) + b"PASS 29 files\n"
    require(sha256(baseline).hexdigest() == BASE, "R134Lr replay")
    print("PASS shared 29 sources and 71 reports")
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
        if idx >= 29:
            require(digest == EXTRA[path.stem] and names, "addition " + path.stem)
        for name in names:
            line = next(stream)
            if idx >= 29:
                expected = f"'YMR165.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]\n"
                require(line == expected.encode(), name)
            else:
                require(b"depends on axioms:" in line or b"does not depend on any axioms" in line,
                        "base coverage")
            count += 1
        require(next(stream) == f"CHECKED {path.stem}\n".encode(), path.name)
        if idx == 28:
            require(count == 71, "base count")
    require(count == 85 and list(stream) == [b"PASS 32 files\n"], "counts or EOF")
    print("PASS", len(seen), "sources,", count, "reports,", sha256(data).hexdigest())


if __name__ == "__main__":
    verify(*map(Path, argv[1:]))
