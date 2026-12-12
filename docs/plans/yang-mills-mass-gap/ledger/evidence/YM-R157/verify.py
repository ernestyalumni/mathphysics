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
    "Price": "98f90c8c9c4b148afe12b5f1eb7a9cce5e0d11357923e9e0a72dcf7f18e8bc10",
    "Signed": "194ae9ddb1b710a2162b4281ca815af46d306cccd075fefe2314f5c3d27ba493",
    "Cross": "94341372d1964bcb6a26560a5c4447d3a4b1b86463cc6b0fa2a85f8edd457719",
    "Dyadic": "c71ed6d59e7f31cbe5e3b6f65d90c7462575709e1c8210abf07032f81fe754d0",
    "RawRate": "c845d258fcdbbafeca248f3c849d72441a5d7bc056ba487fe4441f6a050a4eb5",
}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def verify(evidence, stage, log):
    driver = Path(__file__).with_name("check.sh").read_text(encoding="utf-8")
    groups = driver.split("for group in ", 1)[1].split("\ndo\n", 1)[0].replace("\\", " ").split()
    require(len(groups) == 34 and groups[29:] == ["YM-R157/" + n for n in EXTRA], "order")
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
                expected = f"'YMR157.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]\n"
                require(line == expected.encode(), name)
            else:
                require(b"depends on axioms:" in line or b"does not depend on any axioms" in line,
                        "base coverage")
            count += 1
        require(next(stream) == f"CHECKED {path.stem}\n".encode(), path.name)
        if idx == 28:
            require(count == 71, "base count")
    require(count == 98 and list(stream) == [b"PASS 34 files\n"], "counts or EOF")
    print("PASS", len(seen), "sources,", count, "reports,", sha256(data).hexdigest())


if __name__ == "__main__":
    verify(*map(Path, argv[1:]))
