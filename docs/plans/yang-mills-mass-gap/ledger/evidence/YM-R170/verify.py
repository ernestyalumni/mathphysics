"""Audit the complete transcript against the R168 and R157 baselines and pinned additions.

Supply the combined evidence tree, the fresh stage and the transcript, in that order.
This verifier inspects data only. Run the compiler separately in the pinned image.
"""
import re
from hashlib import sha256
from pathlib import Path
from sys import argv

PRESSURE = "6fbd24ea6f65c31a3eb353fb17103277adc49494ae56f9c244437968d222f8f9"
SIGNED = "692200f1ee59a0c3b57a1b4c4880c307a093c0f5d8b2452acf023d226af5c847"
EXTRA = {
    "OnlyCubes": "40c980cd2fb684206d8b1fb881c7089f2ec35f840a69f5299a0598a8501fdc7a",
    "AllRectangles": "23e34f16ac28fbb4c61bda4485bbfc850180a883b8ec3e8e64d8b240d94aba03",
    "CubeAction": "de042663f3c4046305e10b74f436cc504930654cc1482b1e9edfc529b3ee7ace",
    "Eventually": "39e427df89acc0d3e4f74dadfe24cb112c04ea7c11a1df94ef4a087488afd595",
}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def verify(evidence, stage, log):
    driver = Path(__file__).with_name("check.sh").read_text(encoding="utf-8")
    groups = driver.split("for group in ", 1)[1].split("\ndo\n", 1)[0].replace("\\", " ").split()
    require(len(groups) == 46 and groups[42:] == ["YM-R170/" + n for n in EXTRA], "order")
    data = log.read_bytes()
    raw = data.splitlines(keepends=True)
    require(len(raw) == 272, "length")
    # Index ranges count the compiler banner exactly once.
    base_p = b"".join(raw[:198]) + b"PASS 37 files\n"
    base_s = b"".join(raw[:130] + raw[198:235]) + b"PASS 34 files\n"
    require(sha256(base_p).hexdigest() == PRESSURE, "R168 replay")
    require(sha256(base_s).hexdigest() == SIGNED, "R157 replay")
    print("PASS shared 29, pressure 37/123, signed 34/98")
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
        if idx >= 42:
            require(digest == EXTRA[path.stem] and names, "addition " + path.stem)
        for name in names:
            line = next(stream)
            if idx >= 42:
                expected = f"'YMR170.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]\n"
                require(line == expected.encode(), name)
            else:
                require(b"depends on axioms:" in line or b"does not depend on any axioms" in line,
                        "base coverage")
            count += 1
        require(next(stream) == f"CHECKED {path.stem}\n".encode(), path.name)
        if idx in (28, 36, 41):
            require(count == {28: 71, 36: 123, 41: 150}[idx], "baseline count")
    require(count == 178 and list(stream) == [b"PASS 46 files\n"], "counts or EOF")
    print("PASS", len(seen), "sources,", count, "reports,", sha256(data).hexdigest())


if __name__ == "__main__":
    verify(*map(Path, argv[1:]))
