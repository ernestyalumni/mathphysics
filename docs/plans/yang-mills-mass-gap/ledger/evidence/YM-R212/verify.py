"""Check a fresh YM-R212 transcript against the five fixed source files.

Pass the evidence directory and the log file. No compiler is invoked here.
"""
from hashlib import sha256
from pathlib import Path
import re
import sys

EXPECTED = {
    "TiltLevels": "8fa31ffc5a84bfb503d6a04e1f1df9f94a1a1cfee051845c670783ea4708f225",
    "JointCost": "913401a710ebc7ae68ee51e0a294bfbf8af263880ec6acd80290a923d6f9addf",
    "JointSum": "3e2578bc52853784e0da8f8256b27305119590d4d894bd266f672ab144192e46",
    "ThinStrip": "5f92168b6dcaa08a214715fdef109b1e57b9dfc4669d5613155a2b62fc8cd254",
    "ScreenBudget": "5d11f733359add935ca287e69237ba630988933b2af237f218f6b7b6aeb8505e",
}
BANNER = ("Lean (version 4.35.0, x86_64-unknown-linux-gnu, commit "
          "eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)")


def verify(root, log):
    wanted = [BANNER]
    entries = set()
    for name, expected in EXPECTED.items():
        source = (root / (name + ".lean")).read_bytes()
        if sha256(source).hexdigest() != expected:
            raise ValueError("source " + name)
        wanted.append(f"{expected}  {name}.lean")
        targets = re.findall(r"^theorem (\S+)", source.decode(), re.MULTILINE)
        reports = re.findall(r"^#print axioms (\S+)$", source.decode(), re.MULTILINE)
        if not targets or targets != reports:
            raise ValueError("coverage " + name)
        for target in targets:
            if target in entries:
                raise ValueError("duplicate " + target)
            entries.add(target)
            wanted.append(f"'YMR212.{target}' depends on axioms: "
                          "[propext, Classical.choice, Quot.sound]")
        wanted.append("CHECKED " + name)
    if len(EXPECTED) != 5 or len(entries) != 44:
        raise ValueError("counts")
    wanted.append("PASS 5 files 44 reports")
    data = log.read_bytes()
    if data != ("\n".join(wanted) + "\n").encode("utf-8"):
        raise ValueError("transcript")
    print("PASS 5 sources, 44 reports,", sha256(data).hexdigest())


if __name__ == "__main__":
    verify(*map(Path, sys.argv[1:]))
