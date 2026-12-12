"""Check a fresh YM-R195 transcript against the five fixed source files.

Pass the evidence directory and the log file. No compiler is invoked here.
"""
from hashlib import sha256
from pathlib import Path
import re
import sys

EXPECTED = {
    "CubeColor": "29ca04e71ddb98815793855cc96dd4d0e2c565c47cb354c6ec4325e22b3d536d",
    "SphereTensors": "983f23171f7504d317c471f4c910a9f5b82007328b31426ffe24fe35bc9abede",
    "RouteAlgebra": "715e056071df0cb1685f7e676543514ea129d82331157a31accfe8cd5c158312",
    "Marginal": "0164c16988450bf162a4041280e7d7e06411becf997d1c344a6c09b609cfaed6",
    "StripWidth": "13e2b682b035a6b842dac194bf255e6f8113bc8f90ff0bbde3cd0992d0d5c5c9",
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
            wanted.append(f"'YMR195.{target}' depends on axioms: "
                          "[propext, Classical.choice, Quot.sound]")
        wanted.append("CHECKED " + name)
    if len(EXPECTED) != 5 or len(entries) != 48:
        raise ValueError("counts")
    wanted.append("PASS 5 files 48 reports")
    data = log.read_bytes()
    if data != ("\n".join(wanted) + "\n").encode("utf-8"):
        raise ValueError("transcript")
    print("PASS 5 sources, 48 reports,", sha256(data).hexdigest())


if __name__ == "__main__":
    verify(*map(Path, sys.argv[1:]))
