"""Write the YM-R74m torus transfer components and partition polynomials to a text file.

This is glue only: it imports ledger/evidence/YM-R74m/torus.py unchanged and prints its data,
so that the independent Rust program ym_r74mr_centering_review can compare them exactly.
Usage, from the plan directory:
    python3 -B ledger/evidence/YM-R74mr/dump_r74m_torus.py OUTPUT_FILE
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "YM-R74m"))
import torus  # noqa: E402

components, scale = torus.weights()
with open(sys.argv[1], "w") as out:
    print("scale", scale, file=out)
    for k in range(5):
        for i in range(32):
            for j in range(32):
                print("C", k, i, j, *components[k][i][j], file=out)
    for name, alpha, ad in [("single", (1, 0), 1), ("rms", (9, 0), 13), ("full", (0, 9), 97)]:
        for geometry, (polys, den) in zip(("short", "double"), torus.mass(components, alpha, ad, scale)):
            print("P", name, geometry, den, file=out)
            print("R", *polys[0], file=out)
            print("S", *polys[1], file=out)
