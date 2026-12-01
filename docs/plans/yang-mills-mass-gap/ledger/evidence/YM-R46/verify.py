"""Audit original Wilson first, pair and four-source observations in one chosen transfer basis."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MODULES = (
    [("YM-R31", name) for name in ("WilsonSlabs", "WilsonGluing", "PinnedBanks", "GridShift", "PinnedShift", "MeshSource")]
    + [("YM-R33", name) for name in ("FixedWidth", "Compound", "CompoundLimit")]
    + [("YM-R35", name) for name in ("SourceBrick", "DriveTrace", "WordTour", "BrickTrace", "FourTrace")]
    + [("YM-R37", "Rectangular"), ("YM-R38", "Nested"), ("YM-R39", "ScalarMoments")]
    + [("YM-R43", "FiniteMargin"), ("YM-R43", "WilsonMargin")]
    + [("YM-R45", "Coherent"), ("YM-R45", "Limit")]
    + [("YM-R46", "Common"), ("YM-R46", "NativeError")]
)

if __name__ == "__main__":
    run_path(str(HERE.parent / "YM-R42" / "verify.py"))["main"](MODULES, __doc__)
