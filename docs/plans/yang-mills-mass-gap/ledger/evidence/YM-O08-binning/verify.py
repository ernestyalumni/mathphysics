"""Audit the finite rectangular Wilson strip identities and Borel bin inequality."""
from pathlib import Path
from runpy import run_path

EVIDENCE = Path(__file__).resolve().parent.parent
MODULES = [
    ("YM-R35", "DriveTrace"),
    ("YM-R37", "Rectangular"),
    ("YM-R43", "FiniteMargin"),
    ("YM-R54", "GraphHeat"),
    ("YM-R54", "GraphTorus"),
    ("YM-R54", "GraphTrace"),
    ("YM-R54", "GraphCollision"),
    ("YM-R55", "AxisCut"),
    ("YM-R55", "AxisEnergy"),
    ("YM-R55", "AxisOriginal"),
    ("YM-R65", "IntegralCell"),
    ("YM-R65", "CompactBins"),
    ("YM-R65", "MeasuredBins"),
    ("YM-O08-binning", "SlabLayout"),
    ("YM-O08-binning", "RectangularSlabs"),
    ("YM-O08-binning", "OppositeSlices"),
    ("YM-O08-binning", "WilsonBins"),
    ("YM-O08-binning", "FullLinkSlices"),
    ("YM-O08-binning", "WindingBins"),
]

if __name__ == "__main__":
    run_path(str(EVIDENCE / "YM-R42" / "verify.py"))["main"](MODULES, __doc__)
