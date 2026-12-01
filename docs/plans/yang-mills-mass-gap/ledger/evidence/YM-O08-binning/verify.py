"""Audit the finite rectangular Wilson strip identities and Borel bin inequality."""
from pathlib import Path
from runpy import run_path

EVIDENCE = Path(__file__).resolve().parent.parent
MODULES = [
    ("YM-R35", "DriveTrace"),
    ("YM-R37", "Rectangular"),
    ("YM-R65", "IntegralCell"),
    ("YM-R65", "CompactBins"),
    ("YM-R65", "MeasuredBins"),
    ("YM-O08-binning", "SlabLayout"),
    ("YM-O08-binning", "RectangularSlabs"),
    ("YM-O08-binning", "OppositeSlices"),
    ("YM-O08-binning", "WilsonBins"),
]

if __name__ == "__main__":
    run_path(str(EVIDENCE / "YM-R30" / "verify.py"))["main"](MODULES, __doc__)
