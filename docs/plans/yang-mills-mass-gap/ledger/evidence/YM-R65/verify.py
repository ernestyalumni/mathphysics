"""Check the continuous four-point bound and its finite Borel partition form."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    run_path(str(HERE.parent / "YM-R30" / "verify.py"))["main"](
        [("YM-R65", name) for name in ("IntegralCell", "CompactBins", "MeasuredBins")], __doc__)
