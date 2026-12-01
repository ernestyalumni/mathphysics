"""Check the three-winding coarse purity and its seven-shift linear witness."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    run_path(str(HERE.parent / "YM-R61" / "reduce.py"))["checks"]()
    run_path(str(HERE.parent / "YM-R30" / "verify.py"))["main"](
        [("YM-R49", "Coarse"), ("YM-R61", "CenterTable"), ("YM-R62", "SevenShifts")], __doc__)
