"""Replay coarse-graining, the center difference law, and matrix and Walsh controls."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    run_path(str(HERE / "reduce.py"))["checks"]()
    run_path(str(HERE.parent / "YM-R30" / "verify.py"))["main"](
        [("YM-R49", "Coarse"), ("YM-R61", "CenterTable")], __doc__)
