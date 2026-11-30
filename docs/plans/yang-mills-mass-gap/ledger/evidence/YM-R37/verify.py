"""Replay the fresh rectangular-link integral and the original normalized cube."""
from pathlib import Path
from runpy import run_path

if __name__ == "__main__":
    checker = Path(__file__).resolve().parents[1] / "YM-R30" / "verify.py"
    modules = [("YM-R35", "DriveTrace"), ("YM-R37", "Rectangular")]
    run_path(str(checker))["main"](modules, __doc__)
