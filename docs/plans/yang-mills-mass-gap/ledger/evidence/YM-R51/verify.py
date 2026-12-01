"""Replay the noncommutative rectangle estimate and quantitative seed obstruction in the offline pinned toolchain."""
from pathlib import Path
from runpy import run_path

if __name__ == "__main__":
    checker=Path(__file__).resolve().parents[1] / "YM-R30" / "verify.py"
    run_path(str(checker))["main"]([("YM-R51","Stokes"),("YM-R51","Growth")], __doc__)
