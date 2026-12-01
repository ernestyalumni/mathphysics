"""Replay the limiting partition and stabilizer declarations in the offline pinned toolchain."""
from pathlib import Path
from runpy import run_path

if __name__ == "__main__":
    checker=Path(__file__).resolve().parents[1] / "YM-R30" / "verify.py"
    run_path(str(checker))["main"]([("YM-R49","Coarse"),("YM-R50","FlatLimit")], __doc__)
