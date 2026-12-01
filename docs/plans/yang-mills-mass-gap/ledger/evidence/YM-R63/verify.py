"""Replay the three-bit Walsh identities and the rational resolvent bound."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    run_path(str(HERE.parent / "YM-R30" / "verify.py"))["main"](
        [("YM-R63", "Walsh"), ("YM-R63", "Resolvent")], __doc__)
