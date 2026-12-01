"""Check coherent source sums, centering, and scalar limits in the pinned Wilson toolchain."""
from pathlib import Path
from runpy import run_path

if __name__ == "__main__":
    checker = Path(__file__).resolve().parents[1] / "YM-R42" / "verify.py"
    modules = [("YM-R45", "Coherent"), ("YM-R45", "Limit")]
    run_path(str(checker))["main"](modules, __doc__)
