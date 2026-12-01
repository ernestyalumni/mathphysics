"""Check both seam contractions, label observables, and the saved exact controls."""
from pathlib import Path
from runpy import run_path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    replay = subprocess.check_output([sys.executable, str(HERE / "controls.py")], text=True)
    if replay != (HERE / "controls.tsv").read_text():
        raise ValueError("seam controls differ")
    run_path(str(HERE.parent / "YM-R30" / "verify.py"))["main"]([("YM-R58", "SeamObserver")], __doc__)
