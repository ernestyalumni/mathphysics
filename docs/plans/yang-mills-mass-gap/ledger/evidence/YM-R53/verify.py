"""Replay the positive spectral and original Wilson open-boundary certificates."""
from pathlib import Path
from runpy import run_path

if __name__ == "__main__":
    peers = Path(__file__).resolve().parents[1]
    modules = [("YM-R35","DriveTrace"),("YM-R37","Rectangular"),("YM-R43","FiniteMargin")]
    modules.extend(("YM-R53", name) for name in ("OpenMoments","PowerFilter","OpenWilson"))
    run_path(str(peers / "YM-R42" / "verify.py"))["main"](modules, __doc__)
