"""Replay the common Wilson partition, four axis cuts, and original-regulator identities."""
from pathlib import Path
from runpy import run_path

if __name__ == "__main__":
    peers = Path(__file__).resolve().parents[1]
    modules = [("YM-R35", "DriveTrace"), ("YM-R37", "Rectangular"), ("YM-R43", "FiniteMargin")]
    modules.extend(("YM-R54", name) for name in ("GraphHeat", "GraphTorus", "GraphTrace", "GraphCollision"))
    modules.extend(("YM-R55", name) for name in ("AxisCut", "AxisEnergy", "AxisOriginal"))
    run_path(str(peers / "YM-R42" / "verify.py"))["main"](modules, __doc__)
