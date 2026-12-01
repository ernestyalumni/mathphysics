"""Replay positive Wilson transfers and their collision inequality on unequal tori."""
from pathlib import Path
from runpy import run_path

if __name__ == "__main__":
    peers = Path(__file__).resolve().parents[1]
    modules = [("YM-R43", "FiniteMargin")]
    modules.extend(("YM-R54", name) for name in ("GraphHeat", "GraphTorus", "GraphTrace", "GraphCollision"))
    run_path(str(peers / "YM-R42" / "verify.py"))["main"](modules, __doc__)
