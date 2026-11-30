"""Check the ordered regulator and quadrature limits of the reflected Wilson source moment."""
from pathlib import Path
from runpy import run_path

if __name__ == "__main__":
    checker = Path(__file__).resolve().parents[1] / "YM-R30" / "verify.py"
    modules = [("YM-R31", name) for name in
               ["WilsonSlabs", "WilsonGluing", "PinnedBanks", "GridShift", "PinnedShift", "MeshSource"]]
    modules += [("YM-R33", name) for name in ["FixedWidth", "Compound", "CompoundLimit"]]
    modules += [("YM-R35", name) for name in ["SourceBrick", "DriveTrace", "WordTour", "BrickTrace", "FourTrace"]]
    modules.append(("YM-R38", "Nested"))
    run_path(str(checker))["main"](modules, __doc__)
