"""Replay the Haar-centered positive-coupling seed at the original Wilson regulator."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    peers = HERE.parent
    if (peers / "YM-R56" / "BoxRules.lean").read_text() != run_path(str(peers / "YM-R56" / "box_rules.py"))["source"]():
        raise ValueError("F03 companion differs from the original declarations")
    modules = list(run_path(str(peers / "YM-R46" / "verify.py"))["MODULES"])
    modules.extend(run_path(str(peers / "YM-R30" / "verify.py"))["MODULES"])
    modules.extend([("YM-R39", "Joined"), ("YM-R44", "AnyControl"), ("YM-R44", "Simultaneous")])
    modules.extend(("YM-R48", name) for name in ("Rows", "SelectedRows", "RectangleBand"))
    modules.extend(("YM-R54", name) for name in ("GraphHeat", "GraphTorus", "GraphTrace", "GraphCollision"))
    modules.extend(("YM-R55", name) for name in ("AxisCut", "AxisEnergy", "AxisOriginal"))
    modules.extend(("YM-R56", name) for name in ("BoxRules", "WilsonRecursion", "WilsonDyadic", "WilsonSeedBand"))
    modules.extend(("YM-R53", name) for name in ("OpenMoments", "PowerFilter", "OpenWilson"))
    modules.extend(("YM-R57", name) for name in ("IsotropicBox", "SingleOpen", "OpenBand"))
    modules.extend(("YM-R59", name) for name in ("BoxBounds", "StrongSeed"))
    modules.extend(("YM-R60", name) for name in ("CenteredPrice", "CenteredBox", "CenteredSeed"))
    run_path(str(peers / "YM-R42" / "verify.py"))["main"](modules, __doc__)
