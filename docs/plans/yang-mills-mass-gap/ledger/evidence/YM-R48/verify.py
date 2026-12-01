"""Verify the conditional rectangle-to-band theorem on the pinned original Wilson project."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent

if __name__ == "__main__":
    peers = HERE.parent
    modules = list(run_path(str(peers / "YM-R46" / "verify.py"))["MODULES"])
    modules.extend(run_path(str(peers / "YM-R30" / "verify.py"))["MODULES"])
    modules.extend([("YM-R39", "Joined"), ("YM-R44", "AnyControl"), ("YM-R44", "Simultaneous")])
    modules.extend(("YM-R48", name) for name in ("Rows", "SelectedRows", "RectangleBand"))
    run_path(str(peers / "YM-R42" / "verify.py"))["main"](modules, __doc__)
