"""Verify the original Wilson half-period implication on the actual sampled positive kernel."""
from pathlib import Path
from runpy import run_path

if __name__=="__main__":
    root=Path(__file__).resolve().parents[1]
    extra=[("YM-R35","DriveTrace"),("YM-R37","Rectangular"),
           ("YM-R43","FiniteMargin"),("YM-R43","WilsonMargin")]
    run_path(str(root/"YM-R42"/"verify.py"))["main"](extra,__doc__)
