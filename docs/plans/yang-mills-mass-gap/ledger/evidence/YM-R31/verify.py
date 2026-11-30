"""Recheck the original Wilson action, conditional Haar integrals and the pinned bank tests."""
from pathlib import Path
from runpy import run_path

if __name__=="__main__":
    checker=Path(__file__).resolve().parents[1]/"YM-R30"/"verify.py"
    modules=[("YM-R31",name) for name in ("WilsonSlabs","WilsonGluing","PinnedBanks","GridShift","PinnedShift","MeshSource")]
    run_path(str(checker))["main"](modules,__doc__)
