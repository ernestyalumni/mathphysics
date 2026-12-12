"""Check the R134S evidence and stage its finite-source dependencies.

Supply the October pin and a new directory outside the checkout.
"""
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from sys import argv


def stage(pin, out):
    earlier = Path(__file__).resolve().parent.parent / "YM-R134S"
    manifest = (earlier / "SHA256SUMS").read_bytes()
    if sha256(manifest).hexdigest() != (
        "02ac58fb6506412d3473db67dfbb20943d841275e527706e53caca78d1619549"
    ):
        raise ValueError("R134S manifest mismatch")
    for line in manifest.decode().splitlines():
        expected, name = line.split("  ", 1)
        if sha256((earlier / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"R134S input mismatch: {name}")
    run_path(str(earlier / "stage.py"))["main"](pin, out)


if __name__ == "__main__":
    stage(Path(argv[1]), Path(argv[2]))
