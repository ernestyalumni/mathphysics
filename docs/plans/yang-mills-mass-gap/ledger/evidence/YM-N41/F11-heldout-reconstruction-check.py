#!/usr/bin/env python3
"""Standalone exact E2d held-out reconstruction gate, no chart sign work."""
import argparse
import importlib.util
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--fourier", required=True, type=Path)
    parser.add_argument("--fourier-sha256", required=True)
    parser.add_argument("--conversion", required=True, type=Path)
    parser.add_argument("--heldout-moments", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    path = Path(__file__).with_name("F11-cap2-simplex-cover.py")
    spec = importlib.util.spec_from_file_location("f11_driver", path)
    driver = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(driver)
    args.output_dir.mkdir(exist_ok=False)
    coefficients,scale = driver.read_invariant(args.fourier,args.conversion,
                                               args.fourier_sha256,args.output_dir/"invariant.csv")
    driver.heldout_check(coefficients,scale,args.heldout_moments,args.output_dir/"heldout.json")


if __name__ == "__main__":
    main()
