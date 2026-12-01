"""Report the preregistered midpoint comparison using independent chain means."""
from math import sqrt
from pathlib import Path
from runpy import run_path
from statistics import mean, stdev
import argparse

HERE = Path(__file__).resolve().parent
counts = run_path(str(HERE.parent / "YM-R61" / "reduce.py"))["counts"]
older = run_path(str(HERE.parent / "YM-R62" / "reduce.py"))["THRESHOLD"]

def report(folder):
    files = [folder / f"c0-r{i}.tsv" for i in range(12)]
    if not all(p.is_file() for p in files):
        print(f"{sum(p.is_file() for p in files)}/12 completed. Primary verdict withheld.")
        return
    estimates = []
    for path in files:
        row = counts(path, 4)
        estimates.append([sum((-x if mask & (1<<i) else x) for mask,x in enumerate(row))/sum(row)
                          for i in range(3)])
    values = list(map(mean, estimates))
    r = mean(values)
    se = stdev(values) / sqrt(12)
    low, high = r - 2.200985160*se, r + 2.200985160*se
    print("n=4 beta=2.375; twelve independent chains")
    print("chain means", *(f"{v:.6f}" for v in values))
    print(f"mean {r:.6f}, SE {se:.6f}, 95% interval [{low:.6f},{high:.6f}]")
    print("direction means", *(f"{mean(col):.6f}" for col in zip(*estimates)))
    print(f"hot-minus-cold {mean(values[::2])-mean(values[1::2]):.6f}")
    print("R63 flag", low>0.122 or high< -0.122, "R62 flag",low>older or high< -older)
    print("primary interval discrimination", 0.122<low and high<older)

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    report(parser.parse_args().folder)
