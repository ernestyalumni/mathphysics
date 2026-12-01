"""Evaluate the prespecified linear center diagnostic across twelve independent streams."""
import argparse
from math import exp, sqrt
from pathlib import Path
from runpy import run_path
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent
counts = run_path(str(HERE.parent / "YM-R61" / "reduce.py"))["counts"]
CRITICAL = 2.200985160
THRESHOLD = sqrt(8*(1-exp(-1/45))/7)

def reduce(folder):
    print(f"Necessary |r| threshold {THRESHOLD:.9f}")
    print("n\tbeta\tchains\tmean correlation\tSE\t95% interval\tdirection means\thot-minus-cold\tflag")
    for cell,beta in enumerate((2.40,2.35,2.50)):
        files=[folder/f"c{cell}-r{i}.tsv" for i in range(12)]
        if not all(f.is_file() for f in files):
            print(4,beta,f"{sum(f.is_file() for f in files)}/12 complete",sep="\t")
            continue
        estimates=[]
        for f in files:
            row=counts(f,4)
            estimates.append([sum((-w if mask & (1<<i) else w) for mask,w in enumerate(row))/sum(row)
                              for i in range(3)])
        val=[mean(x) for x in estimates]
        r=mean(val); se=stdev(val)/sqrt(len(val)); low,high=r-CRITICAL*se,r+CRITICAL*se
        print(4,beta,",".join(f"{x:.6f}" for x in val),f"{r:.6f}",f"{se:.6f}",f"[{low:.6f},{high:.6f}]",
              ",".join(f"{mean(col):.6f}" for col in zip(*estimates)),f"{mean(val[::2])-mean(val[1::2]):.6f}",
              low>THRESHOLD or high< -THRESHOLD,sep="\t")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    reduce(parser.parse_args().folder)
