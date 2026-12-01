"""Summarize the registered independent chains against the necessary correlation threshold."""
import argparse
import csv
import math
from pathlib import Path
from statistics import mean, stdev

CELLS = [(2,0.0),(2,2.4),(2,4.0),(4,2.4)]


REPLICATION = [(4,2.4),(2,2.4),(6,2.27),(8,2.37),(6,2.285),(8,2.385),(4,2.04),(4,2.07)]


def read_chain(path,n,count):
    with path.open() as stream:
        rows = list(csv.DictReader(stream,delimiter="\t"))
    if len(rows)!=count or [int(row["sweep"]) for row in rows]!=list(range(1,count+1)):
        raise ValueError(f"incomplete or unordered {path.name}")
    obs = [int(row["product_sum"])/n for row in rows]
    signs = [int(row["sign_sum"])/n for row in rows]
    zeros = sum(int(row["zero_slices"]) for row in rows)
    if any(abs(value)>1 for value in obs+signs):
        raise ValueError("invalid sign measurement")
    return mean(obs),mean(signs),zeros


def main(folder,replication=False):
    total,count,factor = (8,4096,2.364624252) if replication else (4,512,3.182446305)
    critical = math.sqrt(-2*math.expm1(-1/45))
    print(f"Necessary |r| threshold {critical:.8f}")
    print("n\tbeta\tchains\tmean_r\tSE\t95% interval\tmean sign\tzeros\tflag\thot-cold")
    for cell,(n,beta) in enumerate(REPLICATION if replication else CELLS):
        rows = []
        for rep in range(total):
            path = folder/f"c{cell}-r{rep}.tsv"
            if path.exists():
                rows.append(read_chain(path,n,count))
        if len(rows)!=total:
            print(n,beta,f"{len(rows)}/{total} complete",sep="\t")
            continue
        ms = [r[0] for r in rows]
        center = mean(ms)
        se = stdev(ms)/math.sqrt(total)
        lo,hi = center-factor*se,center+factor*se
        flag = (lo>critical and min(ms)>critical) or (hi < -critical and max(ms) < -critical)
        print(n,beta,",".join(f"{x:.6f}" for x in ms),f"{center:.6f}",f"{se:.6f}",
              f"[{lo:.6f},{hi:.6f}]",f"{mean(r[1] for r in rows):.6f}",sum(r[2] for r in rows),flag,f"{mean(ms[::2])-mean(ms[1::2]):.6f}",sep="\t")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("--replication",action="store_true")
    args = parser.parse_args()
    main(args.folder,args.replication)
