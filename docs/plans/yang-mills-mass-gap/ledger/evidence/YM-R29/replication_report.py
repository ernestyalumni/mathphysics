"""Reduce exactly the fixed independent seed set in replication-design.md."""
import argparse
import json
import math
from pathlib import Path

import numpy as np


def summarize(subset):
    groups=np.concatenate([entry[1] for entry in subset])
    diff=groups[:,2]-groups[:,0]
    seed_means=np.array([(group[:,2]-group[:,0]).mean() for _,group in subset])
    group_se=float(diff.std(ddof=1)/math.sqrt(len(diff)))
    seed_se=float(seed_means.std(ddof=1)/math.sqrt(len(seed_means)))
    delta=float(diff.mean())
    radius=2.05*max(seed_se,group_se)

    def pooled_sd(name):
        receipts=[receipt for receipt,_ in subset]
        n=sum(row["draws"] for row in receipts)
        mean=sum(row["draws"]*row["results"][name]["mean"] for row in receipts)/n
        ss=sum((row["draws"]-1)*row["results"][name]["sd"]**2 +
               row["draws"]*(row["results"][name]["mean"]-mean)**2 for row in receipts)
        return math.sqrt(ss/(n-1))

    ratio=pooled_sd("raw")/pooled_sd("split")
    return dict(draws=len(diff)*32,mean=delta,group_se=group_se,seed_se=seed_se,
                lower=delta-radius,upper=delta+radius,sd_ratio=ratio,
                equivalence=abs(delta)+radius < 1/24000,variance_gate=ratio>=4)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipts",type=Path)
    args=parser.parse_args()
    rows=[]
    for seed in range(293000,293032):
        paths=list(args.receipts.rglob(f"color-finite-{seed}.json"))
        if len(paths)!=1:
            raise ValueError(f"expected one receipt for seed {seed}")
        p=paths[0]
        row=json.loads(p.read_text())
        group=np.loadtxt(p.with_name(p.stem+"-groups.tsv"),skiprows=1)
        if (row["beta"],row["seed"],row["draws"],group.shape)!=(.025,seed,2048,(64,3)):
            raise ValueError(f"unexpected receipt for {seed}")
        for col,name in enumerate(("raw","whole_color_average","split")):
            np.testing.assert_allclose(group[:,col].mean(),row["results"][name]["mean"],rtol=1e-11,atol=1e-15)
        rows.append((row,group))
    print(json.dumps({"all":summarize(rows),"even":summarize(rows[::2]),
                      "odd":summarize(rows[1::2])},indent=2))


if __name__=="__main__":
    main()
