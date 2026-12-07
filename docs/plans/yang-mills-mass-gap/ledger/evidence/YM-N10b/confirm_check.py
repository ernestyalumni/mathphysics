"""Independent panel-level readout on a complete, previously validated F6 confirmation."""
import csv
from pathlib import Path
import sys
import numpy as np

widths=np.diff([0,.0625,.125,.25,.40,.55,.70,.85,1.])
beta=2.3467
means=np.full((32,8,2,2),np.nan)
with Path(sys.argv[1]).open() as f:
    for row in csv.DictReader(f,delimiter="\t"):
        p,j,s=(int(row[k]) for k in ("panel","stratum","sign"))
        assert np.isnan(means[p,j,s]).all()
        path=Path(sys.argv[2])/row["device"]/(row["name"]+".tsv")
        data=np.loadtxt(path,skiprows=2)
        assert data.shape==(int(row["measured"])//100,3)
        assert np.array_equal(data[:,0],np.arange(len(data)))
        means[p,j,s]=data[:,1:].mean(0)
assert np.isfinite(means).all()
panels=beta*np.einsum("pjsm,j->pm",means,widths)
for j,name in enumerate(("plain","integrated")):
    values=panels[:,j]
    estimate=values.mean()
    se=values.std(ddof=1)/np.sqrt(32)
    print(f"{name}\t{estimate:.10f}\t{se:.10f}")
    if j==1:
        low,high=(estimate-2.04*se,estimate+2.04*se)
        decision=("exclude_seed_on_box" if low>0.0224747583 else "meets_single_necessary_condition" if high<0.0224747583 else "inconclusive")
        print(f"decision\t{decision}")
