"""Independent replay of the prospective three-plane pilot's allocation and decision.

Arguments are the pilot job TSV, native root, D6 summary and the two raw rates followed
by the seconds available until the absolute acquisition cutoff.
"""
import csv
import math
from pathlib import Path
import sys
import numpy as np

EDGES=np.array([0,.0625,.125,.25,.40,.55,.70,.85,1])
BETA=2.3467
PANELS=32

def load(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))

def summarize(manifest,root):
    samples=np.full((8,3,2,2,20),np.nan)
    for job in load(manifest):
        j,p,s,r=[int(job[key]) for key in ("stratum","panel","sign","start")]
        if j==8:
            continue
        path=Path(root)/job["device"]/(job["name"]+".tsv")
        data=np.loadtxt(path,skiprows=2)
        assert data.shape==(200,3) and np.array_equal(data[:,0],np.arange(200))
        samples[j,p,s,r]=data[:,2].reshape(20,10).mean(axis=1)
    assert np.isfinite(samples).all()
    within=1000*samples.var(axis=4,ddof=1).mean(axis=(1,3)).sum(axis=1)
    shape_means=samples.mean(axis=4).sum(axis=2)
    cov=np.array([np.cov(g.T,ddof=1)[0,1] for g in shape_means])
    shape=max(.003,1.5*BETA*math.sqrt(np.dot(np.diff(EDGES)**2,np.maximum(cov,0))/PANELS))
    return within,shape

def gate(within,shape,speeds,seconds,d6):
    raw=load(d6)
    stats={r["statistic"]:(float(r["value"]),float(r["se_10500"])) for r in raw}
    valid=all(stats[f"g_int_z{z:03}"][0] <= .138+3*math.hypot(.023,stats[f"g_int_z{z:03}"][1]) for z in (1,3,6,9))
    difference,se=stats["L_minus_P"]
    valid=valid and stats["minimum_ess_fraction"][0]>=.5 and abs(difference)<=.001+2*se
    speed=.90*np.array(speeds)
    ndesktop=max(1,min(31,math.floor(.5+32*speed[0]/speed.sum())))
    weights=np.diff(EDGES)*np.sqrt(within)
    chosen=("NO_GO",None,None,None)
    best=None
    required_power=None
    for budget in range(100000,70000001,100000):
        n=np.maximum(5000,100*np.ceil(budget*weights/(weights.sum()*2*32*100))).astype(int)
        se=math.sqrt((1.1*BETA)**2*np.sum(np.diff(EDGES)**2*within/(32*n))+shape**2)
        required=2*(n.sum()+8*3000)*np.array([ndesktop,32-ndesktop])/speed
        retained=2*32*int(n.sum())
        if retained>70000000:
            continue
        fits=max(required)<=seconds-900
        reaches=(0.05119485-0.0224747583)/se>=2.882
        if fits and (best is None or best[1]>se):
            best=(retained,se,max(required))
        if reaches and required_power is None:
            required_power=(retained,se,max(required))
        if valid and reaches and fits and chosen[0]=="NO_GO":
            chosen=("GO",ndesktop,n.tolist(),se)
    return chosen,valid,best,required_power

def main():
    within,shape=summarize(sys.argv[1],sys.argv[2])
    decision,d6pass,best,required=gate(within,shape,list(map(float,sys.argv[4:6])),float(sys.argv[6]),sys.argv[3])
    k=BETA*math.sqrt(2)*np.dot(np.diff(EDGES),np.sqrt(within))
    print(f"K\t{k:.8f}\nshape_se\t{shape:.10f}\ndecision\t{decision[0]}")
    print(f"D6_pass_independent\t{d6pass}")
    if best is not None:
        n,se,seconds=best
        power=0.5*(1+math.erf(((.05119485-.0224747583)/se-2.04)/math.sqrt(2)))
        print(f"best_timed_retained\t{n}\nbest_timed_SE\t{se:.10f}\nbest_timed_power\t{power:.8f}")
    else:
        print("best_timed_power\tno complete minimum-length design fits")
    if required is not None:
        print(f"least_powered_retained\t{required[0]}\nleast_powered_seconds\t{required[2]:.2f}")
    else:
        print("least_powered_retained\tno 80%-power design under 70 million")
    if decision[0]=="GO":
        print("desktop_panels\t"+str(decision[1]))
        print("lengths\t"+",".join(map(str,decision[2])))
        print(f"projected_SE\t{decision[3]:.10f}")
if __name__=="__main__":main()
