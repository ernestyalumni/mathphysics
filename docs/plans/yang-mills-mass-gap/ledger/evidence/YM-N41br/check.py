"""Independent character-weight multiplicities with interface audit columns."""
import csv
import sys
from itertools import product
from functools import lru_cache

from characters import singlets

# Registered path order: 01,02,03,04,05,12,13,23,14,15,45.
INCIDENT = ((0,1,2,3,4), (0,5,6,8,9), (1,5,7),
            (2,6,7), (3,8,10), (4,9,10))


@lru_cache(None)
def children(a,b):
    return tuple(range(abs(a-b),a+b+1,2))


@lru_cache(None)
def channels(n):
    """Explicit channel comparison, independent of the rank calculation."""
    shared,a,b,c,d = n
    return tuple((j,k) for j in children(a,b) for k in children(c,d)
                 if singlets((shared,j,k)) == 1)


def serialize(pairs):
    return ";".join(f"{a},{b}" for a,b in pairs)


def experiment(label_path, summary_path):
    cols = ["cap","labels","trivalent_mask","M0","M1","rank",
            "channels0","channels1","mutation_rank"]
    sums = ["cap","label_rows","admissible_labels","rank","mutation_rank",
            "theta_labels","theta_rank","max_fusion0","max_fusion1",
            "control_rank","control_mutation"]
    summaries = []
    with open(label_path,"x",newline="") as lf:
        writer=csv.DictWriter(lf,fieldnames=cols)
        writer.writeheader()
        for cap in (0,1,2):
            summary = dict.fromkeys(sums,0)
            summary["cap"]=cap
            for spins in product(range(cap+1),repeat=11):
                local=[tuple(spins[i] for i in edges) for edges in INCIDENT]
                dimensions=[singlets(labels) for labels in local]
                channel0=channels(local[0])
                channel1=channels(local[1])
                assert len(channel0)==dimensions[0] and len(channel1)==dimensions[1]
                assert all(v in (0,1) for v in dimensions[2:])
                mask=sum(v<<i for i,v in enumerate(dimensions[2:]))
                rank=1
                for value in dimensions:
                    rank *= value
                mutated=(sum(max(pair)<=cap for pair in channel0)
                         *sum(max(pair)<=cap for pair in channel1)
                         *int(mask==15))
                label="".join(map(str,spins))
                writer.writerow(dict(cap=cap,labels=label,trivalent_mask=mask,
                                     M0=dimensions[0],M1=dimensions[1],rank=rank,
                                     channels0=serialize(channel0),
                                     channels1=serialize(channel1),mutation_rank=mutated))
                summary["label_rows"]+=1
                summary["rank"]+=rank
                summary["mutation_rank"]+=mutated
                if rank:
                    summary["admissible_labels"]+=1
                    summary["max_fusion0"]=max(summary["max_fusion0"],
                                               max(max(p) for p in channel0))
                    summary["max_fusion1"]=max(summary["max_fusion1"],
                                               max(max(p) for p in channel1))
                    assert rank<=(cap+1)**4
                    if all(spins[i]==0 for i in (2,4,6,7,9,10)):
                        summary["theta_labels"]+=1
                        summary["theta_rank"]+=rank
                if spins==tuple(0 if i in (0,7,10) else cap for i in range(11)):
                    summary["control_rank"]=rank
                    summary["control_mutation"]=mutated
            assert summary["label_rows"]==(cap+1)**11
            assert summary["control_rank"]==(cap+1)**2
            assert summary["control_mutation"]==(cap//2+1)**2
            assert summary["max_fusion0"]==summary["max_fusion1"]==2*cap
            assert summary["theta_labels"]==summary["theta_rank"]==(1,4,11)[cap]
            if cap==0:
                assert summary["rank"]==summary["admissible_labels"]==1
            else:
                assert summary["rank"]>summaries[-1]["rank"]
                assert summary["admissible_labels"]>summaries[-1]["admissible_labels"]
                assert summary["mutation_rank"]<summary["rank"]
            summaries.append(summary)
    with open(summary_path,"x",newline="") as sf:
        writer=csv.DictWriter(sf,fieldnames=sums)
        writer.writeheader()
        writer.writerows(summaries)


if __name__=="__main__":
    experiment(*sys.argv[1:])
