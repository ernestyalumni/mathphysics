"""Reduce the preregistered paired midpoint observations with stratified jackknife."""
import argparse
import csv
import math
import re
import statistics
from pathlib import Path


def load(folder, coupling, conditional=False):
    streams = {}
    targets = set()
    for replica in range(4):
        filename = f'b{coupling}-r{replica}.tsv'
        path = folder/(('conditional-' if conditional else '')+filename)
        if conditional:
            original=(folder/filename).read_text().splitlines()
            observed=path.read_text().splitlines()
            assert len(observed)==len(original)
            assert all(o=='\t'.join(c.split('\t')[:4]) for o,c in zip(original,observed))
        with path.open() as data:
            header = re.fullmatch(r'# beta=([\d.]+) replica=(\d+) exact_kappa=([\d.e+-]+)\n',next(data))
            assert header and int(header[2])==replica and float(header[1])==(2.4,4.0)[coupling]
            targets.add(float(header[3]))
            for record in csv.DictReader(data, delimiter='\t'):
                stage, block = int(record['stage']), int(record['block'])
                pairs = streams.setdefault((stage,replica), [])
                assert block==len(pairs) and 0<=stage<8
                names=('conditional_plus','conditional_minus') if conditional else ('plus','minus')
                pair=tuple(float(record[name]) for name in names)
                assert all(math.isfinite(x) and x>0 for x in pair)
                pairs.append(pair)
    assert len(targets)==1 and len(streams)==32 and all(len(pairs)==32 for pairs in streams.values())
    return targets.pop(),streams


def totals(pairs):
    pairs=list(pairs)
    return tuple(math.fsum(p[i] for p in pairs)/len(pairs) for i in (0,1))


def cost(pair):
    return math.log(pair[1])-math.log(pair[0])


def analyze(target, streams):
    stage_means = [totals(x for j in range(4) for x in streams[k,j]) for k in range(8)]
    by_stage = [cost(pair) for pair in stage_means]
    estimate = math.fsum(by_stage)
    by_chain = [math.fsum(cost(totals(streams[k,j])) for k in range(8)) for j in range(4)]
    variances = []
    for width in (1,2,4):
        groups = 32//width
        total_variance = 0.
        for (k,j),pairs in streams.items():
            chain = totals(pairs)
            deleted = []
            for first in range(0,32,width):
                block = totals(pairs[first:first+width])
                # Replace one chain's mean by its delete-group mean; preserve
                # the preregistered equal weights of all four independent chains.
                changed = tuple(stage_means[k][i]+(chain[i]-block[i])/(4*(groups-1)) for i in (0,1))
                deleted.append(cost(changed))
            total_variance += (groups-1)**2/groups * statistics.variance(deleted)
        variances.append(math.sqrt(total_variance))
    se=max(variances)
    return by_stage,by_chain,variances,(estimate,estimate-target,se,abs(estimate-target)<=3*se,se<=1/240)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    parser.add_argument('--conditional',action='store_true')
    args=parser.parse_args()
    for i in range(2):
        target,streams=load(args.directory,i,args.conditional)
        stages,replicas,errors,out=analyze(target,streams)
        print(f'beta={(2.4,4.0)[i]} analytic target={target:.12f}')
        print('stage costs:',*[f'{v:.9f}' for v in stages])
        print('replica costs:',*[f'{v:.9f}' for v in replicas])
        print('SE at 1, 2, 4 blocks:',*[f'{v:.9f}' for v in errors])
        print('estimate, residual, largest SE, accuracy gate, precision gate:',*out)
