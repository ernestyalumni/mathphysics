#!/usr/bin/env python3
"""Finite-sample null for the eight-mask opposite-slice plug-in purity.

Usage: python3 winding_null.py ARCHIVED_EIGHT_CHAINS_DIR OUTPUT.json
NumPy is the sole external dependency.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import statistics
import time

import numpy as np


def poisson_relative(mu, low, high, dtype):
    """Poisson probabilities scaled by their modal mass. The scaling cancels."""
    mode = int(mu)
    assert 0 <= low <= mode <= high
    w = np.empty(high-low+1, dtype=dtype)
    w[mode-low] = 1
    for i in range(mode, high):
        w[i+1-low] = w[i-low] * dtype(mu) / (i+1)
    for i in range(mode, low, -1):
        w[i-1-low] = w[i-low] * i / dtype(mu)
    return w


def chernoff(n, k):
    p = 1/8
    x = k/n
    kl = (x*math.log(x/p) if x else 0) + ((1-x)*math.log((1-x)/(1-p)) if x<1 else 0)
    return math.exp(-n*kl)


def mean_purity(n, width, dtype):
    mu = n/8
    lo = max(0, math.floor(mu)-width)
    hi = min(n, math.ceil(mu)+width)
    w = poisson_relative(mu, lo, hi, dtype)
    first_four_total = np.arange(4*lo, min(4*hi,n)+1)
    left = n-first_four_total
    other = poisson_relative(4*mu, int(min(left)), int(max(left)), dtype)[left-left.min()]
    def marginal(v):
        paired = np.convolve(v,v)
        four = np.convolve(paired,paired)
        return np.dot(four[:len(other)],other)
    weighted = np.sqrt(np.arange(lo,hi+1,dtype=dtype)) * w
    cross_moment = marginal(weighted) / marginal(w)
    same_pair = dtype(n)*(n-1)/64
    square_affinity = 4*(4*same_pair + 12*cross_moment)/(n*n)
    # The cross-moment is conditioned on all four selected cell counts in [lo,hi].
    # Under the full multinomial, each cell is Bin(n,1/8), and sqrt(C1...C4)<=n²/16.
    tails = (chernoff(n,lo-1) if lo else 0) + (chernoff(n,hi+1) if hi<n else 0)
    return (1+7*square_affinity)/8, min(1,4*tails)*42/16


def purities(counts):
    counts=np.atleast_2d(counts)
    v=np.sqrt(counts / counts.sum(axis=1,keepdims=True))
    total=np.ones(len(v))  # the shift zero has affinity exactly one
    labels=np.arange(8)
    for d in range(1,8):
        total+=np.einsum("ij,ij->i",v,v[:,labels^d])**2
    return total/8


def tiny_check():
    report={}
    for n in (1,2,3):
        hist=np.array([np.bincount(draw,minlength=8) for draw in itertools.product(range(8),repeat=n)])
        brute=float(np.mean(purities(hist)))
        analytic=float(mean_purity(n,n,np.longdouble)[0])
        assert abs(analytic-brute)<2e-15
        report[n]=(brute,analytic)
    return report


def simulation(n):
    rng=np.random.Generator(np.random.PCG64(202612011337))
    trials=1_000_000
    # Center on 1 to avoid cancellation when computing the small variance.
    sum_loss=0.0
    sum_loss_sq=0.0
    for start in range(0,trials,10000):
        counts=rng.multinomial(n,np.full(8,1/8),size=min(trials-start,10000))
        loss=1-purities(counts)
        sum_loss+=float(loss.sum())
        sum_loss_sq+=float(loss @ loss)
    var=(sum_loss_sq - sum_loss**2/trials)/(trials-1)
    return dict(trials=trials,seed=202612011337,mean=1-sum_loss/trials,sd_single=math.sqrt(var),
                simulation_se_of_mean=math.sqrt(var/trials),null_sd_eight_chain_mean=math.sqrt(var/8))


def archives(folder):
    allcounts=[]
    hashes={}
    for replica in range(8):
        path=folder/f"c2-r{replica}.tsv"
        hashes[path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
        counts=np.zeros(8,dtype=np.int64)
        with path.open() as f:
            rows=csv.DictReader(f,delimiter="\t")
            for num,row in enumerate(rows,1):
                directed=np.array([int(row[f"m{i}"]) for i in range(8)])
                assert int(row["sweep"])==num and int(row["ties"])==0
                assert directed.sum()==4 and min(directed)>=0 and np.all(directed%2==0)
                counts+=directed//2
        assert num==4096 and counts.sum()==8192
        allcounts.append(counts)
    vals=purities(allcounts).tolist()
    return dict(files_sha256=hashes,histograms=np.array(allcounts).tolist(),single=vals,
                mean=statistics.mean(vals),sd_single=statistics.stdev(vals),
                empirical_se_mean=statistics.stdev(vals)/math.sqrt(8),
                pooled=float(purities(np.sum(allcounts,axis=0))[0]))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw",type=Path)
    p.add_argument("receipt",type=Path)
    args=p.parse_args()
    start=time.monotonic()
    tiny=tiny_check()
    n=8192
    limited,bound320=mean_purity(n,320,np.float64)
    value,bound448=mean_purity(n,448,np.longdouble)
    assert abs(limited-value)<5e-14
    sim=simulation(n)
    observed=archives(args.raw)
    results=dict(n=n,expected=float(value),expected_longdouble=str(value),
        exact_distribution_truncation_error_max=bound448,float64_width320=float(limited),
        narrower_truncation_error_max=bound320,small_n_crosschecks=tiny,simulation=sim,observed=observed,
        mean_observed_minus_ideal=observed["mean"]-float(value),seconds=time.monotonic()-start,
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        design_sha256=hashlib.sha256(Path(__file__).with_name("winding-null-design.md").read_bytes()).hexdigest())
    args.receipt.write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    print(results["expected_longdouble"],sim,observed["mean"],flush=True)

if __name__=="__main__":
    main()
