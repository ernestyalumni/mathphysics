"""Integrated opposite-slice estimator on a two-dimensional SU(2) Wilson torus."""
import argparse
import json
import math
import random
import statistics
import time
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

prior = Path(__file__).resolve().parents[1] / "YM-R22" / "check_polynomial.py"
positive_series = run_path(str(prior))["positive_series"]
DIM = 16


def coefficients(beta):
    x = beta / 2
    # Divide each I_d by the common x before enclosing its positive series.
    series = [positive_series(x**(d-1) / math.factorial(d),
              lambda j, d=d: x*x / ((j+1)*(d+j+1))) for d in range(1, DIM+2)]
    base_lo, base_hi = series[0]
    interval = [(Q(1), Q(1))]
    for lo, hi in series[1:]:
        interval.append(((lo/base_hi)**4, (hi/base_lo)**4))
    d = DIM+1
    ratio = x**4 / (d*d*(d+1)**2)
    assert ratio < 1
    # |chi_d|<=d. The positive series gives I_{d+1}/I_d <= x/(d+1).
    tail = d*d*interval[-1][1]/(1-ratio)
    retained = [float((a+b)/2) for a,b in interval[:-1]]
    coefficient_error = sum(d*d*max(abs(Q.from_float(c)-lo),abs(Q.from_float(c)-hi))
                            for d,(c,(lo,hi)) in enumerate(zip(retained,interval),1))
    variation = sum(d*d*upper for d,(_,upper) in enumerate(interval[1:-1],2))
    lower, upper = 1-variation-tail, 1+variation+tail
    assert lower > Q(1,100) and upper < 2 and coefficient_error+tail < Q(1,10**14)
    return retained, float(lower), float(upper), float(tail), float(coefficient_error)


def chars(x):
    values = [1.0, 2*x]
    for _ in range(2,DIM):
        values.append(2*x*values[-1]-values[-2])
    return values


def kernel(x,y,coeff):
    return math.fsum(c*a*b for c,a,b in zip(coeff,x,y))


def discrepancy(a,b):
    return (a-b)**2/(a*a+b*b)


def control(coeff):
    # Second-kind Chebyshev quadrature integrates the SU(2) Haar class measure.
    n = 18
    angles = [math.pi*i/(n+1) for i in range(1,n+1)]
    weights = [2*math.sin(t)**2/(n+1) for t in angles]
    states = [chars(math.cos(t)) for t in angles]
    gram = [[math.fsum(w*x[i]*x[j] for w,x in zip(weights,states))
             for i in range(DIM)] for j in range(DIM)]
    assert max(abs(value-int(i==j)) for i,row in enumerate(gram)
               for j,value in enumerate(row)) < 1e-13
    matrix = [[kernel(x,y,coeff) for y in states] for x in states]
    assert min(map(min,matrix)) > 0
    z = math.fsum(weights[i]*weights[j]*matrix[i][j]**2
                  for i in range(n) for j in range(n))
    quad_defect, cross = [], []
    for i in range(n):
        for j in range(n):
            terms, terms_cross = [], []
            for k in range(n):
                for l in range(n):
                    w = weights[i]*weights[j]*weights[k]*weights[l]
                    a,b = matrix[i][j]*matrix[k][l], matrix[i][l]*matrix[k][j]
                    terms.append(w*a*a*discrepancy(a,b))
                    terms_cross.append(w*a*b)
            quad_defect.append(math.fsum(terms))
            cross.append(math.fsum(terms_cross))
    c4 = math.fsum(c**4 for c in coeff)
    assert abs(z - math.fsum(c*c for c in coeff)) < 1e-13
    assert abs(math.fsum(cross)-c4) < 1e-13
    assert abs(math.fsum(quad_defect)/z**2 - (1-c4/z**2)) < 1e-13
    assert discrepancy(1.5,1.5)==0 and discrepancy(1,2)==discrepancy(2,1)
    return -math.log(c4/z**2)


def run(beta,seed,output):
    coeff,lo,hi,tail,coef_error = coefficients(beta)
    ref = control(coeff)
    rng = random.Random(seed)
    start = time.monotonic()
    proposals = 0

    def haar():
        while True:
            x,y = rng.uniform(-1,1),rng.uniform(-1,1)
            if x*x+y*y <= 1:
                return chars(x)

    def pair():
        nonlocal proposals
        while True:
            x,y = haar(),haar()
            k = kernel(x,y,coeff)
            assert 0 < k < 2
            proposals += 1
            if 4*rng.random() < k*k:
                return x,y,k

    values = []
    for _ in range(8192):
        x,y,kxy = pair()
        u,v,kuv = pair()
        values.append(discrepancy(kxy*kuv,kernel(x,v,coeff)*kernel(u,y,coeff)))
    mean = statistics.mean(values)
    estimate = -math.log1p(-mean)
    groups = [math.fsum(values[i:i+128]) for i in range(0,len(values),128)]
    deleted = [-math.log1p(-(math.fsum(groups)-g)/(len(values)-128)) for g in groups]
    se = math.sqrt((len(groups)-1)/len(groups)*math.fsum((d-statistics.mean(deleted))**2 for d in deleted))
    delta_se = statistics.stdev(values)/math.sqrt(len(values))/(1-mean)
    result = dict(beta=str(beta),seed=seed,draws=len(values),rank=DIM,lower=lo,upper=hi,
                  tail=tail,coefficient_error=coef_error,analytic_truncated_cost=ref,mean=mean,
                  cost=estimate,jackknife_se=se,delta_se=delta_se,standardized=(estimate-ref)/se,
                  within_three=abs(estimate-ref)<=3*se,precision=se<=1/240,
                  proposals=proposals,acceptance=2*len(values)/proposals,seconds=time.monotonic()-start)
    with (output/f"endpoint-{seed}.json").open("x") as f:
        json.dump(result,f,indent=2)
    with (output/f"endpoint-{seed}-groups.tsv").open("x") as f:
        f.write("group\tcount\tsum\n")
        for i,g in enumerate(groups):
            f.write(f"{i}\t128\t{g:.17g}\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path,help="Existing directory for new replicate files")
    args = parser.parse_args()
    for beta,seed in ((Q(12,5),2761205),(Q(4),2764005)):
        print(json.dumps(run(beta,seed,args.output)),flush=True)
