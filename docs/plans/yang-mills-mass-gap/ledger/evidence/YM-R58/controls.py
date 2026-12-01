"""Check the one-join open Wilson normalization and mixing on exactly soluble finite models."""
from fractions import Fraction as F
from itertools import product
from math import exp, expm1, fsum, log, log1p, prod, sqrt

def matmul(a, b):
    return [[sum(x*y for x,y in zip(row, col)) for col in zip(*b)] for row in a]

def power(a, n):
    k = len(a)
    acc = [[int(i == j) for j in range(k)] for i in range(k)]
    for _ in range(n):
        acc = matmul(acc, a)
    return acc

def controls(mu, half, gauge, s, t):
    count = range(len(mu))
    kernel = [[half[i]*gauge[i][j]*half[j] for j in count] for i in count]
    step = [[kernel[i][j]*mu[j] for j in count] for i in count]
    def opened(n):
        return sum(mu[i]*sum(row) for i,row in enumerate(power(step,n)))
    trace = sum(row[i] for i,row in enumerate(power(step,t)))
    a = b = omitted_old = omitted_half = F(0)
    for fields in product(count, repeat=s+t+1):
        x, y = fields[:s+1], fields[s+1:]
        bulk = prod(mu[i] for i in fields)
        bulk *= prod(kernel[i][j] for i,j in zip(x,x[1:]))
        bulk *= prod(kernel[i][j] for i,j in zip(y,y[1:]))
        old = kernel[y[-1]][y[0]]
        new = kernel[x[-1]][y[0]]
        a += bulk*old
        b += bulk*new
        omitted_old += bulk*old*new
        omitted_half += bulk*old*gauge[x[-1]][y[0]]/gauge[y[-1]][y[0]]
    assert a == opened(s)*trace and b == opened(s+t)
    return b/a, omitted_old/a, omitted_half/a

def logsum(values):
    largest = max(values)
    return largest + log(fsum(exp(v-largest) for v in values))

def product_observer(r, t, sites, intervals):
    # Under the disconnected endpoint law the ratio for one site is R^(+1,0,-1).
    same = (1+r)*(1+r**(t-1))/(2*(1+r**t))
    base = {(1): (1-same)/2, 0: F(1,2), -1: same/2}
    R = (1+r)/(1-r)
    q = 1/(1+r**t)
    assert sum(base.values()) == 1 and sum(p*R**k for k,p in base.items()) == q
    lr = log(float(R))
    # Propagate each endpoint distribution separately. A single tilted accumulation
    # at volume 256 loses rare masses when the two typical sets are far apart.
    def distribution(probs):
        dist = {0: 1.0}
        for _ in range(sites):
            dist = {k:fsum(dist.get(k-j,0.0)*float(p) for j,p in probs.items())
                    for k in range(min(dist)-1,max(dist)+2)}
        assert abs(fsum(dist.values())-1)<1e-12
        return dist
    anchor0 = distribution(base)
    anchor1 = distribution({k:p*R**k/q for k,p in base.items()})
    logq = -sites*log1p(float(r**t))
    qv = exp(logq)
    mean = v2 = switching = 0.0
    for k in anchor0:
        mass = (anchor0[k]+qv*anchor1[k])/(1+qv)
        z = exp(-abs(k)*lr)
        sign = (1-z)/(1+z)*(1 if k>=0 else -1)
        sw = 2*z/(1+z)**2
        mean += mass*sign
        v2 += mass*sign**2
        switching += mass*sw
    assert abs(mean-expm1(logq)/(1+qv)) < 2e-13
    assert abs(2*switching-(1-v2)) < 1e-13
    overlap = sum(float(p)*sqrt(float(R**k)) for k,p in base.items())
    overlap_bound = overlap**sites/(1+qv)
    assert switching <= overlap_bound*(1+1e-13)
    # Geometric interpolation has an exactly known independent-site score mean.
    def slope(lam):
        terms = [log(float(p))+lam*k*lr for k,p in base.items()]
        norm = logsum(terms)
        return sites*lr*sum(k*exp(a-norm) for k,a in zip(base,terms))
    slopes = [slope(j/intervals) for j in range(intervals+1)]
    assert all(a<=b for a,b in zip(slopes,slopes[1:]))
    low, high = fsum(slopes[:-1])/intervals, fsum(slopes[1:])/intervals
    assert low<=logq<=high
    return qv,mean,v2-mean**2,switching,overlap_bound,low,high

if __name__ == "__main__":
    # These probability and half-action factors are deliberately nonuniform.
    mu = [F(1,4),F(3,4)]
    half = [F(1),F(1,2)]
    gauge = [[F(3,2),F(1,3)],[F(1,3),F(5,4)]]
    print("s\tt\tq exact\told seam omitted\tendpoint half weights omitted")
    for s,t in product((0,1,3),(1,2,4)):
        q,miss,halfmiss=controls(mu,half,gauge,s,t)
        assert q!=miss and q!=halfmiss
        print(s,t,q,miss,halfmiss,sep="\t")
    print("\nsites\tq\tmean signed label\tvariance\tlabel switch\tswitch upper\tlog q lower 64 stages\tlog q upper 64 stages")
    for sites in (1,4,16,64,256):
        row=product_observer(F(4,5),64,sites,64)
        print(sites,*(f"{x:.9g}" for x in row),sep="\t")
