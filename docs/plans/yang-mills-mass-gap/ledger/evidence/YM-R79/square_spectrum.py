"""Rational enclosures for the full one-square transfer and an electric-mark covariance."""
from fractions import Fraction as Q
from math import factorial, isqrt

GRID = 10**36


def floor_grid(x):
    return (x*GRID).__floor__()


def ceil_grid(x):
    return (x*GRID).__ceil__()


def bessel(n, beta):
    term = Q(beta,2)**n/factorial(n)
    total = term
    steps = beta+50
    for j in range(1,steps):
        term *= Q(beta**2,4*j*(j+n))
        total += term
    ratio = Q(beta**2,4*steps*(steps+n))
    assert 0 < ratio < 1
    return total, total+term*ratio/(1-ratio)


def traces(matrix):
    # Entries are integer multiples of GRID^-1; all are nonnegative.
    columns = list(zip(*matrix))
    squared = [[sum(a*b for a,b in zip(row,col)) for col in columns] for row in matrix]
    trace2 = sum(row[i] for i,row in enumerate(squared))
    trace4 = sum(x*squared[j][i] for i,row in enumerate(squared) for j,x in enumerate(row))
    return [Q(trace2,GRID**2), Q(trace4,GRID**4)]


def outer(x, scale, upper):
    y=(x*scale).__ceil__() if upper else (x*scale).__floor__()
    return f"{y//scale}.{y%scale:0{len(str(scale))-1}d}"


def check(beta):
    cutoff = max(10,beta//2+12)
    vals = [bessel(n,beta) for n in range(2*cutoff+1)]
    norm, vac = vals[0], vals[1]
    # Enclose ratios on a fixed rational grid before powering the finite matrices.
    rho = [(Q(floor_grid(lo/vac[1]),GRID),Q(ceil_grid(hi/vac[0]),GRID))
           for lo,hi in vals[:cutoff+2]]
    rho[1]=(Q(1),Q(1))
    def magnetic(d,e):
        a,b=vals[abs(d-e)],vals[d+e]
        return (Q(max(0,floor_grid((a[0]-b[1])/norm[1])),GRID),
                Q(ceil_grid((a[1]-b[0])/norm[0]),GRID))

    v = [[magnetic(d,e) for e in range(1,cutoff+1)] for d in range(1,cutoff+1)]
    limits = []
    for upper in (0,1):
        # The unsymmetrized matrix VK/I0 has the same finite power traces.
        col = [rho[e][upper]**4 for e in range(1,cutoff+1)]
        rounding=ceil_grid if upper else floor_grid
        mat = [[rounding(row[e][upper]*col[e]) for e in range(cutoff)] for row in v]
        limits.append(traces(mat))

    # Positive-operator trace-norm telescope, after scaling by 1/I0(beta).
    factor = Q(beta,2*(cutoff+2))
    assert factor<1
    tail = rho[cutoff+1][1]**4/(1-factor**4)
    op_cap = 6*(isqrt(beta)+1)  # e^beta/I0 <= pi e^(1/2) sqrt(beta)
    for j,n in enumerate((2,4)):
        limits[1][j] += n*op_cap**n*tail
    z2lo,z4lo = limits[0]
    z2hi,z4hi = limits[1]
    purity = (z4lo/z2hi**2,z4hi/z2lo**2)
    assert 0 < purity[0] <= purity[1] < 1

    # H_2 bounds follow by truncating -log(1-x) at its quadratic term.
    x,y = 1-purity[1],1-purity[0]
    cost = (x+x*x/2, y+y*y/(2*(1-y)))

    # Rayleigh test in the full centered Gram, using only the listed dimensions.
    dims = list(range(max(2,isqrt(beta)//2), max(2,isqrt(beta))+1))
    packet_norm = len(dims)
    a_lo,a_hi=v[0][0]
    block_sum=sum(rho[d][0]**2*rho[e][0]**2*v[d-1][e-1][0] for d in dims for e in dims)
    mean_sum=sum(rho[d][1]**2*v[0][d-1][1] for d in dims)
    lower=(block_sum/a_hi-(mean_sum/a_lo)**2)/packet_norm
    print(f"beta={beta} D={cutoff} H2=[{outer(cost[0],10**9,False)},{outer(cost[1],10**9,True)}]"
          f"  covariance Rayleigh >= {outer(lower,10**5,False)} (dimensions {dims[0]}..{dims[-1]})")
    return cost,lower


if __name__=="__main__":
    for beta in (1,8,32,64,128):
        cost,lower=check(beta)
        assert cost[1] < Q(1,45)
        if beta==64:
            assert lower**2>2
        if beta==128:
            assert lower>Q(372411,100000) and lower**2*Q(4,5)**8>2
