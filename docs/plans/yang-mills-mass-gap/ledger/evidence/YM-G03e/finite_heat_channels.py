"""Construct positive Gauss nodes from the Bessel moments and remove redundant nodes."""
import mpmath as mp

mp.mp.dps = 110


def v(c, b):
    nu = mp.sqrt(1+3*c)
    return (nu-1)/b+mp.besseli(nu+1,b)/mp.besseli(nu,b)-mp.besseli(2,b)/mp.besseli(1,b)


def heat(s,d):
    if d == 1:
        return mp.mpf(0)
    return mp.fsum(s**k for k in range(d*d-1))/(1+s+s*s)


def rule(b,dmax):
    target = lambda c: v(c,b)/v(1,b)
    order = (dmax*dmax)//2
    values = [target(mp.mpf(j)/3) for j in range(2*order+1)]
    moment = [v1-v0 for v0,v1 in zip(values,values[1:])]
    gram = mp.matrix([[moment[i+j] for j in range(order)] for i in range(order)])
    shifted = mp.matrix([[moment[i+j+1] for j in range(order)] for i in range(order)])
    L = mp.cholesky(gram)
    S = L**-1
    roots, vectors = mp.eigsy(S*shifted*S.T)
    nodes = list(roots)
    weights = [moment[0]*vectors[0,j]**2*(1+s+s*s) for j,s in enumerate(nodes)]
    assert all(0<s<1 for s in nodes) and min(weights)>0
    check = lambda: max(abs(mp.fsum(a*heat(s,d) for a,s in zip(weights,nodes))-
        target(mp.mpf(d*d-1)/3)) for d in range(1,dmax+1))
    initial = check()
    assert initial < mp.mpf('1e-65')
    rows=dmax-1
    # Select the first rows+1 columns. Their affine dependence permits a move to the boundary.
    while len(weights)>rows:
        A=mp.matrix([[heat(nodes[j],i+2) for j in range(rows)] for i in range(rows)])
        vec=mp.lu_solve(A,mp.matrix([heat(nodes[rows],d) for d in range(2,dmax+1)]))
        null=list(vec)+[mp.mpf(-1)]
        hits=[(weights[j]/z,j) for j,z in enumerate(null) if z>0]
        step,index=min(hits)
        for j,z in enumerate(null):
            weights[j]-=step*z
        del weights[index]
        del nodes[index]
    final=check()
    assert abs(mp.fsum(weights)-1)<mp.mpf('1e-65') and min(weights)>0 and final<mp.mpf('1e-65')
    print(f'beta={float(b):g}, D={dmax}: Gauss nodes={order}, compressed={len(nodes)}, '
          f'largest multiplier errors {float(initial):.3e}, {float(final):.3e}; '
          f'min weight {float(min(weights)):.4g}')


for beta in map(mp.mpf,['0.6','2.5','7']):
    for dmax in [4,5]:
        rule(beta,dmax)

for d in range(2,201):
    labels=range(1-d,d,2)
    assert 2*sum(2*abs(x)>=d-1 for x in labels)>=d
    assert sum(x**8 for x in labels)*3**4 >= d*(d*d-1)**4
print('conditional spin tails and 8th moments checked on all 199 nontrivial dimensions through 200')
