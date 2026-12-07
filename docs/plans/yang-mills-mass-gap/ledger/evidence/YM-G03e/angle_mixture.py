"""Angular quadrature for the compact Wilson exit law and its normalized limit."""
import mpmath as mp

mp.mp.dps = 55
nodes, cutoff = 112, 70
angles = [(k+mp.mpf("0.5"))*mp.pi/nodes for k in range(nodes)]
sn = [mp.sin(t) for t in angles]
cs = [mp.cos(t) for t in angles]
haar = [2*s*s/nodes for s in sn]
chars = [[mp.sin(d*t)/s for t,s in zip(angles,sn)] for d in range(1,cutoff+1)]


def z1(beta):
    return 2*mp.besseli(1,beta)/beta


def ratios(beta):
    return [mp.besseli(d,beta)/mp.besseli(1,beta) for d in range(1,cutoff+1)]


def u(d,beta):
    return (d-1)/beta+mp.besseli(d+1,beta)/mp.besseli(d,beta)


def local(beta,x):
    vals=[]
    for s,c in zip(sn,cs):
        z=beta*mp.sqrt(1-x*x)*s
        vals.append(mp.exp(-beta*x*(1-c))*(mp.sinh(z)/z if z else 1))
    return vals


def moments(beta):
    data=[mp.mpf(0)]+[u(d,beta) for d in range(1,cutoff+2)]
    J=data[2]-data[1]
    hs=[((d+1)*data[d+1]+(d-1)*data[d-1]-2*d*data[d])/(2*d*J)
        for d in range(1,cutoff+1)]
    assert abs(hs[0]-1)<mp.mpf("1e-49")
    return J, data[1], hs


for b in ("0.75","2.5","7.0"):
    beta=mp.mpf(b)
    r=beta/3
    finite=[x/y for x,y in zip(ratios(r),ratios(beta))]
    density=[sum(d*finite[d-1]*chars[d-1][i] for d in range(1,cutoff+1))
             for i in range(nodes)]
    assert min(density)>0 and abs(sum(w*a for w,a in zip(haar,density))-1)<mp.mpf("1e-46")
    J, mean, hs=moments(beta)
    errors=[]
    for x in map(mp.mpf,("-1","-0.3","0.4","1")):
        source=local(beta,x)
        finite_integral=sum(w*n*a for w,n,a in zip(haar,density,source))
        expected=z1(beta)/z1(r)*mp.exp((r-beta)*x)
        assert abs(finite_integral/expected-1)<mp.mpf("1e-32")
        normed=[(a-1)/(1-c) for a,c in zip(source,cs)]
        coeff=[sum(w*y*a for w,y,a in zip(haar,row,normed)) for row in chars]
        reconstructed=-J*sum(d*hs[d-1]*coeff[d-1] for d in range(1,cutoff+1))
        errors.append(abs(reconstructed-(x-mean)))
    assert max(errors)<mp.mpf("1e-30")
    print(f"beta={b}, trial x=-1,-.3,.4,1; finite-radius convolution and limiting "
          f"pointwise identity within 1e-30, J={float(J):.10g}")

for beta in map(mp.mpf,(10,50,250,2000)):
    j=u(2,beta)-u(1,beta)
    angular=(2*u(2,beta)-5*u(1,beta)/4-3*u(3,beta)/4)/j
    assert angular>0
    print(f"beta={float(beta):g}: beta^2 J={float(beta**2*j):.8f}, "
          f"beta^2 E(1-cos theta)={float(beta**2*angular):.8f}")
assert abs(beta**2*j-mp.mpf("1.5"))<mp.mpf(".001")
assert abs(beta**2*angular-mp.mpf("2.5"))<mp.mpf(".01")
beta=mp.mpf(".16")
j=u(2,beta)-u(1,beta)
C=beta*mp.exp(2*beta)+beta**2*mp.exp(3*beta)/3
shape=2*C**2*2*mp.mpf("2.289424")**(-15)
print(f"4D beta=.16, period 32, lag 16: uniform normalized-angle covariance bound "
      f"{float(shape):.10g}; mixture-implied plaquette covariance bound {float(shape*j*j):.10g}")
