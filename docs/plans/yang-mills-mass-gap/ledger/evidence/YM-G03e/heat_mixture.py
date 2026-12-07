"""Radial boundary limits, heat-mixture moment checks and compact-torus sharpness."""
from math import comb
import mpmath as mp

mp.mp.dps=70


def regular(nu,x):
    # Regular Frobenius solution of f''+3f'/r-(1+(nu²-1)/r²)f=0.
    term=mp.mpf(1)
    total=term
    for k in range(1,320):
        term*=x*x/(4*k*(k+nu))
        total+=term
        if term<mp.eps*total:
            break
    return x**(nu-1)*total


def v(c,beta):
    nu=mp.sqrt(1+3*c)
    return (nu-1)/beta+mp.besseli(nu+1,beta)/mp.besseli(nu,beta)-mp.besseli(2,beta)/mp.besseli(1,beta)


def rclock(c,inner,outer):
    nu=mp.sqrt(1+3*c)
    return regular(nu,inner)*regular(1,outer)/(regular(nu,outer)*regular(1,inner))


def moment_test(beta):
    cutoff=13
    vals=[v(c,beta) for c in range(cutoff+2)]
    moments=[(vals[n+1]-vals[n])/vals[1] for n in range(cutoff+1)]
    assert abs(moments[0]-1)<mp.mpf("1e-60")
    # Hausdorff inequalities E[Y^n(1-Y)^j]>=0 on the normalized time law.
    for n in range(cutoff+1):
        for j in range(cutoff+1-n):
            x=sum((-1)**k*comb(j,k)*moments[n+k] for k in range(j+1))
            assert x>=0
    r=beta*(1-mp.mpf("1e-18"))
    p=[rclock(c,r,beta) for c in range(cutoff+2)]
    observed=[(p[n]-p[n+1])/(1-p[1]) for n in range(cutoff+1)]
    assert max(abs(a-b) for a,b in zip(moments,observed))<mp.mpf("1e-15")
    for c in map(mp.mpf,("0.2","1","2.3","17.25")):
        nu=mp.sqrt(1+3*c)
        x=mp.besseli(nu,r)*mp.besseli(1,beta)/(mp.besseli(nu,beta)*mp.besseli(1,r))
        assert abs(rclock(c,r,beta)-x)<mp.mpf("1e-60")
    print(f"beta={float(beta):g}, 14 normalized moments and 105 Hausdorff checks; "
          f"E(1-Y)={float(1-moments[1]):.9g}")
    return vals[1]


def variance(mass,x):
    return sum(mass[i]*mass[j]*(x[i]-x[j])**2 for i in range(len(x)) for j in range(i))


for beta in map(mp.mpf,("0.6","2.5","7")):
    J=moment_test(beta)
    d=range(1,18)
    C=[mp.mpf(i*i-1)/3 for i in d]
    U=[v(c,beta) for c in C]
    assert all(0<U[i+1]-U[i]<=J*(C[i+1]-C[i])+mp.eps*10 for i in range(len(C)-1))
    z=[mp.besseli(i,beta)/mp.besseli(1,beta) for i in d]
    for area in (6,24,72):
        mass=[x**area for x in z]
        mass=[x/sum(mass) for x in mass]
        ratio=J**2*variance(mass,C)/variance(mass,U)
        assert ratio>=1-mp.mpf("1e-58")
        print(f"  torus area {area}: J^2 Var(C)/Var(u)={float(ratio):.13f}")
        s=1/mp.sqrt(beta)
        mgf=sum(m*mp.sinh(i*s)/(i*mp.sinh(s)) for i,m in zip(d,mass))
        assert mgf<=mp.exp(beta*(mp.cosh(s)-1))
beta=mp.mpf(2000)
time=2-v(2,beta)/v(1,beta)
assert abs(beta**2*time-mp.mpf("1.5"))<mp.mpf(".003")
bound=(120*(mp.exp(mp.cosh(1)-1)-1)+4)/9
print(f"beta=2000: beta^2 E(1-Y)={float(beta**2*time):.9f}")
print(f"universal 4D E(C_e^2)/beta^2 bound for beta>=1 = {float(bound):.9f}")
