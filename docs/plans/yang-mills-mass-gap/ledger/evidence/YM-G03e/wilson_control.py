"""Independent radial Haar and electric-label checks on periodic SU(2)."""
from fractions import Fraction as F
from math import factorial
import mpmath as mp

mp.mp.dps=55


def pair_cov(prob, f, g):
    return sum(prob[d]*prob[e]*(f[d]-f[e])*(g[d]-g[e])
               for d in range(len(prob)) for e in range(d))


def observables(beta, count, nodes):
    # Direct radial quadrature. We omit the character divisor d until the end.
    data = []
    for k in range(nodes):
        theta=(k+mp.mpf("0.5"))*mp.pi/nodes
        x=mp.cos(theta)
        weight=2*mp.exp(beta*x)*mp.sin(theta)/nodes
        O=-beta*x+beta*beta*(1-x*x)/3
        data.append((theta,x,weight,O))
    sectors=[]
    for d in range(1,count+1):
        sums=[mp.mpf(0)]*3
        for theta,x,wt,O in data:
            factor=wt*mp.sin(d*theta)/d
            sums[0]+=factor
            sums[1]+=factor*O
            sums[2]+=factor*x
        z=2*mp.besseli(d,beta)/beta
        u=(d-1)/beta+mp.besseli(d+1,beta)/mp.besseli(d,beta)
        cas=mp.mpf(d*d-1)/3
        assert abs(sums[0]/z-1)<mp.mpf("1e-35")
        assert abs(sums[1]/z+cas)<mp.mpf("1e-31")
        assert abs(sums[2]/z-u)<mp.mpf("1e-31")
        sectors.append((z,cas,u,*sums))
    return sectors


for raw_beta, area in (("1.25",6),("2.5",9),("3.5",12),("3.5",36)):
    beta=mp.mpf(raw_beta)
    sectors=observables(beta,12,96)
    z,cas,u,zrad,Orad,xrad=zip(*sectors)
    def correlations(z,f,g):
        weights=[v**area for v in z]
        probs=[v/sum(weights) for v in weights]
        return [pair_cov(probs,f,f),pair_cov(probs,g,g),pair_cov(probs,f,g)]
    theory=correlations(z,[-v for v in cas],u)
    radial=correlations(zrad,[O/n for O,n in zip(Orad,zrad)],[x/n for x,n in zip(xrad,zrad)])
    assert max(abs(a/b-1) for a,b in zip(radial,theory))<mp.mpf("1e-29")
    assert theory[0]>=beta**2*theory[1] and -theory[2]>=beta*theory[1]>0
    print(f"SU2 beta={raw_beta}, area={area}: Cov(O,O)={float(theory[0]):.10g}, "
          f"Cov(x,x)={float(theory[1]):.10g}, Cov(O,x)={float(theory[2]):.10g}, "
          f"Cov(O,O)/r^area={float(theory[0]/(z[1]/z[0])**area):.9g}")


def bessel_interval(d,n=20):
    term=F(1,2**d*factorial(d))
    total=term
    for j in range(1,n+1):
        term/=4*j*(d+j)
        total+=term
    ratio=F(1,4*(n+1)*(d+n+1))
    return total,total+term*ratio/(1-ratio)


# Certify v.u != 0 without a library value for the Bessel functions at beta=1.
u_bounds=[]
for d in range(1,4):
    lo,hi=bessel_interval(d)
    numlo,numhi=bessel_interval(d+1)
    u_bounds.append((d-1+numlo/hi,d-1+numhi/lo))
v=(5,-8,3)
lo=sum(a*(x if a>0 else y) for a,(x,y) in zip(v,u_bounds))
hi=sum(a*(y if a>0 else x) for a,(x,y) in zip(v,u_bounds))
assert lo>0 or hi<0
assert sum(v)==0 and 5*0-8*1+3*F(8,3)==0
print(f"three-state beta=1 slow overlap lies between {float(lo):+.12f} and {float(hi):+.12f}")

# Actual 4D strong-coupling bound, evaluated without lattice trajectory data.
beta=mp.mpf("0.16")
theta=mp.mpf("2.289424")
k=4*beta/(3*mp.pi)-mp.mpf(3533)*beta**3/(3*10**6)
assert 12*k+k*(theta+1/theta)<1
bound=2*beta**2*(theta**(-15)+theta**(-15))
print(f"4D SU2 period 32, lag 16, beta 0.16: two-temporal-face covariance <= {float(bound):.10g}")

# Six faces of a single closed fundamental cube give an SU(2) sphere partition
# with d^2 multiplicity, by the two-sphere face convolutions. Test the three
# leading coefficients independently of the cubic-lattice surface enumeration.
beta=mp.mpf("0.0001")
d=range(1,8)
z=[2*mp.besseli(i,beta)/beta for i in d]
weights=[i*i*a**6 for i,a in zip(d,z)]
pi=[a/sum(weights) for a in weights]
C=[mp.mpf(i*i-1)/3 for i in d]
u=[(i-1)/beta+mp.besseli(i+1,beta)/mp.besseli(i,beta) for i in d]
scaled=[pair_cov(pi,C,C)/beta**6,pair_cov(pi,u,u)/beta**4,
        -pair_cov(pi,C,u)/beta**5]
assert max(abs(abs(1024*a)-1) for a in scaled)<mp.mpf("1e-8")
print("closed Wilson cube 1024-scaled leading coefficients: "+", ".join(f"{float(1024*x):+.10f}" for x in scaled))
