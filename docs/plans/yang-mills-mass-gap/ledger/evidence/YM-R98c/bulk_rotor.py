"""Free compact rotor plaquette and an interacting gauge-projected temporal control."""
import math
import numpy as np


def exact_class_integral(time, B):
    # Gauss-Chebyshev quadrature of probability Haar on SU(2); evaluate the
    # continuous heat density through irreducible 40 and select its vector mode.
    n=96
    theta=np.arange(1,n+1)*math.pi/(n+1)
    w=2*np.sin(theta)**2/(n+1)
    heat=np.zeros(n)
    for d in range(1,41):
        heat+=d*math.exp(-time*(d*d-1)/(2*B))*np.sin(d*theta)/np.sin(theta)
    assert abs(w@heat-1)<2e-14
    return w@(heat*np.cos(theta))


def binary_control():
    # A square with 4 links, 4 vertex gauge transformations and one independent
    # Wilson plaquette. Compare all 16 unprojected states, compressed to the
    # two gauge orbits, with the exact continuous-time physical Hamiltonian.
    k,b=0.7,0.23
    bits=np.array([int(x).bit_count()%2 for x in range(16)])
    trace=1-2*bits
    states=np.arange(16)
    H=np.diag(-b*trace).astype(float)
    for i in range(4):
        H[states,states^(1<<i)]-=k
    iso=np.stack([(bits==j)/math.sqrt(8) for j in (0,1)],axis=1)
    vals=np.linalg.eigvalsh(iso.T@H@iso)
    gap=vals[1]-vals[0]
    assert abs(gap-2*math.hypot(4*k,b))<5e-14
    errors=[]
    for h in [1/4,1/8,1/16,1/32,1/64]:
        kinetic=np.ones((16,16))
        for i in range(4):
            matches=(states[:,None]&(1<<i))==(states[None,:]&(1<<i))
            kinetic*=np.where(matches,math.cosh(k*h),math.sinh(k*h))
        mag=np.exp(h*b*trace/2)
        step=(mag[:,None]*kinetic)*mag[None,:]
        a,c=np.linalg.eigvalsh(iso.T@step@iso)
        errors.append(abs(math.log(c/a)/h-gap))
        assert np.max(abs(iso.T@iso-np.eye(2)))<1e-14
    assert all(errors[i+1]<0.27*errors[i] for i in range(4))
    print(f'interacting projected binary square: Hamiltonian gap {gap:.10f}, temporal approximation errors from {errors[0]:.4g} to {errors[-1]:.4g}')


if __name__=='__main__':
    for b in (0.5,1.,2.):
        for t in (0.2,0.7,1.5):
            r=exact_class_integral(t,b)
            # Four distinct independent spatial link paths enter one fundamental
            # plaquette. Under independent Haar starts, its squared trace mean is 1/4.
            assert abs(r**4/4-math.exp(-6*t/b)/4)<2e-14
    print('nine compact free-link heat integrals recover plaquette covariance exp(-6t/B)/4')
    binary_control()
