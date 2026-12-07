"""Independent Fourier quadrature along the four-coordinate diagonal."""
import numpy as np


def mixed_diagonal(t, order):
    z,w=np.polynomial.legendre.leggauss(order)
    k=(z+1)*np.pi/2
    w=w/2
    h=4*np.sin(k/2)**2
    a=h[:,None,None]+h[None,:,None]+h[None,None,:]
    # Perform the signed k0,k1,k2 integrations inside the positive orthant.
    first=np.cos((t+1)*k)-np.cos(t*k)
    second=np.cos((t-1)*k)-np.cos(t*k)
    third=np.cos(t*k)
    numerator=(w*first)[:,None,None]*(w*second)[None,:,None]*(w*third)[None,None,:]
    return float(np.sum(numerator*np.exp(-2*t*np.arcsinh(np.sqrt(a)/2))/np.sqrt(a*(a+4))))


for t in [1,2,4,8,16,32]:
    g=mixed_diagonal(t,90)
    independent=mixed_diagonal(t,65)
    length=2*t
    ratio=24*g*g*np.pi**4*length**8/6
    assert abs(g-independent)<1e-8/t**3
    print(f'displacement ({t},{t},{t},{t}): mixed kernel {g:+.12e}, scalar coefficient/free limit {ratio:.9f}')
assert abs(ratio-1)<.003
