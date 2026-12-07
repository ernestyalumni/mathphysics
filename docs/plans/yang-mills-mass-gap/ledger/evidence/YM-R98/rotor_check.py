"""Independent rotor quadrature and one-link character-basis transfer/energy comparison."""
import numpy as np
from math import ceil,log,pi

size=32
theta=(np.arange(8192)+0.5)*pi/8192
sin=np.sin(theta)
d=np.arange(1,size+1)
phi=np.sin(d[:,None]*theta)/(d[:,None]*sin)
# SU(2) central model, V=b*tau(U) on the character basis: a tridiagonal multiplier.
# This verifies generator normalization and a magnetic perturbation, independent of
# the many-link conditioning argument. The finite truncation is a numerical check.
b=1/512
potential=np.diag(np.full(size-1,b/2),1)+np.diag(np.full(size-1,b/2),-1)
v,axes=np.linalg.eigh(potential)
ham=np.diag((d*d-1)/2)-potential
target=np.linalg.eigvalsh(ham)[:2]
print("32-mode compact class-function rotor; target energies",*target)
for a in (0.125,0.0625,0.03125,0.015625,0.0078125):
    beta=1/a
    measure=sin**2*np.exp(beta*(np.cos(theta)-1))
    kinetic=(phi@measure)/measure.sum()
    assert abs(kinetic[0]-1)<1e-13
    assert np.all(kinetic[1:]<=np.exp(-(d[1:]-1)/(1+beta))+1e-12)
    mag=(axes*np.exp(a*v/2))@axes.T
    step=(mag*kinetic)@mag.T
    leading=np.linalg.eigvalsh(step)[-2:][::-1]
    energies=(1-leading)/a
    block=ceil(6*(1+beta))
    assert a*b*block<=1/64
    gap=-log(leading[1]/leading[0])/a
    assert gap>=log(2)/(a*block)
    print(f"a={a:.7f} ell={block} (1-lambda)/a={energies[0]:.9g},{energies[1]:.9g} log gap={gap:.9f}")
assert np.max(np.abs(energies-target))<0.02
