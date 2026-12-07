"""Exact four-time check on a synthetic two-channel correlation with a vacuum offset."""
from fractions import Fraction as F

def quadratic(t, v):
    return (v[0]+2*v[1])**2*F(1,3)**t + (2*v[0]-v[1])**2*F(4,5)**t

v = (F(-1,3), F(3,7))
for s in (0, 1, 2):
    for q in (F(1,2), F(3,4)):
        a = (q,-(2*q+1),q+2,-1)
        original = sum(a[k]*quadratic(s+k,v) for k in range(4))
        offset = F(123456789,7)
        shifted = sum(a[k]*(quadratic(s+k,v)+offset) for k in range(4))
        spectral = sum(w*x**s*(1-x)**2*(q-x) for w,x in (
            ((v[0]+2*v[1])**2,F(1,3)), ((2*v[0]-v[1])**2,F(4,5))))
        assert original == shifted == spectral
print("Six exact synthetic four-time contractions agree with their spectral forms and survive a common offset.")
