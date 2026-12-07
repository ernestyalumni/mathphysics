"""Rational verification of the joint space/time contraction and boundary estimate."""
from fractions import Fraction as Q
from itertools import product

epsilon = (1+Q(1,400))/(1-Q(1,400))**3-1
assert epsilon < Q(1,98)
assert epsilon+Q(1,16) < Q(3,40)
assert sum(Q(6)**j / __import__('math').factorial(j) for j in range(20)) > 400
delta = Q(3,40)
row = Q(48,64)/(1-2*delta)
zeta = Q(17,16)
assert row == Q(15,17) and zeta*row == Q(15,16)
assert 2/(1-zeta*row) == 32
print('epsilon upper: less than 1/98; span mismatch below 3/40')
print('time row at most 15/17; combined row at most 15/16; pin constant 32')

# Exhaust the actual map from a 3D spatial link to every other link on each
# incident plaquette. Check the sup-norm displacement used in the boundary tilt.
def move(site,i,s):
    return tuple(x+s if k==i else x for k,x in enumerate(site))
origin=(0,0,0)
for i in range(3):
    neighbors=set()
    for j in (j for j in range(3) if j!=i):
        for x in (origin,move(origin,j,-1)):
            face={(x,i),(move(x,i,1),j),(move(x,j,1),i),(x,j)}
            assert (origin,i) in face
            neighbors.update(face-{(origin,i)})
    assert len(neighbors)==12
    assert max(max(map(abs,p)) for p,_ in neighbors)==1
print('all 36 oriented spatial neighbor displacements checked')

# The bound applies for every block length; these short rational rows check
# time offsets and pin distances directly with a weight below 2^(1/span).
for span in range(1,13):
    theta=Q(1)+Q(1,2*span)
    assert theta**span<=2
    for width in (span+1,3*span+2,7*span+3):
        hbeta=Q(1,64*span)
        for j in range(1,width):
            temporal=theta**(-j)+theta**(j-width)
            for depth in (1,2,4):
                B=32*(temporal+zeta**(-depth))
                direct=delta**(j//span)+delta**((width-j)//span)
                accumulated=Q(0)
                for s in range(1,width):
                    nb=32*(theta**(-s)+theta**(s-width)+zeta**(1-depth))
                    accumulated += 12*hbeta*delta**(abs(s-j)//span)*nb
                assert direct+accumulated<=B
print('finite-strip space/time supersolution checked over 12 spans and three side depths')
