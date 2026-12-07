"""Exact angular and compact Haar checks for the fixed-collar Wilson loop."""
from fractions import Fraction as F
from itertools import product
from math import factorial

from native_matching import haar_moment


def quaternion_mul(left, right):
    a,b,c,d = left
    e,f,g,h = right
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def inverse(q):
    return (q[0], -q[1], -q[2], -q[3])


def multiplier(x, dim):
    if dim == 1:
        return F(1)
    prev, now = F(1), 2*x
    for _ in range(2, dim):
        prev, now = now, 2*x*now-prev
    return now/dim


def angular_identity():
    identity = (1,0,0,0)
    roots = [(F(3,5), F(4,5)), (F(-5,13), F(12,13)),
             (F(8,17), F(15,17)), (F(-7,25), F(24,25))]
    frames = [(F(3,5),F(4,5),0,0), (0,0,1,0),
              (0,0,0,1), (F(3,5),0,0,F(4,5))]
    signs = [1, -1, 1, 1]
    deterministic = identity
    choices = []
    for (x,y),frame,sign in zip(roots,frames,signs):
        # The six signed coordinate axes have the same moments through degree
        # three as uniform S². Each test below has degree at most three per link.
        assert x*x+y*y==1
        row = []
        for axis,orient in product(range(3),(-1,1)):
            imag = tuple(orient*y if d==axis else F(0) for d in range(3))
            q = quaternion_mul(frame,(x,*imag))
            row.append(q if sign>0 else inverse(q))
        choices.append(row)
        deterministic = quaternion_mul(deterministic,frame if sign>0 else inverse(frame))
    values = {d:F(0) for d in range(2,5)}
    left = (F(4,5),F(3,5),0,0)
    right = (F(5,13),F(12,13),0,0)
    def separated(transport):
        return quaternion_mul(quaternion_mul(left,transport),
                              quaternion_mul(right,inverse(transport)))[0]
    singlet = left[0]*right[0]
    separated_sum = F(0)
    for links in product(*choices):
        hol = identity
        for link in links:
            hol = quaternion_mul(hol,link)
        separated_sum += separated(hol)
        for d in values:
            values[d] += multiplier(hol[0],d)
    for d,actual in values.items():
        predicted = multiplier(deterministic[0],d)
        for x,_ in roots:
            predicted *= multiplier(x,d)
        assert actual/6**4 == predicted and predicted != 0
        print('noncommuting latitude product; dimension', d, 'mean', predicted)

    adjoint = separated(deterministic)-singlet
    for x,_ in roots:
        adjoint *= multiplier(x,3)
    assert adjoint and singlet and separated_sum/6**4 == singlet + adjoint
    print('separated return-line direct mean; singlet + adjoint',singlet,adjoint)


def contact_control():
    # S² signed axes integrate the linear and quadratic angular moments exactly.
    spectator = (F(5,13),0,F(12,13),0)
    x,y = F(-3,5),F(4,5)
    pivots = []
    for axis,sign in product(range(3),(-1,1)):
        matrix=(x,*(sign*y if j==axis else F(0) for j in range(3)))
        numerator=matrix[0]*spectator[0]-quaternion_mul(matrix,spectator)[0]
        pivots.append(numerator/(y*F(12,13)))
    assert sum(pivots)==0 and sum(t*t for t in pivots)/6==F(1,3)
    print('contact reading first two angular moments: 0, 1/3')


def single_link_response():
    def moments(t):
        n=80
        tail=t**(n+1)/factorial(n+1)/(1-t/(n+2))
        integrals=[sum(haar_moment(k+j,1)*t**k/factorial(k) for k in range(n+1))
                   for j in range(3)]
        return [(a/(integrals[0]+tail),(a+tail)/integrals[0]) for a in integrals]

    for t in map(F,[0,1,4,6,9,12]):
        _,(rho_lo,rho_hi),(m2_lo,m2_hi)=moments(t)
        assert 0 <= t*(m2_lo-rho_hi**2)
        assert t*(m2_hi-rho_lo**2) <= 1-rho_hi
    # At b=1 in a fixed nontrivial exterior the four used strengths are 6,4,1,4.
    # Compare the midpoint score to a separate Bernoulli bound.
    strengths = list(map(F,[6,4,1,4]))
    means,deriv = [],[]
    for t in strengths:
        _,(lo,hi),(_,upper2)=moments(t)
        means.append(hi)
        deriv.append(t*(upper2-lo**2))
    def multiply(values):
        result=F(1)
        for val in values:
            result*=val
        return result
    slope=sum(d*multiply(means[:i]+means[i+1:]) for i,d in enumerate(deriv))
    assert 0 < slope < 1 and multiply(means)*moments(F(0))[1][1] == 0
    print('four-link SU2 projected score upper at b=1',float(slope))


def angular_bounds():
    for x in (F(j,25) for j in range(-25,26)):
        for dim in range(2,41):
            a=abs(multiplier(x,dim))
            assert a <= 1-F(2,3)*(1-abs(x))
            assert a*a*dim**2*(1-x*x) <= 1
    print('two character bounds on all 1,989 rational samples: pass')


if __name__ == '__main__':
    angular_identity()
    contact_control()
    single_link_response()
    angular_bounds()
    print('PASS')
