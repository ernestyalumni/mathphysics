"""C7. One-step Wilson quadratic signs by integer continued fractions."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb
from pathlib import Path
from hashlib import sha256
import sys

D = 10**30
S = 10**18
GRID = (2500,5450,10000,20000,23898,40000,80000,160000,320000,
        640000,1280000,2560000)
# Numerators in units of 1/16 for constant, U,V,W,Y.
SHIFTS = ((2,56,-12,-36,-4), (0,4,-1,-3,0),
          (2,104,-24,-72,-4), (2,40,-8,-24,-4))
assert __debug__


@lru_cache(maxsize=None)
def floor_ratios(t):
    """U_k=I_(k+1)/I_k. Start with [0,1], round outward at each step."""
    a, b = t.as_integer_ratio()
    scale = D*10**40
    lo, hi = 0, scale
    out = {}
    for j in range(449 if t > 64 else 199, 0, -1):
        num = a*scale**2
        den = 2*(j+1)*b*scale
        lo, hi = num//(den+a*hi), -(-num//(den+a*lo))
        if j < 3:
            l, u = lo*D//scale, hi*D//scale
            assert l == u and 0 < l < D-1, (t,j,l,u)
            out[j] = l
    return out[1], out[2]


def values(x,w):
    return (Q(1), *(v/(1-v) for v in (x**4, x*x, x**3*w, w**4)))


def intervals(left, right):
    x, w = (Q(a,D) for a in floor_ratios(left))
    X, W = (Q(a+1,D) for a in floor_ratios(right))
    assert 0 < x < X < 1 and 0 < w < W < 1
    lo, hi = values(x,w), values(X,W)
    lower = [sum(u*(lo[k] if u>=0 else hi[k])
                 for k,u in enumerate(row))/16 for row in SHIFTS]
    upper = [sum(u*(hi[k] if u>=0 else lo[k])
                 for k,u in enumerate(row))/16 for row in SHIFTS]
    return (x,w,X,W), list(zip(lower,upper))


def upper_derivative(inputs, left, right):
    x,w,X,W = inputs
    dx = max(0,1-X*X-3*X/left)
    dw = max(0,1-W*W-5*W/left)
    DX = 1-x*x-3*x/right
    return (14*X**3*DX/(1-X**4)**2 - 3*x*dx/(2*(1-x*x)**2)
            - 9*x*x*(3*w*dx+x*dw)/(4*(1-x**3*w)**2)
            - w**3*dw/(1-w**4)**2)


def cell(left,right,depth=0):
    inputs, bounds = intervals(left,right)
    (low,high),_,_,(top,_) = bounds
    tag = 'X'
    if top>0:
        if low>0:
            tag = 'A'
        elif high<0:
            tag = 'B'
        elif upper_derivative(inputs,left,right)<0:
            tag = 'D'
    if tag=='X' and depth<24:
        mid = (left+right)/2
        yield from cell(left, mid, depth+1)
        yield from cell(mid, right, depth+1)
    else:
        yield ('I',*left.as_integer_ratio(),*right.as_integer_ratio(),tag,
               *floor_ratios(left),*floor_ratios(right))


def coefficients(j):
    """Homogenize P/(1-x) exactly after synthetic division."""
    p = (1,0,-12,0,39,-37,0,12,0,-3)
    assert sum(p)==0
    A, B = 24+5*j,29+5*j
    q = [sum(p[:k+1]) for k in range(9)]
    # (A+B*y)^k * (1+y)^(8-k) * 64^(8-k)
    row = [0]*9
    for k,v in enumerate(q):
        for a in range(k+1):
            for b in range(9-k):
                row[a+b] += (v*comb(k,a)*A**(k-a)*B**a*comb(8-k,b)
                             *64**(8-k))
    return row


def report_scalar():
    v, u = Q(263,100), Q(8,3)
    r = 1+Q(5,3)*Q(63,64)*(1-Q(25,24*64**2))
    a = Q(1,2)-Q(9,4)/(2+u)-Q(1,4)/(4*u-4)+Q(14,12*42**2)
    h = (Q(3,8)-Q(3,2)/(2+v)-Q(1,4)/(4*v-4)
         -(1+Q(3,2)*(2+u)+(u-1))/(12*42**2))
    return r,a,h


def floor_scaled(low,high):
    assert low <= high and (low*S)//1==(high*S)//1, (low,high)
    return (low*S)//1


def rows():
    for j in range(8):
        yield ('P',j,*coefficients(j))
    yield ('S',*(k for a in report_scalar() for k in a.as_integer_ratio()))
    for n in GRID:
        t = Q(n,10000)
        (x,_,X,_), vals = intervals(t,t)
        c = (((1-X**4)/8)**2,((1-x**4)/8)**2)
        scaled = []
        for val in vals:
            prod = [a*b for a in val for b in c]
            scaled.append((min(prod),max(prod)))
        yield ('G',n,*floor_ratios(t),
               *(floor_scaled(*pair) for pair in vals+scaled))
    for i in range(6):
        yield from cell(Q(1<<i),Q(2<<i))
    for tag,k in (('m',2),('a',0)):
        def sign_at(v):
            t = Q(v,S)
            a,b = intervals(t,t)[1][k]
            assert a>0 or b<0
            return ('R',tag,v,*floor_ratios(t),1 if a>0 else -1)
        lo,hi = S,64*S
        assert sign_at(lo)[-1]==1 and sign_at(hi)[-1]==-1
        yield sign_at(lo)
        yield sign_at(hi)
        while hi-lo>1:
            m = (lo+hi)//2
            row = sign_at(m)
            yield row
            if row[-1]==1:
                lo = m
            else:
                hi = m


def verify(folder):
    from collections import Counter
    a = (folder/'producer.txt').read_bytes()
    b = (folder/'independent.txt').read_bytes()
    assert a==b
    r = (folder.parent/'radial'/'producer.txt').read_bytes()
    assert sha256(r).hexdigest() == (
        'f49c94ac68df461617c356affe5c0b76752c4ce104c7332a905817ac50f3baad')
    old = {(int(ns),int(j)):int(floor)
           for line in r.decode().splitlines() if line.startswith('h ')
           for _,ns,j,floor,_ in [line.split()]}
    records = [row.split() for row in a.decode().splitlines()]
    assert records==[list(map(str,row)) for row in rows()]
    points = {}
    intervals_seen = Counter()
    last = Q(1)
    roots = {'m':[0,65*S],'a':[0,65*S]}
    poly = []
    for row in records:
        if row[0]=='I':
            x,y = Q(int(row[1]),int(row[2])), Q(int(row[3]),int(row[4]))
            assert x==last and x<y
            last = y
            intervals_seen[row[5]] += 1
        elif row[0]=='P':
            poly.extend(map(int,row[2:]))
        elif row[0]=='G':
            n,x,w,*v = map(int,row[1:])
            assert x//10**6==old[n,1] and w//10**6==old[n,2]
            points[n]=v
            print('grid',n,'a b m h',*v[:4],'scaled',*v[4:])
        elif row[0]=='R':
            tag,k,sgn = row[1],int(row[2]),int(row[-1])
            bracket = roots[tag]
            if sgn==1:
                bracket[0]=max(bracket[0],k)
            else:
                bracket[1]=min(bracket[1],k)
    assert last==64 and len(points)==12
    assert all(hi==lo+1 for lo,hi in roots.values())
    v,a,h = report_scalar()
    assert all(SHIFTS[2][j]==SHIFTS[0][j]+12*SHIFTS[1][j] for j in range(5))
    assert all(SHIFTS[3][j]==SHIFTS[0][j]-4*SHIFTS[1][j] for j in range(5))
    assert all(sum(r*s for r,s in zip(row,values(Q(0),Q(0))))==2
               for row in SHIFTS[::2]+SHIFTS[3:])
    # Reciprocal terms at large t with kappa*t=3/2 and L2*t=4.
    limit = (0,Q(1,6),Q(1,3),Q(1,7),Q(1,10))
    assert [sum(x*y for x,y in zip(row,limit))/16 for row in SHIFTS] == [
        Q(-11,840),Q(-1,168),Q(-71,840),Q(9,840)]
    x = Q(3,8)
    small = (26*x*x < 3*(1+x*x)**2 and Q(1,8)>Q(3,4)*x*x/(1-x*x)
             and Q(floor_ratios(Q(1))[0]+1,D)<x)
    w = Q(floor_ratios(Q(256))[1],D)
    omitted = Q(points[2560000][0],S)+Q(1,8)+w**4/(4*(1-w**4))
    print('records',len(records),'tags',sorted(Counter(r[0] for r in records).items()))
    print('cells',sorted(intervals_seen.items()),'largest polynomial coefficient',
          max(poly),'tail',v,a,h)
    print('root units',S,roots,'omitted lower positive',omitted>0)
    pred = [max(poly)<0 and v>Q(263,100) and a<0<h and small,
            not intervals_seen['X'] and points[10000][0]>0>points[640000][0],
            S<roots['m'][0]<2*S<roots['a'][0]<4*S,
            not intervals_seen['X'] and all(v[3]>0 for v in points.values()),
            points[23898][2]<0,
            points[2500][2]>0 and omitted>0 and all(v[1]<0 for v in points.values())]
    print('predictions',*(int(x) for x in pred))


if __name__=='__main__':
    if sys.argv[1:] == ['create']:
        for row in rows():
            print(*row)
    else:
        assert len(sys.argv)==3 and sys.argv[1]=='verify'
        verify(Path(sys.argv[2]).resolve())
