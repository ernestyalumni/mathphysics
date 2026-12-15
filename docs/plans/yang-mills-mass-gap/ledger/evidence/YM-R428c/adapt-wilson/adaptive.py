"""Time-dependent vacuum and full trace bounds with exact marked-bond tails."""
from fractions import Fraction as Q
from itertools import product
from math import comb, isqrt
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parent.parent/"wilson"
sys.path.insert(0, str(BASE))
from bounds import bound, h, GRID, bracket

MILLI = (0,100,250,300,352,395,450,500,523,545,550,575,600,625,650,675,700,750)
PERIODS = (2,4,8,16,32,64,128,256)
CAPS = range(1,9)
TARGETS = (4,6,8)
ROOT = 10**18


def ceiling(x, t):
    return -(-x.numerator*t//x.denominator)


def up_root(x):
    n = isqrt((x.numerator*ROOT**2)//x.denominator)
    if n*n*x.denominator < x.numerator*ROOT**2:
        n += 1
    assert n*n*x.denominator >= x.numerator*ROOT**2
    assert n == 0 or (n-1)**2*x.denominator < x.numerator*ROOT**2
    return Q(n, ROOT)


def marked_return(L, x):
    # Signed Green-function insertion at the endpoints of one bond.
    if x == 0:
        return Q(0)
    coord = (2, -2) if L == 2 else (2, 0, -2, 0)
    d = 1+5*x*x
    g = sum(1/(d-x*sum(v)) for v in product(coord, repeat=3))/L**3
    near = (d*g-1)/(6*x)
    response = (1-x)*(g+near)
    v = x*(response-1)/(1+x)
    assert v >= 0
    return v


def depth(y, B0, w, p, digits):
    # Solve the comparison by a monotone search on 0..64.
    target = Q(1, p*10**digits)-y
    if target < 0:
        return -1
    if B0 <= target:
        return 0
    r = target/B0
    def passes(j):
        return w.numerator**(2*j)*r.denominator <= w.denominator**(2*j)*r.numerator
    if not passes(64):
        return -1
    lo, hi = 0, 64
    while hi-lo > 1:
        mid = (lo+hi)//2
        if passes(mid):
            hi = mid
        else:
            lo = mid
    assert passes(hi) and not passes(hi-1)
    return hi


def fixture(L, m, old):
    b = Q(m,1000)
    q = bound(L,m)
    x, r, F0 = h(b), h(4*b), q.total.sectors[0]
    Z, M = 1+q.total.F, q.D1/2
    if m in GRID:
        assert old[L,m] == (bracket(2*M)[0], bracket(F0)[0])
    v = marked_return(L, x)
    w = up_root(M)
    B0 = r*r*F0/(1-w)**2 if w < 1 else None
    assert w >= 0 and v >= 0
    yield ("input",L,m,M.numerator,M.denominator,F0.numerator,F0.denominator)
    yield ("base",L,m,int(v*10**25),int(Z*10**25),int(w*ROOT))
    for K in CAPS:
        y = (3*L**3)*Z*comb(K+4,3)*v**(K+1)
        yield ("tail",L,m,K,ceiling(y,10**25))
        for p in PERIODS:
            excited = w**p
            for a in TARGETS:
                eligible = w < 1 and v < 1 and y < 1
                j = depth(y,B0,w,p,a) if eligible else -1
                loss = Q(1)
                if j >= 0:
                    vac = p*(y+B0*w**(2*j))
                    assert 0 <= vac <= Q(1,10**a)
                    assert j == 0 or p*(y+B0*w**(2*j-2)) > Q(1,10**a)
                    loss = min(Q(1),vac+excited)
                yield ("case",L,m,K,p,a,j,ceiling(loss,10**15),
                       int(90*excited < 1),int(160*excited < 1))


def run(folder, prior):
    old = {}
    for line in prior.read_text().splitlines():
        if line.startswith("row "):
            r = list(map(int,line.split()[1:]))
            old[r[0],r[1]] = r[13],r[4]
    with (folder/"input.txt").open("w") as p, (folder/"producer.txt").open("w") as f:
        for L,m in product((2,4),MILLI):
            for tag,*v in fixture(L,m,old):
                if tag == "input":
                    print(*v,file=p,flush=True)
                else:
                    print(tag,*v,file=f)


def read(path):
    table = {}
    n = dict(base=2,tail=3,case=5)
    for line in path.read_text().splitlines():
        tag,*xs = line.split()
        data = tuple(map(int,xs))
        key = (tag,)+data[:n[tag]]
        assert key not in table
        table[key] = data[n[tag]:]
    return table


def check(a,b):
    if set(a) != set(b) or len(a) != 36*(1+8+8*8*3):
        raise ValueError("grid")
    for k in a:
        if a[k] != b[k]:
            raise ValueError(("disagree",k,a[k],b[k]))


def verify(folder):
    a = read(folder/"producer.txt")
    b = read(folder/"independent.txt")
    check(a,b)
    print("matched",len(a),"including all tail and depth decisions")
    # Drop one of the two arc directions at a marked L=2 bond.
    # Half the aggregate trace derivative per edge is the same-arc entry.
    L,m = 2,352
    d = bound(L,m)
    E = 3*L**3
    diag = d.total.H/(4*E*(d.total.F+1))
    k0 = ("base",L,m)
    wrong = {
        "one direction": (k0, (int(diag*10**25),*a[k0][1:])),
        "binomial": (("tail",4,545,4),
                     (ceiling(3*4**3*(1+bound(4,545).total.F)*comb(7,3)*
                              marked_return(4,h(Q(545,1000)))**5,10**25),)),
        "period": (("case",4,545,5,2,4),a["case",4,545,5,4,4])
    }
    for name,(key,val) in wrong.items():
        try:
            check({**a,key:val}, b)
        except ValueError:
            print("rejected",name)
        else:
            raise AssertionError(("undetected",name))
    def cell(L,m,K,p,t=6):
        return a["case",L,m,K,p,t]
    def best(L,m,p,t):
        return next(((K,*cell(L,m,K,p,t)[:2]) for K in CAPS if cell(L,m,K,p,t)[0]>=0),
                    (-1,-1,10**15))
    with (folder/"selected.txt").open("w") as f:
        for L,m,p,t in product((2,4),MILLI,PERIODS,TARGETS):
            K,j,err = best(L,m,p,t)
            print(L,m,p,t,K,j,err,*cell(L,m,1,p,t)[2:],file=f)
    print("G1",any(0 <= cell(4,545,K,64)[0] <= 6 for K in range(1,6)))
    print("G2",cell(4,545,3,64)[0] == -1)
    print("G3",cell(4,600,1,2)[2]==0 and cell(4,600,1,8)[2]==1)
    print("G4",cell(2,352,5,64)[0] == -1)
    # For G5 check the unrounded target also at the deepest iterate.
    g = bound(4,545)
    w = up_root(g.D1/2)
    r = h(Q(4*545,1000))
    B0 = r*r*g.total.sectors[0]/(1-w)**2
    v = marked_return(4,h(Q(545,1000)))
    yes = []
    for K in range(1,7):
        y = 192*(1+g.total.F)*comb(K+4,3)*v**(K+1)
        yes.append(8*(y+B0*w**128)+w**8 < Q(1,10**6))
    print("G5",w**2 > Q(1,10**6) and any(yes))
    for L,m in [(2,352),(4,523),(4,545),(4,600),(4,650),(4,700)]:
        print("fixture",L,m,"v Z w",*a["base",L,m])
        print("tails",*(a["tail",L,m,K][0] for K in CAPS))
        for p in (2,4,8,16,32,64,128,256):
            print("period",p,*best(L,m,p,6),*cell(L,m,1,p)[2:])


if __name__ == "__main__":
    assert __debug__
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    if sys.argv[1] == "create":
        run(Path(sys.argv[2]),Path(sys.argv[3]))
    elif sys.argv[1] == "verify":
        verify(Path(sys.argv[2]))
    else:
        raise ValueError("choose create or verify")
