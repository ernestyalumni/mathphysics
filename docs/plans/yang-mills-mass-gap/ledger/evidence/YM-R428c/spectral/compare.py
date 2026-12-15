"""Directed evaluation of four-link cost, spectral and electric bounds."""
from fractions import Fraction as Q
from pathlib import Path
import sys

U = 10**45
T = 10**24
POINTS = ((4,20400),(6,22700),(8,23700),(16,26000),(32,30000),(64,40000),
          (6,23898),(8,24734),(2,0),(2,3520),(2,5450),(2,6000),(2,10000),
          (2,23898),(16,40000),(64,60000),(128,80000))
BUDGETS = ((360,1000),(10**6,10**6),(10**10,10**9))
K = range(57)


def take(path):
    rows = {}
    for line in path.read_text().splitlines():
        key,*numbers = line.split()
        assert key in ("row","sel")
        fields = tuple(map(int,numbers))
        assert len(fields) == (11 if key=="row" else 6)
        index = (key,*fields[:3])
        assert index not in rows
        rows[index] = fields[3:]
    assert len(rows) == len(POINTS)*(len(K)+len(BUDGETS))
    return rows


def read_prior(path):
    a = take(path/"producer.txt")
    assert a == take(path/"independent.txt")
    return a


def bounds(p,n,k,raw,*,n_power=3):
    h,u,v,z = raw
    assert min(h,u,v,z) >= 0 and max(v,h)<=U and z>=U
    e = 24*p**3
    # Keep w as a ratio of integers. On the g grid g=s/U^2.
    r = ((k+1)*(k+2)*(2*k+3)//6-1) if n else 0
    s = z*(u+r)
    d = U*U
    power = n_power if p==2 else 4
    electric = Q(e*u*v**4,U**5)
    mass = p*Q(e*u*v**power,U**(power+1))
    if s>=d:
        return (None,None,None,None,mass,electric)
    wden = (d-s)**5
    wnum = min(wden,(d+s)**5-d**5 + v*(d**5//U))
    def tau(m):
        return Q(u*wnum**m + r*wden**m,U*wden**m)
    t = tau(4)
    # Two times the short box and the long box have equal face counts.
    delta = 2*p*e*(t+(t if p>2 else tau(n_power)))
    err = 3*e*t
    G = 2*p*err/(1-6*err) if 6*err < 1 else None
    return (delta,3*err,2*err,G,mass,electric)


def ceil(value):
    return -1 if value is None else -(-T*value.numerator//value.denominator)


def dimension(k):
    return (k+1)*(k+2)*(2*k+3)//6 if k>=0 else -1


def produce(folder):
    old = read_prior(folder.parent/"all-spin")
    with (folder/"input.txt").open("w") as f, (folder/"producer.txt").open("w") as out:
        for p,n in POINTS:
            cells = {}
            for k in K:
                v = old["row",p,n,k]
                print(p,n,k,*v[:4],file=f)
                cell = bounds(p,n,k,v[:4])
                fields = tuple(map(ceil,cell))
                assert fields[0]<=v[-1]
                if fields[0]<0:
                    assert v[-1]==-1
                cells[k] = cell
                print("row",p,n,k,*fields,file=out)
            for a,d in BUDGETS:
                choices = []
                for i,b in ((0,a),(3,d),(4,d)):
                    available = [k for k in K if cells[k][i] is not None
                                 and cells[k][i].numerator*b <= cells[k][i].denominator]
                    choices.append(min(available,default=-1))
                assert 0<=choices[0]<=old["sel",p,n,a][-1]
                print("sel",p,n,a,d,*choices,file=out)


def parse(path):
    records = {}
    for line in path.read_text().splitlines():
        tag,*f = line.split()
        a = tuple(map(int,f))
        assert tag in ("row","sel")
        assert len(a)==(9 if tag=="row" else 7)
        key = (tag,*a[:3])
        assert key not in records
        records[key] = a[3:]
    return records


def same(a,b):
    expected = {("row",p,n,k) for p,n in POINTS for k in K}
    expected.update(("sel",p,n,x) for p,n in POINTS for x,_ in BUDGETS)
    if set(a)!=expected or set(b)!=expected:
        raise ValueError("record keys")
    for k,row in a.items():
        if b[k]!=row:
            raise ValueError((k,row,b[k]))


def verify(folder):
    a,b = (parse(folder/name) for name in ("producer.txt","independent.txt"))
    old = read_prior(folder.parent/"all-spin")
    same(a,b)
    print("matched",len(a))
    def sel(p,n,i=0):
        d,j,g,u = a["sel",p,n,BUDGETS[i][0]]
        assert d==BUDGETS[i][1]
        return j,g,u
    r = ("row",2,5450,4)
    s = ("row",6,23898,9)
    row = a[s]
    x = bounds(6,23898,9,old[s][:4])
    faults = (
        ("short-axis",r,tuple(map(ceil,bounds(2,5450,4,old[r][:4],n_power=4)))),
        ("cube-signs",s,(row[0],row[2],row[1],*row[3:])),
        ("period",s,(*row[:4],ceil(x[4]/6),row[-1])))
    for name,key,val in faults:
        try:
            same({**a,key:val},b)
        except ValueError:
            print("rejected",name)
        else:
            raise AssertionError(name)
    def fails(index,d):
        v = a["row",6,23898,5][index]
        # Test the exact expression, separately from its printed ceiling.
        r = bounds(6,23898,5,old["row",6,23898,5][:4])[index]
        assert v==ceil(r)
        return r is None or d*r>1
    print("I1",0<=sel(6,23898)[0]<=8 and fails(0,360))
    print("I2",0<=sel(6,23898)[1]<=9 and 0<=sel(6,23898,1)[1]<=11)
    print("I3",0<=sel(2,5450,1)[0]<=4)
    print("I4",0<=sel(64,40000)[0]<=13)
    print("I5",all(0<=sel(p,n)[0]<old["sel",p,n,360][-1] for p,n in POINTS[:6]))
    print("I6",0<=sel(6,23898)[2]<=7 and fails(4,1000))
    for p,n in POINTS:
        print("choice",p,n,old["sel",p,n,360][-1],*sel(p,n),*sel(p,n,1),*sel(p,n,2))
    for p,n in ((2,5450),(6,23898),(64,40000),(128,80000)):
        j = sel(p,n)[0]
        for k in sorted({5,j-1,j,j+1,j+2}):
            print("fixture",p,n,k,dimension(k),*a["row",p,n,k])


if __name__ == "__main__":
    assert __debug__
    if sys.argv[1]=="create":
        produce(Path(sys.argv[2]))
    elif sys.argv[1]=="verify":
        verify(Path(sys.argv[2]))
    else:
        raise ValueError("use create or verify")
