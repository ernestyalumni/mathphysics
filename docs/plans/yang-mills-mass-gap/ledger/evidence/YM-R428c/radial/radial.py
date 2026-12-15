"""Directed Wilson-link logarithms, central covariance and physical fusion checks."""
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"gap"))
from ordered import F,ceil,floor,neglog,add,match,reject

NS=(2500,5450,10000,20000,23898,40000,80000,160000,320000,640000,
    1280000,2560000)
A=10**24
B=10**16
S=10**66
SPINS=128
SIZES=(1,2,4,6,8,12)


def ratios(n):
    # r_j = t/(2(j+1)+t*r_(j+1)), antitone.
    lo,hi=0,S
    out={}
    for j in range(1024,0,-1):
        a=20000*(j+1)*S
        p=n*S*S
        lo,hi=p//(a+n*hi),-((-p)//(a+n*lo))
        if j<=SPINS:
            x,y=F(lo,S),F(hi,S)
            r=floor(x,A)
            h=floor(neglog(y,False),A)
            assert r==floor(y,A) and h==floor(neglog(x,True),A)
            out[j]=(r,h)
    return out


def fuse(i,j):
    return range(i+j,abs(i-j)-1,-2)


def gram(i,j,H):
    return ((i+1)*(j+1)*(H[i]+H[j])
            -sum((l+1)*H[l] for l in fuse(i,j)))


def rho(m):
    # The last row is maximal.
    return (m+1)*(m*m*(m+3)//2+m*(m+1)*(m+2)//3)


def sylvester(matrix):
    # Bareiss with leading determinants as successive diagonal entries.
    rows=[row[:] for row in matrix]
    d=1
    for k,row in enumerate(rows):
        a=row[k]
        if a<=0:
            return k+1
        for r in rows[k+1:]:
            for j in range(k+1,len(rows)):
                z,y=divmod(a*r[j]-r[k]*row[j],d)
                assert y==0
                r[j]=z
        d=a
    return 0


def check_steps(n,steps):
    H=[0]
    last=(A,0)
    for j in range(1,SPINS+1):
        r,h=steps[j]
        # sinh(h)=(1/r-r)/2, decreasing in the ratio r.
        if not (0<r and r+1<=last[0] and 0<last[1]+1<=h and
                10000*(A*A-(r+1)**2)>=(2*j+1)*n*(r+1)*A and
                10000*(A*A-r*r)<=2*(j+1)*n*r*A):
            raise ValueError(("barriers",n,j,r,h))
        last=r,h
        H.append(H[-1]+h)
    assert 2*(H[1]+1)<H[2] and 3*(H[2]+2)<8*H[1]
    return H


def envelope(i,j,H,labs):
    d=(i+1)*(j+1)
    if sum(l+1 for l in labs)!=d:
        raise ValueError(("multiplicity",i,j,labs))
    y=sum((l+1)*(abs(H[i]+H[j]-H[l])+i+j) for l in labs)
    return y,-(-(B*(H[1]+1)*y)//(d*H[i]*H[j]))


def rows(n,steps):
    H=check_steps(n,steps)
    for j,v in sorted(steps.items()):
        yield ("h",n,j),v
    L=8-3*F(H[2]+2,H[1])
    U=8-3*F(H[2],H[1]+1)
    yield ("t",n),(floor(L,B),ceil(U,B))
    for i in range(1,65):
        for j in range(i,65):
            yield ("y",n,i,j),envelope(i,j,H,fuse(i,j))
    for m in SIZES:
        delta=rho(m)
        ids=range(1,m+1)
        assert delta==max(sum((i+1)*(j+1)*(i+j) for j in ids) for i in ids)
        matrix=[[gram(i,j,H)-delta*(i==j) for j in ids] for i in ids]
        yield ("g",n,m),(delta,sylvester(matrix))


def load(path):
    out={}
    for row in path.read_text().splitlines():
        tag,*v=row.split()
        assert tag in ("h","t","g","y")
        key=(tag,*map(int,v[:-2]))
        add(out,key,tuple(map(int,v[-2:])))
    return out


def create():
    for n in NS:
        for k,v in rows(n,ratios(n)):
            print(*k,*v)


def negative(a):
    n=NS[0]
    z={j:a["h",n,j] for j in range(1,SPINS+1)}
    H=check_steps(n,z)
    reject("recurrence",check_steps,n,{**z,1:z[2]})
    reject("increment",check_steps,n,{**z,2:(z[2][0],z[1][1])})
    reject("top",envelope,4,4,H,range(0,8,2))
    reject("multiplicity",envelope,1,1,H,(2,0,0))
    for field,name in [(("g",n,2),"guard"),(("y",n,3,5),"value")]:
        reject(name,match,a,{**a,field:(0,a[field][1])})
    # Wrong sign yields G_11=8H_1+3H_2, contrary to the fundamental identity.
    def fundamental(value):
        if value!=8*H[1]-3*H[2]:
            raise ValueError("wrong sign")
    fundamental(gram(1,1,H))
    reject("sign",fundamental,8*H[1]+3*H[2])


def verify(dst):
    a=load(dst/"producer.txt")
    match(a,load(dst/"independent.txt"))
    expected={}
    previous=None
    monotone=True
    two=True
    missing=[]
    worst=[]
    for n in NS:
        z={j:a["h",n,j] for j in range(1,SPINS+1)}
        for k,v in rows(n,z):
            add(expected,k,v)
        H=check_steps(n,z)
        assert 8*H[1]-3*H[2]==gram(1,1,H)
        assert a["y",n,1,1][0]==3*H[2]-4*H[1]+8
        assert gram(1,1,[0,H[1],8*H[1]])<0
        lo,hi=a["t",n]
        if previous is not None:
            monotone&=hi<previous
        previous=lo
        mx=max((a["y",n,i,j][1],i,j) for i in range(1,65)
               for j in range(i,65))
        worst.append((*mx,n))
        marks=[a["g",n,m][1] for m in SIZES]
        two&=marks[1]==0
        if marks[-1]:
            missing.append(n)
        print("n",n,"theta",lo,hi,"worst",*mx,"pivot",*marks)
    match(a,expected)
    print("records",len(a),sorted(Counter(k[0] for k in a).items()))
    top=max(worst)
    print("max",*top,"unresolved size twelve",*missing)
    print("predictions",1,int(top[0]<=B and top[1:]==(1,1,NS[-1])),
          int(monotone and a["t",NS[-1]][1]<B//100),int(two and bool(missing)),1)
    negative(a)


if __name__=="__main__":
    assert __debug__
    if sys.argv[1]=="create":
        create()
    elif sys.argv[1]=="verify":
        verify(Path(sys.argv[2]))
    else:
        raise ValueError("use create or verify")
