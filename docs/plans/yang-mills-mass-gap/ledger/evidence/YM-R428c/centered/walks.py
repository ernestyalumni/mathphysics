"""Exact signed nonbacktracking walk moments for the four-cube spatial slice."""
from functools import lru_cache
from itertools import product, combinations

L=4
V=L**3
E=3*V
N=48
EVEN=range(0,N+1,2)
DEGREES=range(4,N+1,2)
sites=tuple(product(range(L),repeat=3))
index={v:j for j,v in enumerate(sites)}
bonds=tuple((v,a) for v in sites for a in range(3))


def step(v,a):
    return tuple((x+(i==a))%L for i,x in enumerate(v))


def seam(v,a):
    return (1<<a) if v[a]==L-1 else 0


def colors(offsets=(0,2,1)):
    d=((0,1,3),(1,0,2),(3,2,0))
    def color(v,a):
        c=offsets[a]
        for b,x in enumerate(v):
            if x%2:
                c ^= d[a][b]
        return c
    faces=[]
    for v in sites:
        for a,b in combinations(range(3),2):
            sq={(v,a),(v,b),(step(v,a),b),(step(v,b),a)}
            if {color(*z) for z in sq}!=set(range(4)):
                raise ValueError("non-rainbow face")
            faces.append(sq)
    counts=[sum(len(A&B)==k for A in faces for B in faces) for k in range(5)]
    assert counts==[34368,2304,0,0,192]


def exact(n,d):
    q,r=divmod(n,d)
    assert r==0
    return q


def swap(w,a):
    return w^(1|(1<<a)) if ((w>>a)^w)&1 else w


def signs(w):
    return tuple(-1 if seam(*edge)&w else 1 for edge in bonds)


def arcs():
    tail,head=[],[]
    for v,a in bonds:
        i,j=index[v],index[step(v,a)]
        tail.extend((i,j))
        head.extend((j,i))
    return tail,head


TAIL,HEAD=arcs()


def row(w,start):
    # Each step signs the new arc and forbids immediate reversal
    # of the same geometric bond. Store the rows of positive powers.
    s=signs(w)
    prev=[int(i==start) for i in range(2*E)]
    result=[[0]*(N+1) for _ in prev]
    for k in range(1,N+1):
        sums=[0]*V
        for i,h in enumerate(HEAD):
            sums[h]+=prev[i]
        prev=[s[i//2]*(sums[t]-prev[i^1]) for i,t in enumerate(TAIL)]
        for i,v in enumerate(prev):
            result[i][k]=v
    return result


def mul(a,b):
    return [sum(a[j]*b[n-j] for j in range(n+1)) for n in range(N+1)]


@lru_cache(None)
def build():
    colors()
    rows=[[row(w,i) for i in range(2)] for w in range(8)]
    ux=[[2*(b[0][0][k]+b[1][1][k]) for k in range(N+1)] for b in rows]
    Z,I,J=[],[],[]
    for w in range(8):
        a,b=rows[w]
        u=[ux[swap(w,t)] for t in range(3)]
        derivative=[V*sum(v) for v in zip(*u)]
        z=[1]
        for n in range(1,N+1):
            z.append(exact(sum(z[n-j]*derivative[j] for j in range(1,n+1)),n))
        assert not any(z[1::2])
        Z.append(z)
        first=mul(z,u[0])
        I.append(first)
        s=signs(w)
        base=[mul(u[0],v) for v in u]
        second=[]
        for d in range(E):
            # For opposite paths R_ba = sign(a) sign(b) R_rev(a),rev(b).
            g=mul(a[2*d],b[2*d+1])
            h=mul(a[2*d+1],b[2*d])
            f=[base[d%3][n]+4*s[0]*s[d]*(g[n]+h[n]) for n in range(N+1)]
            assert not any(f[1::2])
            second.append(mul(z,f))
        for n in EVEN:
            assert sum(v[n] for v in second)==(n-1)*first[n]
        J.append(second)
    for w in range(8):
        for n in EVEN:
            assert V*sum(I[swap(w,a)][n] for a in range(3))==n*Z[w][n]
    return Z,I,J


def fourier(table,n,f):
    return exact(sum((-1)**((f&w).bit_count())*row[n] for w,row in enumerate(table)),8)


def records(drop_same=False):
    Z,I,J=build()
    total=[]
    for f in range(8):
        z=[fourier(Z,n,f) for n in EVEN]
        assert min(z)>=0
        total.append(z)
    for n in EVEN:
        yield ("degree",n,*(z[n//2] for z in total))
    i0={n:fourier(I,n,0) for n in DEGREES}
    j0={n:[exact(sum(row[d][n] for row in J),8) for d in range(E)] for n in DEGREES}
    assert all(min(v)>=0 for v in j0.values())
    for n,m in product(DEGREES,repeat=2):
        T=sum(z[n//2]*z[m//2] for z in total)
        A=E*exact(sum(i[n]*i[m] for i in I),8)
        B=E*exact(sum(sum(v[n]*v[m] for v in j)+j[0][n]*i[m]+i[n]*j[0][m]
                      for i,j in zip(I,J)),8)
        T0=total[0][n//2]*total[0][m//2]
        A0=E*i0[n]*i0[m]
        B0=E*(sum(x*y for x,y in zip(j0[n],j0[m]))+j0[n][0]*i0[m]+i0[n]*j0[m][0])
        if drop_same:
            B=E*exact(sum(sum(v[n]*v[m] for v in j[1:]) for j in J),8)
            B0=E*sum(x*y for x,y in zip(j0[n][1:],j0[m][1:]))
        assert 0<=T0<=T and 0<=A0<=A and 0<=B0<=B
        assert T==exact(sum(Z[w][n]*Z[w][m] for w in range(8)),8)
        yield ("pair",n,m,T,A,B,T0,A0,B0)


if __name__=="__main__":
    assert __debug__
    for rec in records():
        print(*rec)
