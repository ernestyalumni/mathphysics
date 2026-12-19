"""Directed finite Maxwell covariance certificate.

All verification arithmetic uses Python integers. NumPy only proposes
solutions and triangular congruences; verification does not rely on their
floating accuracy. Fixed-point intervals contain their exact real values.
"""
import itertools
import math
import numpy as np

P = 1 << 80
D = 1 << 40
ODD = 1000

def ceildiv(a, b):
    return -((-a) // b)

class Interval:
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        assert self.lo <= self.hi
    @staticmethod
    def integer(x):
        return Interval(x * P)
    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)
    def __neg__(self):
        return Interval(-self.hi, -self.lo)
    def __sub__(self, other):
        return self + (-other)
    def __mul__(self, other):
        ends = [a*b for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return Interval(min(ends)//P,ceildiv(max(ends),P))
    def divide(self, other):
        assert other.lo > 0
        floors = [(a*P)//b for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        ceils = [ceildiv(a*P,b) for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return Interval(min(floors),max(ceils))
    def over_int(self,n):
        assert n > 0
        return Interval(self.lo//n,ceildiv(self.hi,n))
    def contains_zero(self):
        return self.lo <= 0 <= self.hi

zero = Interval(0)
one = Interval(P)
half = Interval(P//2)
sqrt3lo = math.isqrt(3*(P//2)**2)
sqrt3half = Interval(sqrt3lo,sqrt3lo+1)
assert sqrt3lo**2 <= 3*(P//2)**2 < (sqrt3lo+1)**2

class ComplexInterval:
    __slots__ = ("r","i")
    def __init__(self,r,i=zero):
        self.r,self.i=r,i
    def __add__(self,b):
        return ComplexInterval(self.r+b.r,self.i+b.i)
    def __sub__(self,b):
        return ComplexInterval(self.r-b.r,self.i-b.i)
    def __mul__(self,b):
        return ComplexInterval(self.r*b.r-self.i*b.i,self.r*b.i+self.i*b.r)
    def conj(self):
        return ComplexInterval(self.r,-self.i)
    def divide_real(self,b):
        return ComplexInterval(self.r.divide(b),self.i.divide(b))
    def over_int(self,n):
        return ComplexInterval(self.r.over_int(n),self.i.over_int(n))

czero=ComplexInterval(zero)
cone=ComplexInterval(one)
roots=[
    cone,ComplexInterval(sqrt3half,half),ComplexInterval(half,sqrt3half),
    ComplexInterval(zero,one),ComplexInterval(-half,sqrt3half),
    ComplexInterval(-sqrt3half,half),ComplexInterval(-one,zero),
    ComplexInterval(-sqrt3half,-half),ComplexInterval(-half,-sqrt3half),
    ComplexInterval(zero,-one),ComplexInterval(half,-sqrt3half),
    ComplexInterval(sqrt3half,-half),
]

def identity(d):
    return [[cone if i==j else czero for j in range(d)] for i in range(d)]

def grid(n,d):
    return itertools.product(range(n), repeat=d)

def sumc(values):
    result=czero
    for value in values:
        result=result+value
    return result

def matmul(A,B):
    return [[sumc(A[i][k]*B[k][j] for k in range(len(B)))
             for j in range(len(B[0]))] for i in range(len(A))]

def projectors(k):
    """k is indexed in units of 2 pi / 12."""
    g=[roots[t%12]-cone for t in k]
    norm=zero
    for z in g:
        norm=norm+z.r*z.r+z.i*z.i
    assert norm.lo>0
    d=len(k)
    long=[[(g[i]*g[j].conj()).divide_real(norm) for j in range(d)] for i in range(d)]
    trans=[[identity(d)[i][j]-long[i][j] for j in range(d)] for i in range(d)]
    return long,trans,norm

def invert_positive(A):
    """Augmented covariance is Hermitian positive; remaining pivots real."""
    d=len(A)
    rows=[list(A[i])+identity(d)[i] for i in range(d)]
    for k in range(d):
        p=rows[k][k]
        assert p.i.contains_zero() and p.r.lo>0
        rows[k]=[v.divide_real(p.r) for v in rows[k]]
        rows[k][k]=cone
        for i in range(d):
            if i==k:
                continue
            f=rows[i][k]
            rows[i]=[rows[i][j]-f*rows[k][j] for j in range(2*d)]
            rows[i][k]=czero
    return [row[d:] for row in rows]

def symbol(k,d):
    if all(t==0 for t in k):
        return [[czero]*d for _ in range(d)]
    long,pc,_=projectors([2*t for t in k])
    cov=[[czero]*d for _ in range(d)]
    for alias in grid(2,d):
        q=[t+6*a for t,a in zip(k,alias)]
        _,pq,norm=projectors(q)
        c=[(cone+roots[t]).over_int(2**(d//2)) for t in q]
        for i in range(d):
            for j in range(d):
                cov[i][j]=cov[i][j]+(c[i]*pq[i][j]*c[j].conj()).divide_real(norm)
    proj=matmul(matmul(pc,cov),pc)
    augmented=[[proj[i][j]+long[i][j] for j in range(d)] for i in range(d)]
    inv=invert_positive(augmented)
    return [[inv[i][j]-long[i][j] for j in range(d)] for i in range(d)]

def effective_kernel(d):
    values={k:symbol(k,d) for k in grid(6,d)}
    print("interval symbols",d,len(values),flush=True)
    for axis in range(d):
        new={}
        others=[i for i in range(d) if i!=axis]
        for rest in grid(6,d-1):
            x=[0]*d
            for a,b in zip(others,rest):
                x[a]=b
            line=[]
            for k in range(6):
                x[axis]=k
                line.append(values[tuple(x)])
            for delta in range(6):
                x[axis]=delta
                matrix=[]
                for i in range(d):
                    matrix.append([
                        sumc(roots[(2*k*delta)%12]*line[k][i][j]
                             for k in range(6)).over_int(6)
                        for j in range(d)])
                new[tuple(x)]=matrix
        values=new
    width=0
    real={}
    for x,matrix in values.items():
        real[x]=[]
        for row in matrix:
            assert all(v.i.contains_zero() for v in row)
            real[x].append([v.r for v in row])
            width=max(width,max(v.r.hi-v.r.lo for v in row))
    print("kernel",d,"maximum interval width",width,"denominator",P,flush=True)
    return real

def shift(x,a,n=None):
    y=list(x)
    y[a]+=1
    if n is not None:
        y[a]%=n
    return tuple(y)

def vertices(n,d):
    return {x:i for i,x in enumerate(grid(n,d))}

class DSU:
    def __init__(self,n):
        self.p=list(range(n))
    def find(self,i):
        while self.p[i]!=i:
            self.p[i]=self.p[self.p[i]]
            i=self.p[i]
        return i
    def union(self,i,j):
        i,j=self.find(i),self.find(j)
        if i==j:
            return False
        self.p[i]=j
        return True

def endpoint_ids(edge,n,sites):
    x,a=edge
    return sites[x],sites[shift(x,a,n)]

def check_flat(n,d,active):
    """A path around each coordinate exists entirely in the fixed exterior."""
    for a in range(d):
        found=False
        for y in grid(n,d):
            if y[a]!=0:
                continue
            line=list(y)
            okay=True
            for t in range(n):
                line[a]=t
                if (tuple(line),a) in active:
                    okay=False
                    break
            if okay:
                found=True
                break
        assert found

def exterior_components(n,d,active,extra=()):
    site=vertices(n,d)
    dsu=DSU(len(site))
    check_flat(n,d,active)
    for x in site:
        for a in range(d):
            if (x,a) not in active:
                dsu.union(*endpoint_ids((x,a),n,site))
    for x,y in extra:
        dsu.union(site[x],site[y])
    labels={root:i for i,root in enumerate(sorted({dsu.find(i) for i in range(len(site))}))}
    comp={x:labels[dsu.find(i)] for x,i in site.items()}
    return comp,len(labels)

def choose_tree(edges,comp,count,n):
    dsu=DSU(count)
    tree=[]
    endpoints=[]
    for i,(x,a) in enumerate(edges):
        u,v=comp[x],comp[shift(x,a,n)]
        endpoints.append((u,v))
        if dsu.union(u,v):
            tree.append(i)
    assert len(tree)==count-1
    return tree,endpoints

def coarse_quotient(keys,d):
    comp,count=exterior_components(6,d,set(keys))
    tree,endpoints=choose_tree(keys,comp,count,6)
    adj=[[] for _ in range(count)]
    for idx in tree:
        u,v=endpoints[idx]
        adj[u].append((v,idx,1))
        adj[v].append((u,idx,-1))
    potential=[None]*count
    potential[0]=np.zeros(len(keys),dtype=np.int64)
    queue=[0]
    for u in queue:
        for v,idx,sign in adj[u]:
            if potential[v] is not None:
                continue
            potential[v]=potential[u].copy()
            potential[v][idx]+=sign
            queue.append(v)
    assert len(queue)==count
    I=[i for i in range(len(keys)) if i not in set(tree)]
    rows=[]
    for i in I:
        u,v=endpoints[i]
        row=(potential[u]-potential[v]).copy()
        row[i]+=1
        rows.append(row)
    G=np.asarray(rows,dtype=np.int64)
    assert np.array_equal(G[:,I],np.eye(len(I),dtype=np.int64))
    return I,G,len(tree)

def local_energy(d,n):
    links=[(x,a) for x in grid(n,d) for a in range(d)]
    lookup={e:i for i,e in enumerate(links)}
    Q=np.zeros((len(links),len(links)),dtype=np.int64)
    for x in itertools.product(range(-1,n),repeat=d):
        for a in range(d):
            for b in range(a+1,d):
                face=[((x,a),1),((shift(x,a),b),1),
                      ((shift(x,b),a),-1),((x,b),-1)]
                active=[(lookup[e],s) for e,s in face if e in lookup]
                for i,s in active:
                    for j,t in active:
                        Q[i,j]+=s*t
    return links,lookup,Q

def path_sets(d,n,base,lookup,j):
    outer={}
    inner={}
    for y in grid(6,d):
        for a in range(d):
            x=tuple(2*v for v in y)
            coords=[x,shift(x,a,12)]
            relative=[tuple((u-v)%12 for u,v in zip(z,base)) for z in coords]
            ids=[lookup[(z,a)] for z in relative if all(u<n for u in z)]
            if ids:
                outer[y,a]=ids
                if any(all(j<=u<n-j for u in z) for z in relative):
                    inner[y,a]=ids
    return outer,inner

def fine_quotient(d,n,base,links,outer,inner):
    global_links=[(tuple((u+v)%12 for u,v in zip(x,base)),a) for x,a in links]
    extra=[]
    for y in grid(6,d):
        for a in range(d):
            if (y,a) not in inner:
                x=tuple(2*v for v in y)
                endpoint=shift(shift(x,a,12),a,12)
                extra.append((x,endpoint))
    comp,count=exterior_components(12,d,set(global_links),extra)
    used=set()
    cols=[]
    for e,ids in outer.items():
        if e not in inner:
            assert not used.intersection(ids)
            used.update(ids)
            if len(ids)==2:
                cols.append([(ids[0],1),(ids[1],-1)])
            else:
                assert len(ids)==1
    cols.extend([[(i,1)] for i in range(len(links)) if i not in used])
    reps=[global_links[col[0][0]] for col in cols]
    tree,_=choose_tree(reps,comp,count,12)
    eliminated=set(tree)
    return [col for i,col in enumerate(cols) if i not in eliminated],len(tree)

def sym_lower(kernel,keys):
    t=len(keys)
    center=np.zeros((t,t),dtype=object)
    errors=np.zeros(t,dtype=object)
    for i,(x,a) in enumerate(keys):
        for j,(y,b) in enumerate(keys[:i+1]):
            delta=tuple((u-v)%6 for u,v in zip(x,y))
            r=kernel[delta][a][b]
            inverse=tuple((-v)%6 for v in delta)
            rt=kernel[inverse][b][a]
            lo,hi=max(r.lo,rt.lo),min(r.hi,rt.hi)
            assert lo<=hi
            value=(lo+hi)//2
            error=max(value-lo,hi-value)
            center[i,j]=center[j,i]=value
            errors[i]+=error
            if j!=i:
                errors[j]+=error
    err=max(errors)
    for i in range(t):
        center[i,i]-=err
    return center,int(err)

def restricted_matrices(d,n,k,j,Q,links,lookup):
    base=(1,)*k+(0,)*(d-k)
    outer,inner=path_sets(d,n,base,lookup,j)
    keys=list(inner)
    I,G,nct=coarse_quotient(keys,d)
    W,nft=fine_quotient(d,n,base,links,outer,inner)
    QW=np.column_stack([sum(s*Q[:,i] for i,s in col) for col in W])
    QZ=np.vstack([sum(s*QW[i,:] for i,s in col) for col in W])
    assert np.array_equal(QZ,QZ.T)
    CL=np.zeros((len(keys),len(links)),dtype=np.int64)
    for i,key in enumerate(keys):
        CL[i,inner[key]]=1
    CW=np.column_stack([sum(s*CL[:,i] for i,s in col) for col in W])
    C=G@CW
    return QZ,C,[keys[i] for i in I],nct,nft

def lower_covariance(Q,C):
    X=np.linalg.solve(Q.astype(float),C.T.astype(float))
    assert np.all(np.isfinite(X))
    Xi=np.array([[round(float(t)*D) for t in row] for row in X],dtype=object)
    QX=np.empty(Xi.shape,dtype=object)
    for i,row in enumerate(Q):
        indexes=np.flatnonzero(row)
        QX[i]=sum(int(row[k])*Xi[k] for k in indexes)
    CX=C.astype(object)@Xi
    lower=D*(CX+CX.T)-Xi.T@QX
    assert np.array_equal(lower,lower.T)
    return lower

def prove(Cminus,Sminus,r_num):
    """Integer congruence certificate for the PSD block matrix."""
    t=len(Cminus)
    T=ODD-r_num
    A=np.zeros((2*t,2*t),dtype=object)
    A[:t,:t]=ODD*Cminus
    A[t:,t:]=T*Sminus
    for i in range(t):
        A[i,t+i]=A[t+i,i]=T*P
    assert np.array_equal(A,A.T)
    try:
        L=np.linalg.cholesky(np.array(A,dtype=float)/float(ODD*P))
    except np.linalg.LinAlgError:
        return False,"no numerical positive trial for congruence"
    B=np.linalg.solve(L.T,np.eye(2*t))
    if not np.all(np.isfinite(B)):
        return False,"nonfinite proposed congruence"
    scale=1<<30
    # Only the upper triangle is used. This ensures exact invertibility.
    S=np.array([[round(float(B[i,j])*scale) if j>=i else 0
                 for j in range(2*t)] for i in range(2*t)],dtype=object)
    if any(S[i,i]==0 for i in range(2*t)):
        return False,"zero trial diagonal"
    R=S.T@A@S
    assert np.array_equal(R,R.T)
    margins=[]
    for i in range(2*t):
        diag=R[i,i]
        margin=diag-sum(abs(v) for j,v in enumerate(R[i]) if i!=j)
        if diag<=0 or margin<=0:
            return False,"integer strict diagonal dominance failed"
        margins.append((10**9*margin)//diag)
    return True,f"minimum dominance fraction >= {min(margins)}/1e9"

def main():
    for d in (2,4):
        n=4
        kernel=effective_kernel(d)
        links,lookup,Q=local_energy(d,n)
        for k in range(d+1):
            for j in (0,1):
                QZ,C,keys,nct,nft=restricted_matrices(d,n,k,j,Q,links,lookup)
                Sm,err=sym_lower(kernel,keys)
                Cm=lower_covariance(QZ,C)
                r_num=(751 if j==0 else 1) if d==2 else (683 if j==0 else 48)
                passed,detail=prove(Cm,Sm,r_num)
                print("certificate",d,k,j,"coarse quotient",len(keys),
                      "fine quotient",len(QZ),"coarse null",nct,"fine null",nft,
                      "kernel row error numerator",err,"bound",r_num,
                      "pass",passed,detail,flush=True)
                if d==4 and k==3 and j==0:
                    wrong,reason=prove(Cm,Sm,670)
                    print("wrong target 670/1000 pass",wrong,reason,flush=True)
                    assert not wrong
                assert passed

if __name__=="__main__":
    main()
