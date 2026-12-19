"""Independent finite Maxwell covariance pencil, all offset classes."""
import itertools
import numpy as np

def lattice_points(n, d):
    return itertools.product(range(n), repeat=d)

def shift(x, a, step=1):
    y=list(x)
    y[a]+=step
    return tuple(y)

def transverse(k):
    gradient=np.exp(1j*k)-1
    norm=np.vdot(gradient,gradient).real
    if norm < 1e-20:
        return np.eye(len(k)), 0.0
    return np.eye(len(k))-np.outer(gradient,gradient.conj())/norm, norm

def effective_kernel(d, L):
    """Fine unitary DFT -> coarse unitary DFT with alias factor 2^(-d/2)."""
    symbols=np.zeros((L,)*d+(d,d),complex)
    for k in lattice_points(L,d):
        pc,kn=transverse(2*np.pi*np.array(k)/L)
        if kn == 0:
            continue
        cov=np.zeros((d,d),complex)
        for a in lattice_points(2,d):
            q=np.pi*(np.array(k)+L*np.array(a))/L
            pq,qn=transverse(q)
            c=np.diag((1+np.exp(1j*q))/np.sqrt(2**d))
            cov+=c@pq@c.conj().T/qn
        cov=pc@cov@pc
        eig,vec=np.linalg.eigh(cov)
        assert abs(eig[0]) < 1e-10 and eig[1] > 1e-8
        symbols[k]=(vec[:,1:]/eig[1:])@vec[:,1:].conj().T
    kernel=np.fft.ifftn(symbols,axes=tuple(range(d)))
    assert np.max(abs(kernel.imag)) < 1e-10
    return kernel.real

def local_energy(d,n):
    """Actual signed plaquette curls restricted to cube-base links."""
    links=[(x,a) for x in lattice_points(n,d) for a in range(d)]
    index={e:i for i,e in enumerate(links)}
    Q=np.zeros((len(links),len(links)))
    for x in itertools.product(range(-1,n),repeat=d):
        for a in range(d):
            for b in range(a+1,d):
                face=[((x,a),1),((shift(x,a),b),1),
                      ((shift(x,b),a),-1),((x,b),-1)]
                active=[(index[e],s) for e,s in face if e in index]
                for i,s in active:
                    for j,t in active:
                        Q[i,j]+=s*t
    return Q,index

def coarse_paths(d,L,n,base,index):
    result={}
    for y in lattice_points(L,d):
        for a in range(d):
            first=tuple(2*i for i in y)
            pts=[first,shift(first,a)]
            local=[tuple((v-u)%(2*L) for v,u in zip(x,base)) for x in pts]
            ids=[index[(x,a)] for x in local if all(v<n for v in x)]
            if ids:
                result[y,a]=(ids,local)
    return result

def local_subspace(size, constraints):
    """Each constraint uses one path; different paths have disjoint supports."""
    occupied=set()
    columns=[]
    for ids in constraints:
        assert not occupied.intersection(ids)
        occupied.update(ids)
        if len(ids)==2:
            columns.append([(ids[0],1/np.sqrt(2)),(ids[1],-1/np.sqrt(2))])
        else:
            assert len(ids)==1
    columns.extend([[(i,1)] for i in range(size) if i not in occupied])
    W=np.zeros((size,len(columns)))
    for j,column in enumerate(columns):
        for i,v in column:
            W[i,j]=v
    return W

def positive_eigensystem(M):
    M=(M+M.T)/2
    e,U=np.linalg.eigh(M)
    scale=max(1.,float(e[-1]))
    tol=1e-9*scale
    assert e[0] > -tol
    keep=e>tol
    positive=e[keep]
    assert positive.size and positive[0] > 100*tol
    residual=np.max(abs(M@U-U*e))
    nullmax=np.max(abs(e[~keep])) if np.any(~keep) else 0.
    return positive,U[:,keep],nullmax,residual

def pencil(d,L,n,k,j,kernel,Q,index,paths=None):
    base=(1,)*k+(0,)*(d-k)
    paths=coarse_paths(d,L,n,base,index)
    inner={e:ids for e,(ids,pts) in paths.items()
           if any(all(j<=v<n-j for v in x) for x in pts)}
    outside=[ids for e,(ids,pts) in paths.items() if e not in inner]
    keys=list(inner)
    C=np.zeros((len(keys),len(index)))
    for i,e in enumerate(keys):
        C[i,inner[e]]=1
    S=np.array([[kernel[tuple((a-b)%L for a,b in zip(x,y))][u,v]
                 for y,v in keys] for x,u in keys])
    assert np.max(abs(S-S.T)) < 1e-10
    sp,sv,snull,sres=positive_eigensystem(S)
    if j==0:
        local=Q
        map_to_marks=C
    else:
        W=local_subspace(len(index),outside)
        assert np.max(abs(W.T@W-np.eye(W.shape[1]))) < 1e-12
        local=W.T@Q@W
        map_to_marks=C@W
    lp,lv,lnull,lres=positive_eigensystem(local)
    # Restrict the mark observations to the physical coarse quotient before
    # taking the covariance, since pure gauge directions have zero energy.
    B=(sv.T@map_to_marks@lv)*np.sqrt(sp)[:,None]/np.sqrt(lp)[None,:]
    R=np.eye(len(sp))-B@B.T
    R=(R+R.T)/2
    eigen,V=np.linalg.eigh(R)
    rres=np.max(abs(R@V-V*eigen))
    assert eigen[0]>=-1e-8 and eigen[-1]<=1+1e-8
    print(f"d={d} k={k} j={j} marks={len(keys)} rank={len(sp)} "
          f"rho2={eigen[-1]:.12f} min={eigen[0]:.3e} "
          f"Smin={sp[0]:.3e} Qmin={lp[0]:.3e} "
          f"Snull={snull:.3e} Qnull={lnull:.3e} "
          f"residual={max(sres,lres,rres):.3e}",flush=True)

for d in (2,4):
    L,n=6,4
    kernel=effective_kernel(d,L)
    Q,index=local_energy(d,n)
    for k in range(d+1):
        for j in (0,1):
            pencil(d,L,n,k,j,kernel,Q,index)
