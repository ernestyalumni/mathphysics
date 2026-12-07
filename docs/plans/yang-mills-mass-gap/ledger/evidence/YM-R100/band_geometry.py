"""Independent incidence, parity-collision and Bloch-dispersion checks on genuine spatial tori."""
from collections import Counter
from itertools import combinations, product
import numpy as np

def verify(L):
    vertices=list(product(range(L),repeat=3))
    ids={v:i for i,v in enumerate(vertices)}
    def step(x,d):
        return tuple((j+(k==d))%L for k,j in enumerate(x))
    masks=[]
    centers=[]
    normals=[]
    for x in vertices:
        for i,j in combinations(range(3),2):
            masks.append(sum(1<<(3*ids[y]+a) for y,a in ((x,i),(step(x,i),j),(x,j),(step(x,j),i))))
            centers.append([x[d]+0.5*(d in (i,j)) for d in range(3)])
            normals.append(3-i-j)
    # Distinct unordered pairs never have the same center signature.
    sig=Counter(p^q for p,q in combinations(masks,2))
    assert max(sig.values())==1 and len(sig)==len(masks)*(len(masks)-1)//2
    adj=np.array([[(p&q).bit_count() if i!=j else 0 for j,q in enumerate(masks)]
                  for i,p in enumerate(masks)],dtype=float)
    assert adj.max()==1 and np.all(adj.sum(axis=1)==12)
    positions=np.asarray(centers)
    for momentum in ((0,0,0),(1,0,0),(1,2,0),(1,1,1)):
        k=2*np.pi/L*np.asarray(momentum)
        basis=np.exp(1j*positions@k)[:,None]*(np.array(normals)[:,None]==np.arange(3)[None,:])
        direct=(basis.conj().T@adj@basis)/len(vertices)
        analytic=4*np.outer(np.cos(k/2),np.cos(k/2))
        for i in range(3):
            analytic[i,i]=2*(np.cos(k).sum()-np.cos(k[i]))
        assert np.max(np.abs(direct-analytic))<1e-11
        assert np.max(np.abs(adj@basis-basis@analytic))<1e-11
    largest=np.linalg.eigvalsh(adj)[-2:]
    assert abs(largest[1]-12)<1e-10 and largest[0]<12-1e-6
    print(f"L={L}, {len(masks)} plaquettes, {len(sig)} distinct pair signatures, row degree 12")
    print("two largest adjacency eigenvalues",*largest)
for size in (5,6):
    verify(size)
