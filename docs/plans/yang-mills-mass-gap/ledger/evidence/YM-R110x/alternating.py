"""YM-R110xl, Section 1: test of the new proof of Lemma 11 (finite differences).

k_M(l) = free part + correction.  The free part is the sum of 2 log((1+x)/(1-x)), x = exp(-3 l omega(q)), over the
three momenta q of class b.  The correction is -(1/2) sum (-1)^k1 r(p), r = log det(K/w), here for three random matrix
functions M with M(0) = 1, M >= 1/2.  Prediction: the free part tends to kappa_infinity = .00336..., the correction
falls at least like 1/l.  Output: alternating.txt.  Usage: nice -n 19 python3 alternating.py
"""
import numpy as np, warnings
warnings.filterwarnings('ignore')
np.seterr(all='ignore')
planes=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def family(seed,lam,eps):
    r=np.random.default_rng(seed)
    n=np.concatenate([np.zeros((1,4),int),r.integers(-1,2,(3,4))]); c=np.concatenate([np.eye(6)[None],eps*r.normal(size=(3,6,6))])
    R0=c.sum(0); w,V=np.linalg.eigh(R0.T@R0); T=V@np.diag((1-lam)**.5/np.sqrt(w))@V.T
    return lam,n,np.array([a@T for a in c])
def rcorr(p,fam):   # r(p)=log det(K/w)
    v=np.exp(1j*p)-1; w=(abs(v)**2).sum(-1); lam,n,c=fam
    ph=np.exp(1j*(p@n.T)); R=np.tensordot(ph,c,axes=([-1],[0]))
    M=lam*np.eye(6)+np.matmul(np.conj(np.swapaxes(R,-1,-2)),R)
    d=np.zeros(p.shape[:-1]+(6,4),complex)
    for i,(m,k) in enumerate(planes): d[...,i,k]=v[...,m]; d[...,i,m]=-v[...,k]
    K=np.matmul(np.conj(np.swapaxes(d,-1,-2)),np.matmul(M,d))+v[...,:,None]*np.conj(v[...,None,:])
    # gauge modes: A_m = v_m*omega ; d A = 0 ?
    return np.linalg.slogdet(K)[1]-4*np.log(w)
def corr(l,fam):
    n=6*l; k1=np.arange(n); sg=(-1.)**k1; out=0
    for a in range(2*l):
        for b in range(2*l):
            if a%2==0 and b%2==0: continue
            P=np.zeros((n,n,4)); P[...,0]=(2*np.pi*k1/n)[:,None]; P[...,1]=(2*np.pi*k1/n)[None]; P[...,2]=np.pi*a/l; P[...,3]=np.pi*b/l
            out+=(sg[:,None]*rcorr(P,fam)).sum()
    return -out/2
p=np.random.default_rng(0).uniform(-3,3,4); v=np.exp(1j*p)-1
print('d v =',max(abs(v[m]*v[k]-v[k]*v[m]) for m,k in planes))
def free(l):
    s=0; n=6*l
    for a in range(2*l):
        for b in range(2*l):
            if a%2==0 and b%2==0: continue
            q=2*np.pi*np.arange(n)/n; c=(4*np.sin(q/2)**2+4*np.sin(np.pi*a/2/l)**2+4*np.sin(np.pi*b/2/l)**2)/2
            om=np.arccosh(1+c); x=np.exp(-3*l*om); s+=(2*np.log((1+x)/(1-x))).sum()
    return s
fams=[family(s,.5,.15) for s in (1,2,3)]
for l in (2,4,6,8,12):
    print(l,'free %.6f'%free(l),' corr:',' '.join('%.6f'%corr(l,f) for f in fams),'  corr*l^2:',' '.join('%.4f'%(corr(l,f)*l*l) for f in fams),flush=True)
for l in (32,64): print(l,'free %.7f'%free(l))
