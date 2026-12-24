# transverse linear functions at fields (al,al,s*al'): smallest ratio, with error bars from independent batches
import sys, numpy as np
from scipy.special import ive
from scipy.linalg import eigh
T=float(sys.argv[1]); rng=np.random.default_rng(int(1000*T)); N=100000; B=8
R=lambda x:ive(2,x)/ive(1,x); u=np.linspace(-1,1,4001)
def mul(a,b):
    a0,a1,a2,a3=a.T; b0,b1,b2,b3=b.T
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0],1)
con=lambda a:a*np.array([1,-1,-1,-1])
def sample(al,n):   # density exp(al x_0), al may be negative
    p=np.exp(al*u-abs(al))*np.sqrt(1-u*u); c=np.concatenate([[0],np.cumsum((p[1:]+p[:-1])/2)]); z=np.interp(rng.random(n)*c[-1],c,u)
    g=rng.normal(size=(n,3)); g/=np.linalg.norm(g,axis=1)[:,None]; return np.concatenate([z[:,None],np.sqrt(1-z*z)[:,None]*g],1)
def ratio(al):
    v=[]
    for _ in range(B):
        x=[sample(a,N) for a in al]; W=[con(mul(x[1],x[2])),con(mul(x[2],x[0])),con(mul(x[0],x[1]))]
        w=np.exp(T*(x[0]*W[0]).sum(1)); w/=w.sum(); S=np.zeros((3,3))
        for i in range(3):
            b=T*W[i]; b[:,0]+=al[i]; r2=(b*b).sum(1); r=np.sqrt(r2); m=R(r); pe=m/r; pa=1-3*m/r-m*m
            S[i,i]=w@(pe+(pa-pe)*(1-b[:,0]**2/r2)/3)          # average over the three transverse directions
        V=np.array([[w@(x[i][:,1:]*x[j][:,1:]).sum(1)/3 for j in range(3)] for i in range(3)]); v.append(eigh(S,V,eigvals_only=True)[0])
    return np.mean(v),np.std(v)/B**.5
best=(9,)
for s in (1,-1):
    res=[(ratio((f*5*T,f*5*T,s*f*5*T)),f) for f in (.5,.65,.8,.9,1.)]; m=min(res); best=min(best,(m[0][0],s))
    print('T %.2f'%T,'parallel  ' if s>0 else 'frustrated','smallest %.4f +- %.4f at |a| = %.2f x 5T'%(*m[0],m[1]),[round(float(r[0][0]),4) for r in res])
