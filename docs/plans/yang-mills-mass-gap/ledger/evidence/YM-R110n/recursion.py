"""YM-R110n, Proposition 1 on solvable models with a symmetry Z_2 x Z_2.
Isotropic models on periodic Z_x x Z_y: F(x,y) = log Z is symmetric, Z = Tr T^x with T >= 0, a twist in time inserts a
symmetry, and in the other direction it is a twisted boundary condition.  The neutral trace is Tr Pi T^x, Pi = projection on
states that are invariant under both symmetries (the model of the note without the flux of the plane (1,2)).
 AT: Ashkin-Teller model, weight exp(b s s' + b' t t' + g s s' t t'), circles up to 6.
 II: two decoupled Ising models, circles up to 12.
For every h with kappa <= 1/19 and rho = max(2 Q^2, 10 s_n(h;2h)) <= 1/10 the script checks, M = 2^i h:
 (a) s_n(M;4M) <= (1 + 2 s_n(M;2M) + s(M;2M)^2) e^(p/2) (1 + s(2M;4M))^(1/2) - 1,  p = 2F(2M,2M) - F(2M,4M)
 (b) s_n(M;2M) <= rho^(2^i)/10
It prints the largest ratios (left side)/(right side)."""
import numpy as np, itertools, math
def at_model(b,b2,g,y):
    st=np.array(list(itertools.product((1,-1),repeat=2)))
    w=np.array([[math.exp(b*u[0]*v[0]+b2*u[1]*v[1]+g*u[0]*v[0]*u[1]*v[1]) for v in st] for u in st])
    conf=np.array(list(itertools.product(range(4),repeat=y)))
    v=np.ones(len(conf))
    for j in range(y): v*=w[conf[:,j],conf[:,(j+1)%y]]
    K=np.ones((len(conf),len(conf)))
    for j in range(y): K*=w[conf[:,j][:,None],conf[:,j][None,:]]
    s=np.sqrt(v); T=s[:,None]*K*s[None,:]/4**y
    # symmetry: flip s or t everywhere; as permutations of the configurations
    pw=4**np.arange(y)[::-1]
    fs=((conf^2)*pw).sum(1); ft=((conf^1)*pw).sum(1)          # st = ((1,1),(1,-1),(-1,1),(-1,-1)): bit 2 flips s, bit 1 flips t
    out={}
    for e in itertools.product((1,-1),repeat=2):
        # basis of the charge sector: orbits of the free action (y >= 1: no fixed points)
        rep=[i for i in range(len(conf)) if i<=min(fs[i],ft[i],fs[ft[i]])]
        idx=np.array([[i,fs[i],ft[i],fs[ft[i]]] for i in rep]); c=np.array([1,e[0],e[1],e[0]*e[1]])/2
        H=np.zeros((len(rep),len(rep)))
        for a in range(4):
            for d in range(4): H+=c[a]*c[d]*T[np.ix_(idx[:,a],idx[:,d])]
        ev=np.linalg.eigvalsh(H); assert ev[0]>-1e-11*ev[-1]; out[e]=np.clip(ev[::-1],0,None)
    return out
def ising(b,y):
    conf=np.array(list(itertools.product((1.,-1.),repeat=y)))
    v=np.exp(b*(conf*np.roll(conf,-1,1)).sum(1)); K=np.exp(b*(conf@conf.T)); s=np.sqrt(v); T=s[:,None]*K*s[None,:]/2**y
    n=len(conf); half=n//2; flip=n-1-np.arange(n); out={}
    for e in (1,-1):
        H=T[:half,:half]+e*T[:half,:][:,flip[:half]]
        ev=np.linalg.eigvalsh(H); assert ev[0]>-1e-11*ev[-1]; out[e]=np.clip(ev[::-1],0,None)
    return out
class Model:
    def __init__(s,sec,neutral,ymax): s.sec,s.neutral,s.ymax=sec,neutral,ymax
def traces(kind,par,ymax):
    tot={};neu={};top={}
    for y in range(1,ymax+1):
        if kind=="AT":
            ev=at_model(*par,y); L=max(v[0] for v in ev.values()); top[y]=L
            tot[y]=lambda x,ev=ev,L=L: sum(((v/L)**x).sum() for v in ev.values()); neu[y]=lambda x,ev=ev,L=L: ((ev[(1,1)]/L)**x).sum()
        else:
            e1,e2=ising(par[0],y),ising(par[1],y); L1,L2=e1[1][0],e2[1][0]; top[y]=L1*L2
            f=lambda x,ev,L,ee: ((ev[ee]/L)**x).sum()
            tot[y]=lambda x,e1=e1,e2=e2,L1=L1,L2=L2: (f(x,e1,L1,1)+f(x,e1,L1,-1))*(f(x,e2,L2,1)+f(x,e2,L2,-1))
            neu[y]=lambda x,e1=e1,e2=e2,L1=L1,L2=L2: f(x,e1,L1,1)*f(x,e2,L2,1)
    return tot,neu,top
wa=wb=sym=0.; used=0; best=[]
runs=[("AT",(b,b2,g),6) for b,b2,g in ((.05,.05,.02),(.1,.1,.0),(.1,.05,.05),(.12,.12,.12),(.15,.15,.0),(.15,.1,.02),(.2,.2,.0),(.03,.03,.15))]
runs+=[("II",(b,b2),12) for b,b2 in ((.1,.1),(.15,.15),(.2,.2),(.2,.1),(.25,.25),(.3,.3),(.25,.15),(.33,.33))]
for kind,par,ymax in runs:
    tot,neu,top=traces(kind,par,ymax)
    F=lambda x,y: x*math.log(top[y])+math.log(tot[y](x))
    s=lambda x,y: tot[y](x)-1
    sn=lambda x,y: neu[y](x)-1
    for x in range(1,ymax+1):
        for y in range(1,ymax+1): sym=max(sym,abs(F(x,y)-F(y,x)))
    for h in range(1,ymax//2+1):
        kap=2*F(h,2*h)-F(2*h,2*h)
        if kap>1/19: continue
        Q=2.4*kap; rho=max(2*Q*Q,10*sn(h,2*h))
        if rho>.1: continue
        used+=1; i=0
        while 2*2**i*h<=ymax:
            M=2**i*h
            if sn(M,2*M)>1e-13: wb=max(wb,sn(M,2*M)/(.1*rho**(2**i)))
            if 4*M<=ymax:
                p=2*F(2*M,2*M)-F(2*M,4*M)
                r=(1+2*sn(M,2*M)+s(M,2*M)**2)*math.exp(p/2)*math.sqrt(1+s(2*M,4*M))-1
                if r>1e-13: wa=max(wa,sn(M,4*M)/r)
            i+=1
print("symmetry of F: %.1e"%sym); print("seeds used:",used); print("(a) largest ratio %.4f"%wa); print("(b) largest ratio %.4f"%wb)
assert sym<1e-9 and wa<=1+1e-9 and wb<=1+1e-9
print("PASS")
