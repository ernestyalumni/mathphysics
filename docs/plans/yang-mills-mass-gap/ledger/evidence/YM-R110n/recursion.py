"""YM-R110n, Propositions 1 and 5 on solvable models with a symmetry Z_2 x Z_2.
Isotropic models on periodic Z_x x Z_y: F(x,y) = log Z is symmetric, Z = Tr T^x with T >= 0, a twist in time inserts a
symmetry, and in the other direction it is a twisted boundary condition.  The neutral trace is Tr Pi T^x, Pi = projection on
states that are invariant under both symmetries (the model of the note without the flux of the plane (1,2)).
 AT: Ashkin-Teller model, weight exp(b s s' + b' t t' + g s s' t t'), circles up to 6.
 II: two decoupled Ising models, circles up to 12.
For every h with kappa <= 1/19 and rho = max(2 Q^2, 10 s_n(h;2h)) <= 1/10 the script checks, M = 2^i h:
 (a) s_n(M;4M) <= (1 + 2 s_n(M;2M) + s(M;2M)^2) e^(p/2) (1 + s(2M;4M))^(1/2) - 1,  p = 2F(2M,2M) - F(2M,4M)
 (b) s_n(M;2M) <= rho^(2^i)/10
For the three nontrivial characters chi, with p_* = max_k [2 log A_k(h,h) - log A_k(h,2h)] <= 1/9, Q_* = max(Q,2 p_*) and
r = max(4 Q_*^2, 5 s_chi(h;2h)) <= 1/10 (A_k(x,y): twist k along the circle x, which is an insertion in Tr T^x):
 (c) s_chi(M;4M) <= [2 s_chi + s^2/2 + eta (1+s)^2](M;2M) e^(p/2) (1 + s(2M;4M))^(1/2) - ..., eta = max_k r_k(2M;M)
 (d) s_chi(M;2M) <= r^(2^i)/5,   (e) eta <= Q_*^(2^(i+1))/10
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
def ising_twisted(b,t,y):                       # all eigenvalues, the bond that closes the circle has the sign (-1)^t
    conf=np.array(list(itertools.product((1.,-1.),repeat=y))); nb=np.roll(conf,-1,1).copy(); nb[:,-1]*=(-1)**t
    v=np.exp(b*(conf*nb).sum(1)); K=np.exp(b*(conf@conf.T)); s=np.sqrt(v); T=s[:,None]*K*s[None,:]/2**y
    ev=np.linalg.eigvalsh(T); assert ev[0]>-1e-11*ev[-1]; return np.clip(ev[::-1],0,None)
def twist_spectrum(kind,par,k,y):
    """eigenvalues of the transfer matrix on a slice of length y whose closing bond is twisted by the symmetry k"""
    if kind=="II":
        a,b=ising_twisted(par[0],k[0],y),ising_twisted(par[1],k[1],y); return np.sort(np.outer(a,b).ravel())[::-1]
    b,b2,g=par; st=np.array(list(itertools.product((1,-1),repeat=2))); f=np.array([(-1)**k[0],(-1)**k[1]])
    W=lambda f: np.array([[math.exp(b*u[0]*f[0]*v[0]+b2*u[1]*f[1]*v[1]+g*u[0]*f[0]*v[0]*u[1]*f[1]*v[1]) for v in st] for u in st])
    w,wt=W((1,1)),W(f); conf=np.array(list(itertools.product(range(4),repeat=y))); v=np.ones(len(conf))
    for j in range(y): v*=(wt if j==y-1 else w)[conf[:,j],conf[:,(j+1)%y]]
    K=np.ones((len(conf),len(conf)))
    for j in range(y): K*=w[conf[:,j][:,None],conf[:,j][None,:]]
    s=np.sqrt(v); ev=np.linalg.eigvalsh(s[:,None]*K*s[None,:]/4**y); assert ev[0]>-1e-11*ev[-1]; return np.clip(ev[::-1],0,None)
def traces(kind,par,ymax):
    tot={};neu={};top={}
    for y in range(1,ymax+1):
        if kind=="AT":
            ev=at_model(*par,y); L=max(v[0] for v in ev.values()); top[y]=L
            tot[y]=lambda x,ev=ev,L=L: sum(((v/L)**x).sum() for v in ev.values()); neu[y]=lambda x,e=(1,1),ev=ev,L=L: ((ev[e]/L)**x).sum()
        else:
            e1,e2=ising(par[0],y),ising(par[1],y); L1,L2=e1[1][0],e2[1][0]; top[y]=L1*L2
            f=lambda x,ev,L,ee: ((ev[ee]/L)**x).sum()
            tot[y]=lambda x,e1=e1,e2=e2,L1=L1,L2=L2: (f(x,e1,L1,1)+f(x,e1,L1,-1))*(f(x,e2,L2,1)+f(x,e2,L2,-1))
            neu[y]=lambda x,e=(1,1),e1=e1,e2=e2,L1=L1,L2=L2: f(x,e1,L1,e[0])*f(x,e2,L2,e[1])
    return tot,neu,top
wa=wb=wc=wd=we=sym=0.; used=used2=0
chars=((1,-1),(-1,1),(-1,-1))
runs=[("AT",(b,b2,g),6) for b,b2,g in ((.05,.05,.02),(.1,.1,.0),(.1,.05,.05),(.12,.12,.12),(.15,.15,.0),(.15,.1,.02),(.2,.2,.0),(.03,.03,.15))]
runs+=[("II",(b,b2),12) for b,b2 in ((.1,.1),(.15,.15),(.2,.2),(.2,.1),(.25,.25),(.3,.3),(.25,.15),(.33,.33))]
for kind,par,ymax in runs:
    tot,neu,top=traces(kind,par,ymax)
    F=lambda x,y: x*math.log(top[y])+math.log(tot[y](x))
    s=lambda x,y: tot[y](x)-1
    sn=lambda x,y: neu[y](x)-1
    for x in range(1,ymax+1):
        for y in range(1,ymax+1): sym=max(sym,abs(F(x,y)-F(y,x)))
    sc=lambda e,x,y: neu[y](x,e)
    def logA(k,x,y):                            # log Tr C^k T^x on the circle y, C^k = sum over characters of (-1)^(k.chi)
        v=neu[y](x)+sum(neu[y](x,e)*(e[0] if k[0] else 1)*(e[1] if k[1] else 1) for e in chars)
        return x*math.log(top[y])+math.log(v)
    ks=((0,0),(1,0),(0,1),(1,1))
    def excess(k,x,z,xmax=ymax):                # r_k(x;z): the trace over the slices of length z with twist k, time x, is A_k(z,x)
        # growth rate from the operator itself: A_k(z,x) = Tr T_k(z)^x; T_k(z) has the eigenvalues of the twisted transfer matrix
        ev=twisted[(k,z)]; return ((ev/ev[0])**x).sum()-1
    twisted={}
    for z in range(1,ymax//2+1):
        for k in ks: twisted[(k,z)]=twist_spectrum(kind,par,k,z)
        for k in ks:
            for x in range(1,ymax+1): sym=max(sym,abs(math.log((twisted[(k,z)]**x).sum())-logA(k,z,x)))
    for h in range(1,ymax//2+1):
        kap=2*F(h,2*h)-F(2*h,2*h)
        if kap>1/19: continue
        Q=2.4*kap; rho=max(2*Q*Q,10*sn(h,2*h))
        if rho<=.1:
            used+=1; i=0
            while 2*2**i*h<=ymax:
                M=2**i*h
                if sn(M,2*M)>1e-13: wb=max(wb,sn(M,2*M)/(.1*rho**(2**i)))
                if 4*M<=ymax:
                    p=2*F(2*M,2*M)-F(2*M,4*M)
                    r=(1+2*sn(M,2*M)+s(M,2*M)**2)*math.exp(p/2)*math.sqrt(1+s(2*M,4*M))-1
                    if r>1e-13: wa=max(wa,sn(M,4*M)/r)
                i+=1
        ps=max(2*logA(k,h,h)-logA(k,h,2*h) for k in ks)
        if ps>1/9: continue
        Qs=max(Q,2*ps)
        for e in chars:
            r0=max(4*Qs*Qs,5*sc(e,h,2*h))
            if r0>.1: continue
            used2+=1; i=0
            while 2*2**i*h<=ymax:
                M=2**i*h; eta=max(excess(k,2*M,M) for k in ks); we=max(we,eta/(.1*Qs**(2**(i+1))))
                wd=max(wd,sc(e,M,2*M)/(.2*r0**(2**i)))
                if 4*M<=ymax:
                    p=2*F(2*M,2*M)-F(2*M,4*M); S=s(M,2*M)
                    wc=max(wc,sc(e,M,4*M)/((2*sc(e,M,2*M)+S*S/2+eta*(1+S)**2)*math.exp(p/2)*math.sqrt(1+s(2*M,4*M))))
                i+=1
print("symmetry of F, and traces of the twisted transfer matrices against traces with insertions: %.1e"%sym)
print("seeds used:",used,"(neutral),",used2,"(single charges)")
print("(a) largest ratio %.4f"%wa); print("(b) largest ratio %.4f"%wb); print("(c) largest ratio %.4f"%wc); print("(d) largest ratio %.4f"%wd); print("(e) largest ratio %.4f"%we)
assert sym<1e-9 and max(wa,wb,wc,wd,we)<=1+1e-9
print("PASS")
