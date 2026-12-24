"""YM-R110t, Propositions 2 and 3 on exactly solvable models.
2D clock models on periodic Z_x x Z_y with the same weight in both directions: F(x,y) = log Z is symmetric and
Z is the trace of powers of a nonnegative transfer matrix in both directions, as for A_e in the note.
Checks (all sizes with y <= ymax):
 (P2) if kappa = 2F(h,2h) - F(2h,2h) <= 1/19:  s(M;y) <= .46 Q^(2^i), (l2/l1)^h <= Q for 2M <= y <= 4M, M = 2^i h
 (P3) K = 1: |<A>_(L1,L2) - <A>_infty| <= 3 Q^(2^i) |A|_sup, A a function of the 2 x 2 block, h >= 1, widths <= M
Each check prints the largest ratio (left side)/(right side); it must not exceed 1.
"""
import numpy as np, itertools, math
def transfer(q,beta,y):
    ang=2*np.pi*np.arange(q)/q
    w=np.exp(beta*np.cos(ang[:,None]-ang[None,:]))
    conf=np.array(list(itertools.product(range(q),repeat=y)))
    v=np.ones(len(conf))
    for j in range(y): v*=w[conf[:,j],conf[:,(j+1)%y]]
    K=np.ones((len(conf),len(conf)))
    for j in range(y): K*=w[conf[:,j][:,None],conf[:,j][None,:]]
    s=np.sqrt(v); return conf,(s[:,None]*K*s[None,:])/q**y
worst=dict(sym=0.,P2a=0.,P2b=0.,P3=0.); used=0
rng=np.random.default_rng(3)
for q,beta,ymax in [(2,.05,10),(2,.1,10),(2,.15,10),(2,.2,10),(3,.1,6),(3,.2,6),(4,.15,5),(2,.25,10),(3,.3,6)]:
    ev={};op={};conf={}
    for y in range(1,ymax+1):
        conf[y],T=transfer(q,beta,y); e,V=np.linalg.eigh(T); assert e[0]>-1e-12*e[-1]; e=np.clip(e[::-1],0,None); ev[y]=e; op[y]=(T,V[:,-1])
    F=lambda x,y: math.log((ev[y]**x).sum())
    for x in range(1,ymax+1):
        for y in range(1,ymax+1): worst['sym']=max(worst['sym'],abs(F(x,y)-F(y,x)))
    s=lambda t,y: ((ev[y]/ev[y][0])**t).sum()-1
    for h in range(1,ymax//2+1):
        kap=2*F(h,2*h)-F(2*h,2*h)
        if kap>1/19: continue
        used+=1; Q=2.4*kap; i=0
        while 2*2**i*h<=ymax:
            M=2**i*h
            for y in range(2*M,min(4*M,ymax)+1):
                if s(M,y)>1e-13: worst['P2a']=max(worst['P2a'],s(M,y)/(.46*Q**(2**i)))
                worst['P2b']=max(worst['P2b'],(ev[y][1]/ev[y][0])**h/Q)
            # one observable on two neighbouring time slices and two neighbouring sites (widths 1 <= M)
            f=rng.normal(size=(q,q,q,q)); f/=np.abs(f).max()
            def mean(L1,y):
                T=op[y][0]/ev[y][0]; c=conf[y]
                S=T*f[c[:,0][:,None],c[:,1][:,None],c[:,0][None,:],c[:,1][None,:]]
                if L1 is None: v=op[y][1]; return v@S@v
                P=np.linalg.matrix_power(T,L1-1); return (S*P.T).sum()/(1+s(L1,y))
            ref=mean(None,ymax)   # longest circle, infinite time; its own error is below the bound for i+1
            for y in range(2*M,ymax+1):
                for L1 in list(range(2*M,ymax+1))+[None]:
                    d=abs(mean(L1,y)-ref)
                    if d>1e-12: worst['P3']=max(worst['P3'],d/(3*Q**(2**i)))
            i+=1
print("seeds used:",used)
for k,v in worst.items(): print(k,"%.3e"%v)
assert worst['sym']<1e-9 and worst['P2a']<=1 and worst['P2b']<=1 and worst['P3']<=1
print("PASS")
