"""YM-R110n, Sections 2 and 3: the signs on the covers, the Gaussian numbers, the bounds.
A. G_c, holonomies ((S^2 q_1^j Q_k), T, q_3, q_4), Q_k = q_4^k3 q_3^k4: explicit matrices on the copies.  On each of the two
   covers with sides (c l, 2c l) the commutators of the side holonomies must be (-1)^j in the plane (1,2), (-1)^k3 in (1,3),
   (-1)^k4 in (1,4), -1 in (3,4), +1 in (2,3), (2,4).
B. Flat connections: the number of solutions (Omega_1..Omega_4) in Q_8 up to conjugation for each class (j,k).
C. Gaussian integrals on the lattice (M = 1) against exp(-kappa_a - kappa_b): log(G_(B,k)/G_B) for l = 2..16.
D. S_n(c), Q_c, rho_c and the bounds for the neutral gap; upper bounds from the two-point function of cos X(f).
E. Single charges: the covers of the box E = (c l, c l), the cost of doubling side 2 in the class k, S_a(c), r_a and the bounds.
F. The loop around directions 3 and 4 is, to first order, a field of color 3 with the lowest mass sqrt(2) pi/l: covariance from
   the quadratic form of the action (numerical derivative of the plaquettes) against the formula of the note."""
import numpy as np, itertools, math
I2=np.eye(2,dtype=complex); qi=np.array([[1j,0],[0,-1j]]); qj=np.array([[0,1],[-1,0]],dtype=complex)
kron=np.kron; q={1:kron(qi,I2),2:kron(qj,I2),3:kron(I2,qi),4:kron(I2,qj)}; one=np.eye(4,dtype=complex); dag=lambda a:a.conj().T
# A
for c in (3,5,7):
    n=2*c
    class El:                                   # element: translation (a,b) of the copies and a 4x4 matrix for every copy
        def __init__(s,a,b,m): s.a,s.b,s.m=a%n,b%n,m
        def __mul__(s,o): return El(s.a+o.a,s.b+o.b,[[s.m[(x+o.a)%n][(y+o.b)%n]@o.m[x][y] for y in range(n)] for x in range(n)])
        def inv(s): return El(-s.a,-s.b,[[dag(s.m[(x-s.a)%n][(y-s.b)%n]) for y in range(n)] for x in range(n)])
    const=lambda m: El(0,0,[[m]*n for _ in range(n)])
    S=El(1,0,[[one]*n for _ in range(n)]); T=El(0,1,[[q[2] if y==n-1 else one for y in range(n)] for x in range(n)])
    def power(g,k):
        r=const(one)
        for _ in range(k): r=r*g
        return r
    def sign(g):
        assert g.a==0 and g.b==0; out=set()
        for x in range(n):
            for y in range(n):
                v=g.m[x][y][0,0].real; assert np.abs(g.m[x][y]-round(v)*one).max()<1e-9; out.add(round(v))
        assert len(out)==1; return out.pop()
    comm=lambda a,b: sign(a*b*a.inv()*b.inv())
    for j,k3,k4 in itertools.product((0,1),repeat=3):
        h1=S*S*const(np.linalg.matrix_power(q[1],j)@np.linalg.matrix_power(q[4],k3)@np.linalg.matrix_power(q[3],k4))
        side={1:power(h1,c),2:power(T,n),3:const(q[3]),4:const(q[4])}
        want={(1,2):j,(1,3):k3,(1,4):k4,(2,3):0,(2,4):0,(3,4):1}
        for (m,v),w in want.items(): assert comm(side[m],side[v])==(-1)**w,(c,j,k3,k4,m,v)
        side[2]=power(T*T,c)                    # the box E = (c l, c l): holonomies (S^2 q_1^j Q_k, T^2, q_3, q_4)
        for (m,v),w in want.items(): assert comm(side[m],side[v])==(-1)**w,("E",c,j,k3,k4,m,v)
print("A. signs on the covers of B and E as stated for c = 3, 5, 7 and all eight classes")
# B
Q8=[s*m for s in (1,-1) for m in (I2,qi,qj,qi@qj)]
for j,k3,k4 in itertools.product((0,1),repeat=3):
    z={(0,1):j,(0,2):k3,(0,3):k4,(1,2):0,(1,3):0,(2,3):1}
    sol=[w for w in itertools.product(range(8),repeat=4) if all(np.abs(Q8[w[a]]@Q8[w[b]]-(-1)**e*Q8[w[b]]@Q8[w[a]]).max()<1e-9 for (a,b),e in z.items())]
    # up to conjugation in SU(2): Omega_3, Omega_4 can be brought to e_1, e_2; the solutions with this choice
    fix=[w for w in sol if np.abs(Q8[w[2]]-qi).max()<1e-9 and np.abs(Q8[w[3]]-qj).max()<1e-9]
    print("B. class j=%d k=(%d,%d): flat connections up to conjugation: %d"%(j,k3,k4,len(fix)))
    assert len(fix)==(0 if j else 4)
# C, D
def kap(c,parity,cut=40.):                      # sum over x = pi(m2/c,m3,m4), (m3,m4) = parity mod 2, of 2 log[(1+e^(-c|x|))/(1-e^(-c|x|))]
    tot=0.; y0=c*math.pi; R=(y0*math.sqrt(sum(parity))+cut)/y0; M=int(R)+1
    for m3 in range(-M,M+1):
        for m4 in range(-M,M+1):
            if (m3%2,m4%2)!=parity: continue
            for m2 in range(-int(c*R)-1,int(c*R)+2):
                y=y0*math.sqrt((m2/c)**2+m3*m3+m4*m4)
                if y<=y0*R: tot+=4*math.atanh(math.exp(-y))
    return tot
def lat(c,l,parity,shift):                      # sum of log|v|^2 over p1 in 2 pi (Z+shift/2)/(c l), p2 in 2 pi Z/(2 c l), p3, p4 of the given parity
    n=c*l; a=[2-2*math.cos(2*math.pi*(k+shift/2)/n) for k in range(n)]; b=[2-2*math.cos(math.pi*k/n) for k in range(2*n)]
    d=lambda par:[2-2*math.cos(math.pi*(2*k+par)/l) for k in range(l)]
    A=np.add.outer(np.add.outer(np.add.outer(a,b),d(parity[0])),d(parity[1])); return np.log(A).sum()
cls={1:(0,1),2:(1,0),3:(1,1)}                   # color -> parity of (m3,m4)
flip={(1,0):(1,3),(0,1):(2,3),(1,1):(1,2)}      # class k -> colors whose sign is changed by Omega_1
c=3; K={a:kap(c,cls[a]) for a in cls}
print("C. c = 3, log(G_(B,k)/G_B); limit -(kappa_a+kappa_b):",{k:"%.6f"%-sum(K[a] for a in v) for k,v in flip.items()})
for l in (2,4,8,16):
    print("   l = %2d:"%l,{k:"%.6f"%-sum(lat(c,l,cls[a],1)-lat(c,l,cls[a],0) for a in v) for k,v in flip.items()})
def C(t,w,L,mass2=math.pi**2):
    s=0.
    for k in range(-int(8/w*L/(2*math.pi))-1,int(8/w*L/(2*math.pi))+2):
        p=2*math.pi*k/L; om=math.sqrt(p*p+mass2); s+=math.exp(-p*p*w*w-t*om)/(2*om)/L
    return s
def upper(c,err,mass2=math.pi**2,odd=False):
    best=(99.,)
    for w in (.03,.06):
        tab={t:C(t,w,2*c,mass2) for t in [.25*j for j in range(1,4*(c-1)+1)]}; C0=C(0.,w,2*c,mass2)
        for a in (.5,1.,2.,4.,8.,16.,32.):
            G={t:math.exp(-a*C0)*(math.sinh(a*v) if odd else 2*math.sinh(a*v/2)**2) for t,v in tab.items()}
            for t1 in G:
                for t2 in G:
                    if t2>t1 and G[t2]>err: best=min(best,(math.log((G[t1]+err)/(G[t2]-err))/(t2-t1),t1,t2,a,w))
    return best
print("D.   c      K     kappa_inf     S_n(c)       rho_c    lower bound -log(rho_c)/c   upper bound for cos X (t1,t2)")
for c in (5,7,9,11,15,21,31,51,101):
    k={a:kap(c,cls[a]) for a in cls}; kt=sum(k.values()); u=[k[a]/2 for a in cls]
    # cosh cosh cosh + sinh sinh sinh - 1, stable
    e=[2*math.sinh(x/2)**2 for x in u]; cc=e[0]+e[1]+e[2]+e[0]*e[1]+e[0]*e[2]+e[1]*e[2]+e[0]*e[1]*e[2]
    base=cc+math.sinh(u[0])*math.sinh(u[1])*math.sinh(u[2])
    Sn=(1+base)*math.expm1(.5*math.log1p((.54*kt)**2))+base
    Q=2.4*kt; rho=max(2*Q*Q,10*Sn); copies=4*c*c; err=10*copies*Q
    up=upper(c,err) if err<1e-3 and c<=31 else None
    print("  %4d %6d   %.3e   %.3e   %.3e   %.4f   %s"%(c,copies,kt,Sn,rho,-math.log(rho)/c,"" if up is None else "%.3f (%.2f, %.2f)"%up[:3]))
print("     2 pi = %.4f"%(2*math.pi))
# E
def kapE(c,parity,f,cut=40.):                   # cost of doubling side 2 of (c l, c l) for one color, p_1 = 2 pi (m + f/2)/(c l)
    tot=0.; y0=c*math.pi*math.sqrt(sum(parity)); M=int((y0+cut)/(c*math.pi))+2; M1=int((y0+cut)/(2*math.pi))+2
    for m3 in range(-M,M+1):
        for m4 in range(-M,M+1):
            if (m3%2,m4%2)!=parity: continue
            for m1 in range(-M1,M1+1):
                y=c*math.pi*math.sqrt((2*(m1+f/2)/c)**2+m3*m3+m4*m4)
                if y<=y0+cut: tot+=4*math.atanh(math.exp(-y))
    return tot
print("E.   c      p_*         4 Q_*^2     S_a(c), color 1 = 2    color 3      -log(r_a)/c: color 1    color 3    (pi = %.4f, sqrt2 pi = %.4f)   upper bounds: color 1, color 3 (sin X, sin X_3)"%(math.pi,math.sqrt(2)*math.pi))
for c in (5,7,9,11,15,21,31,51,101):
    k={a:kap(c,cls[a],60.) for a in cls}; kt=sum(k.values()); u={a:k[a]/2 for a in cls}
    ps=max(sum(kapE(c,cls[a],1 if (kk!=(0,0) and a in flip[kk]) else 0) for a in cls) for kk in ((0,0),(1,0),(0,1),(1,1)))
    Qs=max(2.4*kt,2*ps); sh,ch=math.sinh,math.cosh; w=math.sqrt(1+(.54*kt)**2); S={}
    for a,b,d in ((1,2,3),(2,1,3),(3,1,2)): S[a]=(sh(u[a])*ch(u[b])*ch(u[d])+ch(u[a])*sh(u[b])*sh(u[d]))*w
    r={a:max(4*Qs*Qs,5*S[a]) for a in S}; assert abs(S[1]-S[2])<1e-9*S[1]
    # identity used for S_a: average over k of chi_a(k) exp(sum u - 2 sum over flipped u)
    for a in S: assert abs(sum((-1 if (kk!=(0,0) and a in flip[kk]) else 1)*math.exp(sum(u.values())-2*sum(u[x] for x in (flip[kk] if kk!=(0,0) else ()))) for kk in ((0,0),(1,0),(0,1),(1,1)))/4*w-S[a])<1e-15
    err=10*4*c*c*2.4*kt; up=["" if err>1e-3 or c>31 else "%.3f"%upper(c,err,m2,True)[0] for m2 in (math.pi**2,2*math.pi**2)]
    print("  %4d   %.3e   %.3e   %.3e             %.3e    %.4f                  %.4f    %s  %s"%(c,ps,4*Qs*Qs,S[1],S[3],-math.log(r[1])/c,-math.log(r[3])/c,*up))
# F
import sys, os
def mul(a,b):
    a0,av=a[...,0],a[...,1:]; b0,bv=b[...,0],b[...,1:]
    return np.concatenate([(a0*b0-(av*bv).sum(-1))[...,None],a0[...,None]*bv+b0[...,None]*av+np.cross(av,bv)],-1)
qinv=lambda a:a*np.array([1,-1,-1,-1.])
def flat(L,s1=1,s2=1):
    U=np.zeros(tuple(L)+(4,4)); U[...,0]=1
    U[L[0]-1,:,:,:,0]=np.array([s1,0,0,0]); U[:,L[1]-1,:,:,1]=np.array([s2,0,0,0])
    U[:,:,L[2]-1,:,2]=np.array([0,1,0,0]);  U[:,:,:,L[3]-1,3]=np.array([0,0,1,0]); return U
def plaq(U,m,n):
    A=U[...,m,:]; B=np.roll(U[...,n,:],-1,axis=m); C_=np.roll(U[...,m,:],-1,axis=n); D_=U[...,n,:]
    return mul(mul(A,B),mul(qinv(C_),qinv(D_)))
def eps(L,m,n):
    e=np.ones(tuple(L))
    if (m,n)==(2,3): e[:,:,L[2]-1,L[3]-1]=-1
    return e
def left(y,U): return mul(np.concatenate([np.sqrt(1-(y**2).sum(-1))[...,None],y],-1),U)
def loop34(U,L):                                # a_0 of the loop: once around direction 3, then once around direction 4, for every start
    H=U[...,2,:]
    for t in range(1,L[2]): H=mul(H,np.roll(U[...,2,:],-t,axis=2))
    for t in range(L[3]): H=mul(H,np.roll(U[...,3,:],-t,axis=3))
    return H[...,0]
worst=0
for L in ((2,2,2,2),(3,2,2,2),(2,2,3,2),(2,2,2,3)):
    U0=flat(L); N=int(np.prod(L))*12; h=1e-5; rows=[]; J=[]
    assert np.abs(loop34(U0,L)).max()<1e-12
    for i in range(N):
        out=[]
        for sg in (1,-1):
            y=np.zeros(N); y[i]=sg*h; U=left(y.reshape(tuple(L)+(4,3)),U0)
            out.append((np.concatenate([(eps(L,m,n)[...,None]*plaq(U,m,n))[...,1:].ravel() for m in range(4) for n in range(m+1,4)]),loop34(U,L).ravel()))
        rows.append((out[0][0]-out[1][0])/(2*h)); J.append((out[0][1]-out[1][1])/(2*h))
    d=np.array(rows).T; J=np.array(J).T; w,V=np.linalg.eigh(d.T@d); z=w<1e-7
    assert z.sum()==3*np.prod(L) and np.abs(J@V[:,z]).max()<1e-6
    Cv=(J@V[:,~z]/w[~z])@(V[:,~z].T@J.T)
    X=np.array(list(itertools.product(*map(range,L)))); P=np.zeros((len(X),len(X)))
    for m1,m2,m3,m4 in itertools.product(*map(range,L)):
        p=np.array([2*np.pi*m1/L[0],2*np.pi*m2/L[1],2*np.pi*(m3+.5)/L[2],2*np.pi*(m4+.5)/L[3]]); v2=2-2*np.cos(p)
        P+=np.cos(((X[:,None,:]-X[None,:,:])*p).sum(-1))*4*(1/v2[2]+1/v2[3])/v2.sum()/np.prod(L)
    err=np.abs(Cv-P).max()/np.abs(P).max(); worst=max(worst,err); print("F.",L,"relative error %.1e"%err)
assert worst<1e-6
# normalization of X_3 for f = 1 on the cube of side n: n_P^2 sum_(x,y) w(x) w(y) Cov(x-y) = 1/(2 n^2 |v_3|^2) -> 1/(2 pi^2)
for n in (2,3,4,8,64):
    s=2*math.sin(math.pi/(2*n)); var=2*math.sin(math.pi/(2*n))**2/n**6*(1/n**4)*4*(n**4/4)**2*8/(s*s*2*s*s)
    if n<=4:
        r=np.arange(n); w=np.cos(np.pi*r/n); W=np.zeros((n,)*4)+np.multiply.outer(np.ones((n,n)),np.multiply.outer(w,w)); cov=0.
        for m1,m2,m3,m4 in itertools.product(range(n),repeat=4):
            p=[2*np.pi*m1/n,2*np.pi*m2/n,2*np.pi*(m3+.5)/n,2*np.pi*(m4+.5)/n]; v2=[2-2*math.cos(x) for x in p]
            a=np.einsum('abcd,a,b,c,d->',W,*[np.exp(1j*x*r) for x in p]); cov+=abs(a)**2*4*(1/v2[2]+1/v2[3])/sum(v2)/n**4
        assert abs(cov*2*math.sin(math.pi/(2*n))**2/n**6-var)<1e-12*var
    print("F. variance of X_3(1), side %d: %.6f"%(n,var))
print("   1/(2 pi^2) = %.6f"%(1/(2*math.pi**2))); print("PASS")
