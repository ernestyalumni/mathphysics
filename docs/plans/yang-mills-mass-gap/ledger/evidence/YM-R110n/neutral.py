"""YM-R110n, Sections 2 and 3: the signs on the covers, the Gaussian numbers, the bounds.
A. G_c, holonomies ((S^2 q_1^j Q_k), T, q_3, q_4), Q_k = q_4^k3 q_3^k4: explicit matrices on the copies.  On each of the two
   covers with sides (c l, 2c l) the commutators of the side holonomies must be (-1)^j in the plane (1,2), (-1)^k3 in (1,3),
   (-1)^k4 in (1,4), -1 in (3,4), +1 in (2,3), (2,4).
B. Flat connections: the number of solutions (Omega_1..Omega_4) in Q_8 up to conjugation for each class (j,k).
C. Gaussian integrals on the lattice (M = 1) against exp(-kappa_a - kappa_b): log(G_(B,k)/G_B) for l = 2..16.
D. S_n(c), Q_c, rho_c and the bounds for the neutral gap; upper bounds from the two-point function of cos X(f)."""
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
print("A. signs on the covers as stated for c = 3, 5, 7 and all eight classes")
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
def C(t,w,L):
    s=0.
    for k in range(-int(8/w*L/(2*math.pi))-1,int(8/w*L/(2*math.pi))+2):
        p=2*math.pi*k/L; om=math.sqrt(p*p+math.pi**2); s+=math.exp(-p*p*w*w-t*om)/(2*om)/L
    return s
def upper(c,err):
    best=(99.,)
    for w in (.03,.06):
        tab={t:C(t,w,2*c) for t in [.25*j for j in range(1,4*(c-1)+1)]}; C0=C(0.,w,2*c)
        for a in (.5,1.,2.,4.,8.,16.,32.):
            G={t:math.exp(-a*C0)*2*math.sinh(a*v/2)**2 for t,v in tab.items()}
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
print("     2 pi = %.4f"%(2*math.pi)); print("PASS")
