"""Usage: python3 toy.py [number of models] [seed].  Test models for Sections 4 to 6 of the note: 2D Z2 gauge field with neutral spins, cells = plaquettes.
Sites carry phi in {0..q-1}.  Plaquette with corners (a,b;c,d) (row t: a=phi(t,i), b=phi(t,i+1); row t+1: c, d) and flux f=+1/-1
has the weight g(a,b,c,d) for f=+1 and u(a,b,c,d) g(a,b,c,d) for f=-1.  g, u are invariant under both reflections and the exchange of
the two directions, links carry a symmetric weight.  So the model is reflection positive in planes of sites, in both directions.
Sum over the gauge field: in the sector s = +1/-1 of electric flux every plaquette has the weight g (1 + s u) (common factor dropped).
T_s(y): transfer matrix on the circle y.  Unit of length: one cell = one plaquette, w = 1, base box = 2 x 2 (4 cells)."""
import numpy as np, itertools, sys, warnings
warnings.filterwarnings("ignore")

def sym4(rng, q, lo, hi):
    t = rng.uniform(lo, hi, size=(q,)*4)          # t[a,b,c,d]
    out = np.zeros_like(t)
    # symmetries of the square with corners a b / c d : (a,b,c,d)->(b,a,d,c), (c,d,a,b), (a,c,b,d)
    perms = set()
    gens = [(1,0,3,2),(2,3,0,1),(0,2,1,3)]
    todo = [(0,1,2,3)]
    while todo:
        p = todo.pop()
        if p in perms: continue
        perms.add(p)
        for h in gens: todo.append(tuple(p[h[i]] for i in range(4)))
    for p in perms: out += np.transpose(t, p)
    return out/len(perms)

class Toy:
    def __init__(s, rng, q, umax, spread):
        s.q = q
        s.g = np.exp(sym4(rng, q, -spread, spread))
        s.u = sym4(rng, q, 0.2*umax, umax)
        B = rng.uniform(-spread, spread, size=(q,q)); s.B = np.exp((B+B.T)/2)     # link weight, all links
        s.cache = {}
    def states(s, y):
        return np.array(list(itertools.product(range(s.q), repeat=y)))
    def mat(s, y, W):
        """matrix over row states with the cell weights W[i][a,b,c,d], i=0..y-1 (row links split evenly, vertical links full)"""
        S = s.states(y); n = len(S)
        lr = np.ones(n)
        for i in range(y): lr *= s.B[S[:,i], S[:,(i+1)%y]]
        M = np.ones((n,n))
        for i in range(y):
            j = (i+1)%y
            M *= W[i][S[:,i][:,None], S[:,j][:,None], S[:,i][None,:], S[:,j][None,:]]
            M *= s.B[S[:,i][:,None], S[:,i][None,:]]
        r = np.sqrt(lr)
        return r[:,None]*M*r[None,:]
    def T(s, y, sign):
        if (y,sign) not in s.cache: s.cache[(y,sign)] = s.mat(y, [s.g*(1+sign*s.u)]*y)
        return s.cache[(y,sign)]

def tr_pow(M, k):
    ev = np.linalg.eigvals(M); return np.sum(ev**k).real

def refl2(W):      # reflection in direction 2 of a cell function: a<->b, c<->d
    return np.transpose(W, (1,0,3,2))
def refl1(W):      # reflection in time: a<->c, b<->d
    return np.transpose(W, (2,3,0,1))

if __name__ == "__main__":
    rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 20261226)
    worst = {"identity":0.0, "double":np.inf, "c":np.inf, "chess":np.inf, "norm":np.inf}
    ntest = int(sys.argv[1]) if len(sys.argv)>1 else 200
    lin = []
    for it in range(ntest):
        q = 2; umax = 10**rng.uniform(-3,-0.7); m = Toy(rng, q, umax, rng.uniform(0.05,0.6))
        lam = {}
        for y in (2,4,8):
            for sg in (1,-1):
                ev = np.linalg.eigvals(m.T(y,sg)).real; ev = ev[np.argsort(-np.abs(ev))]; lam[(y,sg)] = ev
        L0 = {y: lam[(y,1)][0] for y in (2,4,8)}; L1 = {y: lam[(y,-1)][0] for y in (2,4,8)}
        def s_exc(t, y):   # sum over the excited states of the even sector, time t, circle y
            r = lam[(y,1)]/lam[(y,1)][0]; return np.sum(r[1:]**t)
        for y in (2,4):
            gam = 2*np.log(L0[y]) - np.log(L0[2*y])
            rhs = (np.log(1+s_exc(y,2*y)) - np.log(1+s_exc(2*y,y)))/y
            worst["identity"] = max(worst["identity"], abs(gam-rhs))
            dE = {z: np.log(L0[z]/L1[z]) for z in (2,4,8)}
            worst["double"] = min(worst["double"], dE[2*y]-2*dE[y]+np.log(1+s_exc(y,2*y))/y)
        # detector O = 1{f=-1} c0/u, c0 = min u ; e = O - c0 flip.  Cell weights summed over the flux in the sector s:
        c0 = m.u.min()
        eW = -c0*m.u*m.g                      # the same in both sectors
        # partition function of class a on the box (X,y): sum of the two sectors (one gauge copy), normalized per cell with 1
        def Za(X,y): return np.sum(lam[(y,1)]**X)+np.sum(lam[(y,-1)]**X)
        def filled(W, X, y, both):            # all cells filled with W (reflected alternately)
            Wr = [W if i%2==0 else refl2(W) for i in range(y)]
            A = m.mat(y, Wr); P = np.linalg.matrix_power(A@A.T, X//2); t = np.trace(P); return 2*t if both else t
        Z22 = Za(2,2)
        # pressure per cell from the even sector: use y=8 with its known error as lower bound of Z
        p_inf = np.log(L0[8])/8 - np.log(1+s_exc(8,8))/64     # below the true value up to tiny terms
        kap0 = (Z22*np.exp(-4*p_inf))**0.25
        Ne = (filled(eW,2,2,True)/Z22)**0.25
        eta = kap0*Ne/c0
        for y in (2,4,8):
            M = y
            rhs = (1+2*c0)**M/(1+(1+2*c0*(1+eta))**M-(1+2*c0)**M)
            worst["c"] = min(worst["c"], np.log(L0[y]/L1[y])-np.log(rhs))
            if umax < 3e-3: lin.append((np.log(L0[y]/L1[y])/(2*c0*M), np.log(rhs)/(2*c0*M), eta))
            # operator norm of one insertion of e on the circle y against kap0*Ne*lam0
            W = [m.g*(1+m.u)]*y; Wm = [m.g*(1-m.u)]*y
            for WW in (W, Wm):
                WW = list(WW); WW[0] = eW
                nn = np.linalg.norm(m.mat(y,WW),2)
                worst["norm"] = min(worst["norm"], np.log(kap0*Ne*L0[y]/nn))
        # chessboard with random SIGNED cell functions (depending on spins and flux): products on the box (4,4) against the base box
        Fs = []
        for r in range(3):
            Fp = rng.normal(size=(q,)*4); Fm = rng.normal(size=(q,)*4)*m.u
            Fs.append((Fp*m.g, Fm*m.g))        # weights of f=+1, f=-1 with the insertion
        def filled_fl(F, X, y):                # class a: average of the two sectors: sum over s of prod (Fp + s Fm)
            return sum(filled(F[0]+sg*F[1], X, y, False) for sg in (1,-1))
        N22 = [ (filled_fl(F,2,2)/Z22)**0.25 for F in Fs ]
        N44 = [ (filled_fl(F,4,4)/Za(4,4))**(1/16) for F in Fs ]
        kap44 = (Z22**4/Za(4,4))**(1/16)
        worst["chess"] = min(worst["chess"], min(np.log(kap44*a/b) for a,b in zip(N22,N44)))
        # one expectation of a mixed product on (4,4): cells (0,0):F0, (1,2):F1, (3,3):F2
        val = 0.0
        for sg in (1,-1):
            rows = []
            base = m.g*(1+sg*m.u)
            for t in range(4):
                W = [base]*4
                for (tt,i,r) in ((0,0,0),(1,2,1),(3,3,2)):
                    if tt==t:
                        w = Fs[r][0]+sg*Fs[r][1]
                        if i%2: w = refl2(w)
                        if t%2: w = refl1(w)
                        W = list(W); W[i] = w
                rows.append(m.mat(4,W))
            val += np.trace(rows[0]@rows[1]@rows[2]@rows[3])
        worst["chess"] = min(worst["chess"], np.log(np.prod(N44)/abs(val/Za(4,4))))
    print("models:", ntest)
    print("exact identity 2 log l0(y) - log l0(2y) = (1/y) log[(1+s(y;2y))/(1+s(2y;y))]: largest deviation %.2e" % worst["identity"])
    print("dE(2y) - 2 dE(y) + (1/y) log(1+s(y;2y)) >= 0: smallest value %.3e" % worst["double"])
    print("bound (c) for log(l0/l1): smallest margin %.3e" % worst["c"])
    print("chessboard and passage to larger boxes, signed functions: smallest margin (log) %.3e" % worst["chess"])
    print("operator norm of one signed insertion <= kap0 N0 l0: smallest margin (log) %.3e" % worst["norm"])
    lin = np.array(lin)
    if len(lin): print("small u: true/(2 c0 M) mean %.3f, bound/(2 c0 M) mean %.3f, eta mean %.4f, max %.4f" % (lin[:,0].mean(), lin[:,1].mean(), lin[:,2].mean(), lin[:,2].max()))
