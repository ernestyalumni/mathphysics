"""Usage: python3 norms.py [number of models] [seed].
||S_{prod_{c in B} F_c}|| <= (X^(1/4) N0(F))^|B| lam0(y) for signed cell functions F of spins and flux, |B| = 1, 2, 3 (one copy, K = 1).
S acts on the sum of the two flux sectors, so its norm is the larger one of the norms in the two sectors."""
import numpy as np, sys, warnings
warnings.filterwarnings("ignore")
import toy
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 4711)
worst = {1: np.inf, 2: np.inf, 3: np.inf}; tight = []
for it in range(int(sys.argv[1]) if len(sys.argv) > 1 else 300):
    m = toy.Toy(rng, 2, 10**rng.uniform(-3,-0.2), rng.uniform(0.05,0.9))
    ev = {(y,sg): np.sort(np.linalg.eigvals(m.T(y,sg)).real)[::-1] for y in (2,4,8) for sg in (1,-1)}
    lam0 = {y: ev[(y,1)][0] for y in (2,4,8)}
    s8 = np.sum((ev[(8,1)][1:]/lam0[8])**8)
    p = np.log(lam0[8])/8 - np.log(1+s8)/64
    Z22 = sum(np.sum(ev[(2,sg)]**2) for sg in (1,-1))
    k0 = (Z22*np.exp(-4*p))**0.25
    Fp = rng.normal(size=(2,)*4)*m.g; Fm = rng.normal(size=(2,)*4)*m.u*m.g
    t = 0.0
    for sg in (1,-1):
        W = Fp+sg*Fm; A = m.mat(2,[W, toy.refl2(W)]); t += np.trace(A@A.T)
    N0 = (t/Z22)**0.25
    for y in (4,8):
        for B in ((0,),(0,1),(0,2),(1,2,3)):
            nn = 0.0
            for sg in (1,-1):
                base = m.g*(1+sg*m.u); Ws = [base]*y
                for c in B:
                    w = Fp+sg*Fm; Ws[c] = toy.refl2(w) if c%2 else w
                nn = max(nn, np.linalg.norm(m.mat(y,Ws),2))
            marg = len(B)*np.log(k0*N0)+np.log(lam0[y])-np.log(nn)
            worst[len(B)] = min(worst[len(B)], marg)
print("smallest margin (log) for |B| = 1, 2, 3:", {k: round(float(v),4) for k,v in worst.items()})
