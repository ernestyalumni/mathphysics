# YM-GLUE19: exact check of Propositions 1 and 2 on a ring of N three-valued spins: value 2 is rare and couples strongly to an equal neighbor, so pins 2 are bad.
# (1)     ||Hf||^2 >= sum_l <P_l f, (L_l + W_l) P_l f>,  L_l = sum over l' far from l of c(l,l') P_l',  c = 1 - N(l,l')/N1,  W_l = (1/N1) sum_{b with l} (g_b - 1/n)
# kappa   = lowest eigenvalue of L_l + W_l on L^2 of all spins (this includes every value of l and its two neighbors, which L_l does not move)
# phi     = kappa from the explicit function phi = 1 + A * (number of far sites with the rare value): min over states of (L_l phi + W_l phi)/phi, best A
# ceiling = min over values of l and its two neighbors of the conditional mean of W_l: kappa cannot be larger
import numpy as np, itertools
def run(N, n, rare, J, J2, q=3):
    D = q**N; S = np.array(list(itertools.product(range(q), repeat=N))); a = np.array([1, 1, rare]); M = np.array([[J, -J, 0], [-J, J, 0], [0, 0, J2]])
    w = np.prod(a[S], axis=1)*np.exp(sum(M[S[:, i], S[:, (i+1) % N]] for i in range(N))); mu = w/w.sum(); r = np.sqrt(mu); pw = q**np.arange(N-1, -1, -1); idx = np.arange(D); P = []
    for l in range(N):  # P_l = 1 - E_l in the orthonormal basis sqrt(mu)
        base = idx-S[:, l]*pw[l]; z = sum(mu[base+k*pw[l]] for k in range(q)); E = np.zeros((D, D))
        for k in range(q): j = base+k*pw[l]; E[idx, j] += r*r[j]/z
        P.append(np.eye(D)-E)
    H = sum(P); boxes = [[(b+i) % N for i in range(n)] for b in range(N)]; cnt = np.array([[sum(i in b and j in b for b in boxes) for j in range(N)] for i in range(N)]); N0, N1 = n, n-1; G = []
    for b in boxes:
        hb = sum(P[l] for l in b); key = idx-sum(S[:, l]*pw[l] for l in b); g = np.zeros(D)
        for y in np.unique(key): J_ = np.flatnonzero(key == y); g[J_] = np.linalg.eigvalsh(hb[np.ix_(J_, J_)])[1]
        G.append(g)
    far = lambda l: [c for c in range(N) if (c-l) % N not in (0, 1, N-1)]; Lop = lambda l: sum((1-cnt[l, c]/N1)*P[c] for c in far(l)); Wf = lambda l: sum(G[i]-1/n for i, b in enumerate(boxes) if l in b)/N1
    R = sum(P[l]@(Lop(l)+np.diag(Wf(l)))@P[l] for l in range(N)); err = np.linalg.eigvalsh(H@H-R)[0]; true = np.linalg.eigvalsh(H)[1]; gn = min(g.min() for g in G)
    L0, W0 = Lop(0), Wf(0); kap = np.linalg.eigvalsh(L0+np.diag(W0))[0]; op = L0*r[None, :]/r[:, None]; phi = lambda A: 1+A*(S[:, far(0)] == 2).sum(1); ex = max(((op@phi(A)+W0*phi(A))/phi(A)).min() for A in (0, .1, .2, .3, .5, 1, 2, 3, 5, 10, 30, 100)); fr = S[:, 0]*9+S[:, 1]*3+S[:, N-1]; ceil = min((W0*mu)[fr == k].sum()/mu[fr == k].sum() for k in range(27))
    assert err > -1e-9 and ex <= kap+1e-9 and kap <= ceil+1e-9 and max(kap, ex) <= true+1e-9
    print(f"ring {N}, box {n} (threshold {1/n:.3f}), rare weight {rare}, J {J}, J2 {J2}: box gap worst {gn:.4f} mean {np.mean([(g*mu).sum() for g in G]):.4f}; all pins {(N0/N1)*(gn-1/n):+.4f}; phi {ex:+.4f}; kappa {kap:+.4f}; ceiling {ceil:+.4f}; gap of H {true:.4f}; lowest eigenvalue of (1) {err:.0e}", flush=True)
for a in ((6, 2, .1, .2, 0.), (6, 2, .02, .2, 3.), (6, 2, .002, .2, 3.), (6, 3, .02, .2, 3.), (6, 3, .002, .2, 3.), (6, 3, .02, .3, 4.), (6, 3, .01, .2, 3.4)): run(*a)
