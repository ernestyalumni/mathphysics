# YM-GLUE19: check of the gradient of the search. Plaquette with four free links, fixed trial vector v; derivative of the Rayleigh quotient along a random direction, by differences and by the formula.
import sys, numpy as np; sys.path.insert(0, "."); import ladder as la; from geo import Box
la.BIN = "./boxgap"; B = Box((2, 2, 1, 1), False); rng = np.random.default_rng(1); na = 4; b = 1.0
def quot(V, v, seeds):
    r = []
    for s in seeds:
        Z = la.sample(B, b, V, 250000, s, field=True).reshape(-1, 2, na, 4); U, K = Z[:, 0].astype(float), Z[:, 1].astype(float); kn = np.linalg.norm(K, axis=2); c = K/kn[..., None]; k = b*kn; p, q = np.interp(k, la.kg, la.P), np.interp(k, la.kg, la.Qf); cv = np.einsum('mla,la->ml', c, v); n = (p*(v**2).sum(1)+q*cv**2).sum(1); f = (U*v).sum((1, 2)); r.append((n.mean(), f.var()))
    r = np.array(r); return r[:, 0].sum()/r[:, 1].sum(), np.std(r[:, 0]/r[:, 1], ddof=1)/np.sqrt(len(r))
for t in range(3):
    V = la.proj(rng.normal(size=(4, 4))*2, B.m*.8); v = rng.normal(size=(4, 4)); d = rng.normal(size=(4, 4)); d /= np.linalg.norm(d); h = .3
    (a, ea), (c, ec) = quot(V+h*d, v, range(10, 16)), quot(V-h*d, v, range(20, 26))
    # formula at fixed v: same expressions as in ladder.ray
    Z = np.concatenate([la.sample(B, b, V, 250000, s, field=True) for s in range(30, 34)], axis=1).reshape(-1, 2, na, 4); U, K = Z[:, 0].astype(float), Z[:, 1].astype(float); M = len(U); kn = np.linalg.norm(K, axis=2); cc = K/kn[..., None]; k = b*kn; p, q, dp, dq = (np.interp(k, la.kg, f) for f in (la.P, la.Qf, la.dP, la.dQ)); cv = np.einsum('mla,la->ml', cc, v); v2 = (v**2).sum(1); nn = (p*v2+q*cv**2).sum(1); Uc = U.reshape(M, -1)-U.reshape(M, -1).mean(0); f = Uc@v.ravel(); D = (f*f).mean(); R = nn.mean()/D
    g = b*((nn-nn.mean())@Uc/M-R*((f*f-D)@Uc/M)).reshape(na, 4); e = (b*(dp*v2+dq*cv**2))[..., None]*cc+(2*q*cv/kn)[..., None]*(v[None]-cv[..., None]*cc); g = (g+e.mean(0))/D
    print(f"quotient {R:.4f}; derivative by differences {(a-c)/(2*h):.5f} +- {np.hypot(ea, ec)/(2*h):.5f}, by the formula {(g*d).sum():.5f}")
