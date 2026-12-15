#!/usr/bin/env python3
# YM-R428 blind reducer. Usage: python3 -I reduce.py FILE.csv [FILE.csv ...]
# Core files hold at least one cell outside the replay set. Replay files hold only L=2,3 with n=2,3.
# Reads only the given files. Writes nothing. Table and verdicts go to stdout, diagnostics to stderr.
import sys, csv, math
import numpy as np

BETAS = [0.1, 0.3, 0.6, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0]
HEADER = "beta,L,n,e,x,z,re,rx,rz".split(",")
CORE = ({(L, n) for L in (2, 3) for n in range(2, 7)} | {(4, n) for n in (2, 3, 4)}
        | {(5, 2), (6, 2), (5, 3)})
REPLAY = {(L, n) for L in (2, 3) for n in (2, 3)}
ORACLE = {(2, 2), (2, 3), (3, 2)}  # dense oracle where q**L <= 512 (all width 2, plus L=3 n=2)
TOL, RES = 2e-7, 1e-8
_cache = {}

def oracle(bi, L, n):
    """Independent dense T = D K^(x)L D, eigh, and reflection-sector eigenvalues."""
    if (bi, L, n) in _cache: return _cache[(bi, L, n)]
    beta = BETAS[bi]
    zs, wz = np.polynomial.legendre.leggauss(n)
    S = np.array([[math.sqrt(1 - z * z) * math.cos(j * math.pi / n),
                   math.sqrt(1 - z * z) * math.sin(j * math.pi / n), z] for z in zs for j in range(2 * n)])
    w = np.repeat(wz, 2 * n) / (4 * n)
    q = len(w); N = q ** L
    K = np.sqrt(np.outer(w, w)) * np.exp(beta * (S @ S.T))
    Kt = np.ones((1, 1))
    for _ in range(L): Kt = np.kron(Kt, K)
    idx = np.unravel_index(np.arange(N), (q,) * L)  # C order matches kron order
    bond = sum(np.einsum('ij,ij->i', S[idx[i]], S[idx[(i + 1) % L]]) for i in range(L))  # cyclic; L=2 counts both directed bonds
    d = np.exp(0.5 * beta * bond)
    T = d[:, None] * Kt * d[None, :]
    sw = d * np.sqrt(np.prod(w[np.array(idx)], axis=0))
    ev, U = np.linalg.eigh(T); ev, U = ev[::-1], U[:, ::-1]
    def limit(f):  # eigenvalue the power iteration reaches: largest one with overlap on the start vector
        v = sw * f; c = np.abs(U.T @ v) / np.linalg.norm(v)
        return ev[int(np.argmax(c > 1e-9))]
    o = {'e': limit(1.0), 'gap0': ev[0] - ev[1], 'top': ev[1:4], 'ev': ev}
    for nm, c, sg in (('x', 0, (-1, 1, 1)), ('y', 1, (1, -1, 1)), ('z', 2, (1, 1, -1))):
        tgt = S * np.array(sg)  # paired grid point under the reflection
        perm = np.array([np.argmin(np.abs(S - t).sum(1)) for t in tgt])
        assert np.abs(S[perm] - tgt).max() < 1e-10
        r = np.ravel_multi_index(tuple(perm[ix] for ix in idx), (q,) * L)
        assert np.abs(T[np.ix_(r, r)] - T).max() < 1e-12 * ev[0]
        a = np.nonzero(np.arange(N) < r)[0]; b = r[a]  # odd subspace basis (e_a - e_Ra)/sqrt2
        M = 0.5 * (T[np.ix_(a, a)] - T[np.ix_(a, b)] - T[np.ix_(b, a)] + T[np.ix_(b, b)])
        o[nm] = limit(sum(S[idx[i], c] for i in range(L)))
        o['odd' + nm] = np.linalg.eigvalsh(M)[-1]
        o['rank' + nm] = int(np.sum(ev > o['odd' + nm] * (1 + 1e-9)))
    _cache[(bi, L, n)] = o
    return o

def bad_row(v):
    e, x, z, re_, rx, rz = v
    if not all(math.isfinite(t) for t in v): return "nonfinite"
    if not (0 < x < e and 0 < z < e): return "need 0<x,z<e"
    if min(re_, rx, rz) < 0 or max(re_, rx, rz) > RES: return "residual negative or unconverged"
    return None

def check(core, rep):
    P = []
    need = {(b, L, n) for b in range(9) for L, n in CORE}
    rneed = {(b, L, n) for b in range(9) for L, n in REPLAY}
    P += ["missing core cell %s" % (k,) for k in sorted(need - set(core))]
    P += ["missing replay cell %s" % (k,) for k in sorted(rneed - set(rep))]
    for tag, D in (("core", core), ("replay", rep)):
        for k, v in sorted(D.items()):
            m = bad_row(v)
            if m: P.append("invalid %s row %s: %s" % (tag, k, m))
            if (k[1], k[2]) in ORACLE and all(math.isfinite(t) for t in v) and min(v[:3]) > 0:
                o = oracle(*k)
                if not (o['e'] > max(o['x'], o['z']) and o['gap0'] > 1e-9 * o['e']):
                    P.append("oracle ordering failure %s %s" % (tag, k))
                for i, nm in enumerate("exz"):
                    if abs(v[i] - o[nm]) > TOL * o[nm]:
                        P.append("oracle eigenvalue mismatch %s %s %s: %.12g vs %.12g" % (tag, k, nm, v[i], o[nm]))
                for i, nm in ((1, "x"), (2, "z")):
                    if abs(math.log(v[0] / v[i]) - math.log(o['e'] / o[nm])) > TOL:
                        P.append("oracle gap mismatch %s %s %s" % (tag, k, nm))
    for k, v in sorted(rep.items()):
        if k in core:
            for i, nm in enumerate("exz"):
                if abs(v[i] - core[k][i]) > TOL * max(abs(v[i]), abs(core[k][i])):
                    P.append("replay mismatch %s %s" % (k, nm))
    return P

def load(path, core, rep, P):
    try:
        with open(path, newline="") as f: rd = list(csv.reader(f))
    except (OSError, UnicodeError, csv.Error) as ex:
        P.append("%s: unreadable (%s)" % (path, ex)); return
    if not rd or rd[0] != HEADER:
        P.append("%s: bad header" % path); return
    rows = {}
    for ln, r in enumerate(rd[1:], 2):
        try:
            if len(r) != 9: raise ValueError("need 9 fields")
            bs, L, n = float(r[0]), int(r[1]), int(r[2])
            v = tuple(float(t) for t in r[3:])
            bi = [i for i, t in enumerate(BETAS) if abs(bs - t) < 1e-9]
            if len(bi) != 1 or (L, n) not in CORE: raise ValueError("not a registered cell")
        except ValueError as ex:
            P.append("%s:%d invalid row (%s)" % (path, ln, ex)); continue
        k = (bi[0], L, n)
        if k in rows: P.append("%s:%d duplicate cell %s" % (path, ln, k))
        else: rows[k] = v
    if not rows:
        P.append("%s: no rows" % path); return
    isrep = all((k[1], k[2]) in REPLAY for k in rows)
    if not isrep and len({k[1] >= 4 for k in rows}) > 1:
        P.append("%s: core file mixes L<=3 and L>=4" % path); return
    tgt = rep if isrep else core
    for k, v in rows.items():
        if k in tgt: P.append("%s: duplicate cell %s across files" % (path, k))
        else: tgt[k] = v

def main(paths):
    P, core, rep = [], {}, {}
    if not paths: P.append("no input files")
    for p in paths: load(p, core, rep, P)
    P += check(core, rep)
    if not P:  # injected faults must be detected: one missing row, one 1% small-box x change
        c1 = dict(core); del c1[sorted(core)[0]]
        c2 = dict(core); v = list(c2[(4, 2, 3)]); v[1] *= 1.01; c2[(4, 2, 3)] = tuple(v)
        if not any(p.startswith("missing core") for p in check(c1, rep)): P.append("self-test: missing row undetected")
        if not any("oracle" in p for p in check(c2, rep)): P.append("self-test: 1% x change undetected")
    if P:
        print("JOINT DECISION WITHHELD. Problems:\n" + "\n".join(P[:200]), file=sys.stderr); sys.exit(1)
    for k in sorted(core):
        if (k[1], k[2]) in ORACLE:
            o = oracle(*k); names = sorted("xyz", key=lambda s: -o['odd' + s])
            tri = bool(np.allclose(sorted([o['oddx'], o['oddy'], o['oddz']], reverse=True), o['top'], rtol=TOL, atol=0))
            print("# oracle beta=%g L=%d n=%d odd-order %s ranks x,y,z=%d,%d,%d triplet=next3 %s start==oddsector x:%s z:%s" % (
                BETAS[k[0]], k[1], k[2], ">".join(names), o['rankx'], o['ranky'], o['rankz'], tri,
                abs(o['x'] - o['oddx']) < TOL * o['x'], abs(o['z'] - o['oddz']) < TOL * o['z']), file=sys.stderr)
    G = {}
    for k, v in core.items():
        gx, gz = math.log(v[0] / v[1]), math.log(v[0] / v[2])
        G[k] = (gx, gz, abs(gx - gz) / gz)
    print("beta,L,n,gapX,gapZ,split")
    for k in sorted(G): print("%g,%d,%d,%.15g,%.15g,%.15g" % ((BETAS[k[0]], k[1], k[2]) + G[k]))
    gz = lambda b, L, n: G[(BETAS.index(b), L, n)][1]
    sp = lambda b, L, n: G[(BETAS.index(b), L, n)][2]
    ch = lambda b, L1, n1, L2, n2: abs(gz(b, L2, n2) - gz(b, L1, n1)) / gz(b, L2, n2)  # denominator: finer/wider
    d1 = abs(gz(0.1, 4, 4) - (-math.log(0.1 / 3) - 0.2 / 3 + 0.01 / 15))
    s2, c2 = sp(2.0, 4, 3), ch(2.0, 4, 3, 4, 4)
    c3, c4 = ch(2.0, 3, 4, 4, 4), ch(0.1, 3, 4, 4, 4)
    for nm, ok, msg in (("D1", d1 < 1e-3, "beta=0.1 L=4 n=4 |gZ-series|=%.6g (<0.001)" % d1),
                        ("D2", s2 > 0.01 or c2 > 0.01, "beta=2 L=4 split(n=3)=%.6g change n3->4=%.6g (either >0.01)" % (s2, c2)),
                        ("D3", c3 > 0.10, "beta=2 n=4 change L3->4=%.6g (>0.10)" % c3),
                        ("D4", c4 < 0.01, "beta=0.1 n=4 change L3->4=%.6g (<0.01)" % c4)):
        print("%s %s %s" % (nm, "PASS" if ok else "FAILED PREDICTION", msg))
    for b in BETAS:
        a, c, d, g = sp(b, 4, 4), ch(b, 4, 3, 4, 4), ch(b, 3, 4, 4, 4), ch(b, 3, 5, 3, 6)
        flag = "SENSITIVE" if max(a, c, d) > 0.01 else "locally stable on tested pair only"
        print("D5 beta=%g %s split(L4,n4)=%.6g change(L4,n3->4)=%.6g change(n4,L3->4)=%.6g diag change(L3,n5->6)=%.6g" % (b, flag, a, c, d, g))

main(sys.argv[1:])