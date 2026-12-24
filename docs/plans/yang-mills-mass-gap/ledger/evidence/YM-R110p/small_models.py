"""YM-R110p: small tori of three models in two dimensions, from the definition.

Registered in registration.md (program small_models.py).  A model is a symmetric positive definite matrix w
of bond weights on q states; the transfer matrix of a ring of y sites is T = V^(1/2) K V^(1/2) with V the
weight of the bonds in the ring and K the product of the weights between two rings.  F(x, y) = log Tr T(y)^x.
Checks: the symmetry of F, rule (F3), and (A-1) to (A-3) of the registration.
"""
import itertools
import math

import numpy as np

LOG2 = math.log(2.0)


def ghat(p):
    q = math.expm1(p)
    return q / (1 + math.sqrt(1 - q * q))


def Phi(p):
    return 2 * math.log1p(ghat(p) ** 2)


def spectrum(w, y):
    q = len(w)
    conf = np.array(list(itertools.product(range(q), repeat=y)))
    v = np.ones(len(conf))
    K = np.ones((len(conf), len(conf)))
    for j in range(y):
        v *= w[conf[:, j], conf[:, (j + 1) % y]]
        K *= w[conf[:, j][:, None], conf[:, j][None, :]]
    s = np.sqrt(v)
    ev = np.linalg.eigvalsh(s[:, None] * K * s[None, :])[::-1]
    assert ev[-1] > -1e-10 * ev[0]
    return math.log(ev[0]), np.clip(ev, 0.0, None) / ev[0]


class Model:
    def __init__(self, name, w, ymax):
        assert np.linalg.eigvalsh(w)[0] > 0
        self.name, self.ymax = name, ymax
        self.spec = {y: spectrum(w, y) for y in range(1, ymax + 1)}

    def l(self, x, y):
        """log(1 + s(x; y)): time x on the ring y.  The excess trace is summed without the leading 1."""
        return math.log1p((self.spec[y][1][1:] ** x).sum())

    def F(self, x, y):
        return x * self.spec[y][0] + self.l(x, y)

    def p1(self, x, y):
        return 2 * self.l(x, y) - self.l(2 * x, y)

    def p2(self, x, y):
        return self.p1(y, x)


def ising(K):
    return np.array([[math.exp(K), math.exp(-K)], [math.exp(-K), math.exp(K)]])


def potts(K):
    return np.ones((3, 3)) + (math.exp(K) - 1) * np.eye(3)


def ashkin_teller(b, b2, g):
    st = list(itertools.product((1, -1), repeat=2))
    return np.array([[math.exp(b * u[0] * v[0] + b2 * u[1] * v[1] + g * u[0] * v[0] * u[1] * v[1]) for v in st] for u in st])


def check(model, tol=1e-10):
    out = {"sym": 0.0, "F3": 0.0, "A-1": 0.0, "A-2": 0.0, "A-3": float("inf")}
    n = {"F3": 0, "A-1": 0, "A-2": 0, "A-3": 0}
    Y = model.ymax
    for x in range(1, Y + 1):
        for y in range(1, Y + 1):
            out["sym"] = max(out["sym"], abs(model.F(x, y) - model.F(y, x)))
            p = model.p1(x, y)
            if tol < p < LOG2:
                n["F3"] += 1
                out["F3"] = max(out["F3"], model.p1(2 * x, y) / Phi(p))
    used = []
    for h in range(1, Y // 4 + 1):
        kap = model.p1(h, 2 * h)
        if kap > 1 / 19:
            continue
        used.append(h)
        a = [model.p2(h, 2 ** (k + 1) * h) for k in range(6)]
        n["A-1"] += 1
        out["A-1"] = max(out["A-1"], a[0] / (kap + Phi(kap) / 2))
        for k in range(5):
            if a[k + 1] > 1e-13:
                n["A-2"] += 1
                out["A-2"] = max(out["A-2"], a[k + 1] / Phi(a[k]))
        k = 0
        while 2 ** (k + 2) * h <= Y:
            y0, y1 = 2 ** (k + 1) * h, 2 ** (k + 2) * h
            P0, P1 = model.p1(h, y0) / y0, model.p1(h, y1) / y1
            n["A-3"] += 1
            out["A-3"] = min(out["A-3"], (P1 - P0 + a[k] / y0) / P0)
            k += 1
    return out, n, used


if __name__ == "__main__":
    runs = [("Ising K=%.1f" % K, ising(K), 12) for K in (.1, .2, .3, .4)]
    runs += [("Potts K=%.1f" % K, potts(K), 7) for K in (.2, .4, .6, .8)]
    runs += [("AT (%.2f,%.2f,%.2f)" % t, ashkin_teller(*t), 6) for t in
             ((.05, .05, .02), (.1, .1, .0), (.1, .05, .05), (.12, .12, .12), (.15, .15, .0), (.15, .1, .02), (.2, .2, .0), (.03, .03, .15))]
    print(f"{'model':<22} {'rings':>5} {'h used':>8} {'symmetry':>9} {'F3':>12} {'A-1':>12} {'A-2':>12} {'A-3 margin':>14}")
    tot = {"sym": 0.0, "F3": 0.0, "A-1": 0.0, "A-2": 0.0, "A-3": float("inf")}
    cnt = {"F3": 0, "A-1": 0, "A-2": 0, "A-3": 0}
    for name, w, ymax in runs:
        m = Model(name, w, ymax)
        out, n, used = check(m)
        for k in tot:
            tot[k] = min(tot[k], out[k]) if k == "A-3" else max(tot[k], out[k])
        for k in cnt:
            cnt[k] += n[k]
        a3 = f"{out['A-3']:.2e}({n['A-3']})" if n["A-3"] else "-"
        print(f"{name:<22} {ymax:5d} {str(used):>8} {out['sym']:9.1e} {out['F3']:8.4f}({n['F3']:3d}) {out['A-1']:8.4f}({n['A-1']:2d})"
              f" {out['A-2']:8.4f}({n['A-2']:2d}) {a3:>14}")
    print("  F3, A-1, A-2: largest (smaller side)/(larger side), number of cases in brackets; A-3: smallest margin, must be >= 0")
    print(f"  all models: symmetry {tot['sym']:.1e}; F3 {tot['F3']:.6f} ({cnt['F3']} cases); A-1 {tot['A-1']:.4f} ({cnt['A-1']});"
          f" A-2 {tot['A-2']:.6f} ({cnt['A-2']}); A-3 {tot['A-3']:.2e} ({cnt['A-3']})")
