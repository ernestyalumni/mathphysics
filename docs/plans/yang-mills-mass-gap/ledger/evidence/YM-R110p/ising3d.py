"""YM-R110p: the Ising model in three dimensions on small periodic boxes.

Registered in registration.md (program ising3d.py, checks C-0 to C-5, prediction Q5).
A box has sides (L1, L2, L3); every site has a bond to its neighbor in each of the three directions
(a side of length 1 gives a bond of a spin with itself, a side of length 2 a double bond), so the partition
function is symmetric in the sides and Z = Tr T^L for the symmetric positive transfer matrix T of a slice.
Slices of up to 8 spins: all eigenvalues.  Slices of 16 spins: Tr T^L = sum over orbits of the symmetry
group of (size of the orbit) |T^(L/2) e|^2, with T applied without storing it.
"""
import math
import sys
from functools import lru_cache

import numpy as np

LOG2 = math.log(2.0)


# ---------------------------------------------------------------- slices
def slice_energy(A, B):
    n = A * B
    s = np.arange(2 ** n)
    e = np.zeros(2 ** n)
    for a in range(A):
        for b in range(B):
            i = a * B + b
            for j in (((a + 1) % A) * B + b, a * B + (b + 1) % B):
                e += 1 - 2 * (((s >> i) ^ (s >> j)) & 1)
    return e


def group(A, B):
    """site permutations of the A x B torus that keep the bonds: translations, reflections, transposition."""
    n = A * B
    ident = tuple(range(n))
    gens = [tuple(((a + 1) % A) * B + b for a in range(A) for b in range(B)),
            tuple(a * B + (b + 1) % B for a in range(A) for b in range(B)),
            tuple(((-a) % A) * B + b for a in range(A) for b in range(B)),
            tuple(a * B + (-b) % B for a in range(A) for b in range(B))]
    if A == B:
        gens.append(tuple(b * B + a for a in range(A) for b in range(B)))
    seen, todo = {ident}, [ident]
    while todo:
        g = todo.pop()
        for h in gens:
            k = tuple(g[h[i]] for i in range(n))
            if k not in seen:
                seen.add(k)
                todo.append(k)
    return sorted(seen)


@lru_cache(maxsize=None)
def orbits(A, B):
    n = A * B
    s = np.arange(2 ** n, dtype=np.int64)
    canon = s.copy()
    for g in group(A, B):
        img = np.zeros_like(s)
        for i in range(n):
            img |= ((s >> i) & 1) << g[i]
        canon = np.minimum(canon, np.minimum(img, (2 ** n - 1) ^ img))
    reps = np.flatnonzero(canon == s)
    sizes = np.bincount(canon, minlength=2 ** n)[reps]
    assert sizes.sum() == 2 ** n
    return reps, sizes


def log_trace_orbits(beta, A, B, L, batch=64):
    """log Tr T^L for a slice of 16 spins.  The matrix between two slices is a tensor product over the
    spins, so it is applied as K8 V K8^T, with K8 the 256 x 256 matrix of eight spins."""
    assert L % 2 == 0 and A * B == 16
    n = A * B
    half = 0.5 * beta * slice_energy(A, B)
    half -= half.max()
    d = np.exp(half).reshape(1, 256, 256)
    scale = n * math.log(2 * math.cosh(beta))
    conf8 = 1.0 - 2.0 * ((np.arange(256)[:, None] >> np.arange(8)[None, :]) & 1)
    K8 = np.exp(beta * np.einsum("ik,jk->ij", conf8, conf8)) / (2 * math.cosh(beta)) ** 8
    reps, sizes = orbits(A, B)
    total = 0.0
    for start in range(0, len(reps), batch):
        r = reps[start:start + batch]
        v = np.zeros((len(r), 2 ** n))
        v[np.arange(len(r)), r] = 1.0
        v = v.reshape(len(r), 256, 256)
        for _ in range(L // 2):
            v = v * d
            with np.errstate(all="ignore"):
                v = np.matmul(np.matmul(K8, v), K8.T)
            v = v * d
        total += float((sizes[start:start + batch] * (v * v).sum((1, 2))).sum())
    # undo the two normalizations: the factor exp(-max) in each D^(1/2) (twice per step) and the one of K
    return math.log(total) + L * (scale + beta * slice_energy(A, B).max())


@lru_cache(maxsize=None)
def spectrum(beta, A, B):
    n = A * B
    assert n <= 8, "all eigenvalues only for slices of up to 8 spins"
    conf = 1.0 - 2.0 * ((np.arange(2 ** n)[:, None] >> np.arange(n)[None, :]) & 1)
    d = np.exp(0.5 * beta * slice_energy(A, B))
    T = d[:, None] * np.exp(beta * np.einsum("ik,jk->ij", conf, conf)) * d[None, :]
    ev = np.linalg.eigvalsh(T)
    assert ev[0] > -1e-9 * ev[-1]
    return np.clip(ev, 1e-300, None)


def available(box):
    s = sorted(box, reverse=True)
    n = s[1] * s[2]
    return n <= 8 or (n == 16 and s[0] % 2 == 0)


def F(beta, box):
    return F_sorted(beta, tuple(sorted(box, reverse=True)))


@lru_cache(maxsize=None)
def F_sorted(beta, s):
    L, A, B = s[0], s[2], s[1]
    if A * B <= 8:
        ev = spectrum(beta, A, B)
        return float(L * math.log(ev[-1]) + math.log(((ev / ev[-1]) ** L).sum()))
    if A * B == 16 and L % 2 == 0:
        return log_trace_orbits(beta, A, B, L)
    raise ValueError(f"box {box} not available")


def F_dir(beta, L, A, B):
    ev = spectrum(beta, A, B)
    return float(L * math.log(ev[-1]) + math.log(((ev / ev[-1]) ** L).sum()))


# ---------------------------------------------------------------- the rules
def ghat(p):
    q = math.expm1(p)
    return q / (1 + math.sqrt(1 - q * q))


def Phi(p):
    return 2 * math.log1p(ghat(p) ** 2)


class Report:
    def __init__(self):
        self.worst = {}
        self.count = {}

    def le(self, name, lhs, rhs):
        """registers lhs <= rhs; keeps the largest lhs/rhs (only when rhs is above the rounding level)."""
        self.count[name] = self.count.get(name, 0) + 1
        ok = lhs <= rhs + 1e-10
        ratio = lhs / rhs if rhs > 1e-9 else (0.0 if ok else float("inf"))
        self.worst[name] = max(self.worst.get(name, 0.0), ratio if ok else max(ratio, 1.0 + 1e-6))
        return ok


def run(h, betas, emax):
    s0 = 2 * h
    rep = Report()
    print(f"\ntime h = {h}: boxes (h; {s0} 2^e2, {s0} 2^e3), exponents up to {emax}")
    print(f"{'beta':>5} {'kappa':>9} {'kappa1/kappa':>12} {'pi':>10} {'xi':>10} {'xi/pi':>7} {'a_1':>10} {'b_1':>10}"
          f" {'Phi(xi)':>10} {'P1/P0':>7} {'P2/P1':>7}")
    for beta in betas:
        def box(e, t=h):
            return (t, s0 * 2 ** e[0], s0 * 2 ** e[1])

        def Fe(e, t=h):
            return F(beta, box(e, t))

        def ok(e, t=h):
            return max(e) <= emax and available(box(e, t))

        def c(j, e, t=h):                     # cost of doubling the spatial side j (0 or 1) at time t
            e2 = (e[0] + 1, e[1]) if j == 0 else (e[0], e[1] + 1)
            return 2 * Fe(e, t) - Fe(e2, t) if ok(e, t) and ok(e2, t) else None

        def p1(e, t=h):
            return 2 * Fe(e, t) - Fe(e, 2 * t) if ok(e, t) and ok(e, 2 * t) else None

        # C-0: the same box with different transfer directions
        for (L, A, B) in ((4, 1, 2), (2, 1, 4), (1, 2, 4), (2, 2, 2), (4, 2, 2), (2, 2, 4), (8, 1, 2), (2, 1, 8)):
            ref = F(beta, (L, A, B))
            rep.count["C-0"] = rep.count.get("C-0", 0) + 1
            rep.worst["C-0"] = max(rep.worst.get("C-0", 0.0), abs(F_dir(beta, L, A, B) - ref))
        # boxes of 16 spins both ways: by orbits on a slice of 16 spins and by eigenvalues on a smaller slice
        for (A, B, L, other) in ((2, 8, 4, (2, 8, 4)), (2, 8, 2, (8, 2, 2)), (1, 16, 2, (16, 2, 1)), (4, 4, 2, (4, 4, 2))):
            rep.count["C-0"] += 1
            rep.worst["C-0"] = max(rep.worst["C-0"], abs(log_trace_orbits(beta, A, B, L) - F(beta, other)))

        # C-2: rule F3 in the spatial directions and in the time direction
        for e2 in range(emax + 1):
            for e3 in range(emax + 1):
                e = (e2, e3)
                for j in (0, 1):
                    ee = (e2 + 1, e3) if j == 0 else (e2, e3 + 1)
                    a, b = c(j, e), c(j, ee)
                    if a is not None and b is not None and a < LOG2:
                        rep.le("C-2", b, Phi(a))
                a, b = p1(e), p1(e, 2 * h)
                if a is not None and b is not None and a < LOG2:
                    rep.le("C-2", b, Phi(a))

        # C-3: after one spatial side was doubled
        for base in ((0, 0), (1, 1)):
            b = c(1, (base[0] + 1, base[1]))
            if b is None or b >= LOG2 / 3:
                continue
            x = c(1, (base[0] + 2, base[1]))
            if x is not None:
                rep.le("C-3a", x, 2 * b + Phi(b))
            x = c(0, (base[0] + 1, base[1] + 1))
            if x is not None:
                rep.le("C-3b", x, Phi(b))
            x = c(1, (base[0] + 2, base[1] + 1))
            if x is not None:
                rep.le("C-3c", x, Phi(2 * b + Phi(b)))

        # C-4: first round from the time cost
        kap = p1((0, 0))
        pi, xi = c(0, (0, 0)), c(1, (1, 0))
        k1 = None
        if kap < LOG2:
            rep.le("C-4a", pi, kap + Phi(kap) / 2)
            k1 = 2 * kap + Phi(kap)
            if p1((1, 0)) is not None:
                rep.le("C-4b", p1((1, 0)), k1)
            if k1 < LOG2:
                rep.le("C-4c", xi, k1 + Phi(k1) / 2)

        # C-5: the density of the time cost along the cubes
        vol = lambda e: (s0 * 2 ** e[0]) * (s0 * 2 ** e[1])
        P = {e: (p1(e) / vol(e) if p1(e) is not None else None) for e in ((0, 0), (1, 1), (2, 2))}
        a1, b1 = c(0, (1, 1)), c(1, (2, 1))
        if P[(1, 1)] is not None:
            rep.le("C-5", P[(0, 0)] - (pi + xi / 2) / vol((0, 0)), P[(1, 1)])
        if P[(2, 2)] is not None and a1 is not None and b1 is not None:
            rep.le("C-5", P[(1, 1)] - (a1 + b1 / 2) / vol((1, 1)), P[(2, 2)])

        f = lambda v, w=10: f"{v:{w}.3e}" if v is not None else " " * (w - 1) + "-"
        r = lambda u, v: f"{u / v:7.4f}" if u is not None and v is not None else "      -"
        k1r = f"{p1((1, 0)) / kap:12.5f}" if p1((1, 0)) is not None else "           -"
        print(f"{beta:5.2f} {kap:9.3e} {k1r} {f(pi)} {f(xi)} {r(xi, pi)} {f(a1)} {f(b1)}"
              f" {f(Phi(xi) if xi < LOG2 else None)} {r(P[(1, 1)], P[(0, 0)])} {r(P[(2, 2)], P[(1, 1)])}")
        sys.stdout.flush()
    print("  checks (number of cases, largest (smaller side)/(larger side); C-0: largest difference of F):")
    for k in sorted(rep.worst):
        print(f"    {k}: {rep.count[k]:3d} cases, {rep.worst[k]:.3e}" if k == "C-0" else
              f"    {k}: {rep.count[k]:3d} cases, {rep.worst[k]:.4f}" + (f"  (1 - ratio = {1 - rep.worst[k]:.1e})" if rep.worst[k] > .999 else ""))
    return rep


if __name__ == "__main__":
    print("orbits: slice (1,16)", len(orbits(1, 16)[0]), " slice (2,8)", len(orbits(2, 8)[0]), " slice (4,4)", len(orbits(4, 4)[0]))
    run(1, (.02, .05, .08, .10, .12, .15), 3)
    run(2, (.10, .15, .18, .20), 2)
