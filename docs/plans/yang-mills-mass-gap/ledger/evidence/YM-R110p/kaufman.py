"""YM-R110p: the two-dimensional Ising model on tori of all sizes, exact.

Registered in registration.md (parts V, A, B).  Everything is computed from the fermion spectrum of the
transfer matrix on a ring of y spins (Kaufman 1949), for K below the critical coupling:
    cosh gamma_q = cosh 2K coth 2K - cos q,
    even sector: q = (2k+1) pi / y, an even number of fermions; odd sector: q = 2k pi / y, an odd number.
With D(y) = (sum_even gamma - sum_odd gamma)/2 the excess trace of the transfer matrix is
    s(x; y) = sum_{k even, k >= 2} e_k(w_even) + exp(-x D) sum_{k odd} e_k(w_odd),   w = exp(-x gamma),
where e_k are the elementary symmetric polynomials.  All terms are positive, so there is no cancellation;
the sums are evaluated in the logarithmic domain.  Costs: p_1(x, y) = 2 l(x; y) - l(2x; y), l = log(1 + s),
and p_2(x, y) = p_1(y, x).
"""
import math
import itertools
from functools import lru_cache

import numpy as np

NEG = -np.inf
LOG2 = math.log(2.0)


# ---------------------------------------------------------------- spectrum
@lru_cache(maxsize=None)
def modes(K, y):
    c = math.cosh(2 * K) / math.tanh(2 * K)
    k = np.arange(y)
    even = np.arccosh(c - np.cos((2 * k + 1) * math.pi / y))
    odd = np.arccosh(np.maximum(c - np.cos(2 * k * math.pi / y), 1.0))
    D = 0.5 * (even.sum() - odd.sum())
    return even, odd, D


def log_esp(logw, parity):
    """log of sum of e_k(w) over k of the given parity, k >= 1 (k >= 2 for parity 0)."""
    total = np.logaddexp.reduce(logw)
    kmax = int(min(len(logw), math.e * math.exp(min(total, 20.0)) + 60))
    L = np.full(kmax + 1, NEG)
    L[0] = 0.0
    for lw in logw:
        L[1:] = np.logaddexp(L[1:], lw + L[:-1])
    idx = np.arange(kmax + 1)
    sel = (idx % 2 == parity) & (idx >= 1)
    return np.logaddexp.reduce(L[sel]) if sel.any() else NEG


@lru_cache(maxsize=None)
def ls(K, x, y):
    """log s(x; y)."""
    even, odd, D = modes(K, y)
    a = log_esp(-x * even, 0)
    b = -x * D + log_esp(-x * odd, 1)
    return float(np.logaddexp(a, b))


def gap(K, y):
    even, odd, D = modes(K, y)
    two = np.sort(even)[:2].sum() if y >= 2 else np.inf
    return float(min(D + odd.min(), two))


# ---------------------------------------------------------------- arithmetic with logarithms
def ll(K, x, y):
    """log l(x; y), l = log(1 + s)."""
    v = ls(K, x, y)
    return math.log(math.log1p(math.exp(v))) if v > -30 else v


def lp1(K, x, y):
    """log p_1(x, y)."""
    a, b = ls(K, x, y), ls(K, 2 * x, y)
    if a > -30:
        return math.log(2 * math.log1p(math.exp(a)) - math.log1p(math.exp(b)))
    return a + math.log(2.0 - math.exp(a) - math.exp(b - a))


def lp2(K, x, y):
    return lp1(K, y, x)


def lghat(lp):
    """log ghat(p) from log p; ghat is the inverse of g(s) = log((1+s)^2/(1+s^2))."""
    if lp < -30:
        return lp - LOG2
    q = math.expm1(math.exp(lp))
    if q > 1:
        raise ValueError("p above log 2")
    return math.log(q / (1 + math.sqrt(1 - q * q)))


def lPhi(lp):
    g = lghat(lp)
    return LOG2 + 2 * g if g < -15 else math.log(2 * math.log1p(math.exp(2 * g)))


def lsum(*v):
    return float(np.logaddexp.reduce(np.array(v, dtype=float)))


# ---------------------------------------------------------------- part V: validation
def brute(K, y):
    conf = np.array(list(itertools.product((1.0, -1.0), repeat=y)))
    v = np.exp(K * (conf * np.roll(conf, -1, 1)).sum(1))
    T = np.sqrt(v)[:, None] * np.exp(K * np.einsum("ik,jk->ij", conf, conf)) * np.sqrt(v)[None, :]
    ev = np.linalg.eigvalsh(T)[::-1]
    assert ev[-1] > -1e-10 * ev[0]
    return np.clip(ev, 0, None) / ev[0]


def part_v():
    worst_s = worst_e = 0.0
    for K in (.2, .3, .4):
        for y in range(1, 9):
            r = brute(K, y)
            worst_e = max(worst_e, abs(-math.log(r[1]) - gap(K, y))) if y >= 2 else worst_e
            for x in range(1, 9):
                exact = math.log((r ** x).sum())
                mine = math.log1p(math.exp(ls(K, x, y)))
                worst_s = max(worst_s, abs(exact - mine))
    print("part V: K in (.2, .3, .4), x, y <= 8")
    print(f"  largest difference of log(1+s): {worst_s:.2e}; of the gap E_1 (y >= 2): {worst_e:.2e}")
    return worst_s, worst_e


# ---------------------------------------------------------------- part A
def part_a(pairs):
    print("\npart A: pressure with one spatial direction (y = 2^(n+1) h, n = 0..9)")
    print(f"{'K':>5} {'h':>3} {'kappa':>10} {'pi/kappa^2':>11} {'kappa2/kappa':>12} {'P_n/P_0, n = 1, 3, 9':>24}"
          f" {'A-1':>7} {'A-2':>7} {'A-3':>9} {'A-4':>7}")
    worst = {"A-1": 0.0, "A-2": 0.0, "A-3": NEG, "A-4": 0.0}
    q4 = 0.0
    for K, h in pairs:
        lk = lp1(K, h, 2 * h)
        nmax = 9
        la = [lp2(K, h, 2 ** (n + 1) * h) for n in range(nmax + 1)]                # log a_n
        lP = [lp1(K, h, 2 ** (n + 1) * h) - math.log(2 ** (n + 1) * h) for n in range(nmax + 1)]
        lpihat = lsum(lk, lPhi(lk) - LOG2)
        r1 = math.exp(la[0] - lpihat)
        r2 = max(math.exp(la[n + 1] - lPhi(la[n])) for n in range(nmax) if la[n + 1] > -600)
        # A-3: P_{n+1} >= P_n - a_n / y_n ; report the smallest margin relative to P_n
        r3 = min((math.exp(lP[n + 1] - lP[n]) - 1 + math.exp(la[n] - math.log(2 ** (n + 1) * h) - lP[n]))
                 for n in range(nmax))
        # A-4: P_n >= P_1 - sum_{m=1}^{n-1} Phi^m(pihat) / (2^(m+1) h)
        it, loss, r4 = lpihat, 0.0, 0.0
        for n in range(1, nmax + 1):
            bound = math.exp(lP[1]) - loss
            if bound > 0:
                r4 = max(r4, bound / math.exp(lP[n]))
            it = lPhi(it)
            loss += math.exp(it - math.log(2 ** (n + 1) * h))
        for key, val in (("A-1", r1), ("A-2", r2), ("A-4", r4)):
            worst[key] = max(worst[key], val)
        worst["A-3"] = r3 if worst["A-3"] == NEG else min(worst["A-3"], r3)
        q4 = max(q4, math.exp(la[0] - 2 * lk))
        kap2 = math.exp(lp1(K, h, 4 * h) - lk)
        pn = "  ".join(f"{math.exp(lP[n] - lP[0]):.5f}" for n in (1, 3, 9))
        print(f"{K:5.2f} {h:3d} {math.exp(lk):10.3e} {math.exp(la[0] - 2 * lk):11.4f} {kap2:12.5f} {pn:>24}"
              f" {r1:7.4f} {r2:7.4f} {r3:9.2e} {r4:7.4f}")
    print("  columns A-1, A-2, A-4: largest (smaller side)/(larger side); A-3: smallest margin, must be >= 0")
    print(f"  worst: A-1 {worst['A-1']:.4f}, A-2 {worst['A-2']:.4f}, A-3 {worst['A-3']:.2e}, A-4 {worst['A-4']:.4f}")
    print(f"  excess over 1 of the worst ratios: A-2 {worst['A-2'] - 1:.1e}, A-4 {worst['A-4'] - 1:.1e}")
    print(f"  Q4: largest p_2(h, 2h)/kappa^2 = {q4:.4f}")
    return worst, q4


# ---------------------------------------------------------------- part B
def part_b(pairs):
    print("\npart B: the mass from above (M = 2^i h, Y = r M, t = 2^(-ceil(i/2)))")
    print(f"{'K':>5} {'h':>3} {'r':>2} {'i':>2} {'M':>5} {'h m':>7} {'h m_i':>8} {'h E_1(2Y)':>10} {'h R_i':>9}"
          f" {'R/E_1':>7} {'B-1a':>8} {'B-1b':>7} {'B-2':>7} {'B-3':>7}")
    worst = {"B-1a": 0.0, "B-1b": 0.0, "B-2": 0.0, "B-3": 0.0, "B-4a": 0.0, "B-4b": 0.0}
    q3 = [np.inf, 0.0]
    skipped = used = 0
    for K, h in pairs:
        mass = float(modes(K, 4096)[1].min())
        for r in (2, 4, 8):
            for i in range(1, 8):
                M, Y = 2 ** i * h, r * 2 ** i * h
                if 2 * M * mass > 600 or 2 * Y > 16384:
                    skipped += 1
                    continue
                used += 1
                j = (i + 1) // 2
                t, Mp = 2.0 ** -j, M // 2 ** j
                lS = ls(K, M, Y)
                lkh = lp1(K, M // 2, M)                                   # log kappa(M/2)
                lom = LOG2 + 2 * r * lghat(lkh)                           # log omega_i
                b1a = math.exp(lp2(K, M, Y) - lom)
                # lower bound for s(M; 2Y)
                if lS > -30:
                    low = math.expm1(2 * math.log1p(math.exp(lS)) - math.exp(lom))
                    llow = math.log(low) if low > 0 else None
                else:
                    z = 2.0 - math.exp(lom - lS)
                    llow = lS + math.log(z) if z > 0 else None
                l2 = ls(K, M, 2 * Y)
                b1b = math.exp(llow - l2) if llow is not None else 0.0
                # B-2: upper bound for l(M'; 2Y)
                a = int(round(math.log2(r / t)))
                terms = [lghat(lp1(K, Mp, 2 * Mp))]
                for b in range(a):
                    terms.append(-(b + 1) * math.log(4.0) + lPhi(lp1(K, 2 ** b * Mp, 2 ** (b + 1) * Mp)))
                    terms.append(-(b + 1) * math.log(4.0) + lghat(lp1(K, 2 ** (b + 1) * Mp, 2 ** (b + 2) * Mp)))
                lub = math.log(r / t) + lsum(*terms)
                b2 = math.exp(ll(K, Mp, 2 * Y) - lub)
                # B-3 with the true traces
                E1 = gap(K, 2 * Y)
                rhs3 = (ls(K, Mp, 2 * Y) - l2) / ((1 - t) * M)
                b3 = E1 / rhs3
                # B-4 with the bounds
                lU = lub if lub < -30 else math.log(math.expm1(math.exp(lub)))
                m_next = -ls(K, 2 * M, 2 * Y) / (2 * M)
                b4a = m_next / E1
                if llow is not None:
                    R = (lU - llow) / ((1 - t) * M)
                    b4b = E1 / R
                    q3 = [min(q3[0], R / E1), max(q3[1], R / E1)]
                else:
                    R, b4b = float("nan"), 0.0
                for key, val in (("B-1a", b1a), ("B-1b", b1b), ("B-2", b2), ("B-3", b3), ("B-4a", b4a), ("B-4b", b4b)):
                    worst[key] = max(worst[key], val)
                if r in (2, 8) and i in (1, 2, 4, 6):
                    print(f"{K:5.2f} {h:3d} {r:2d} {i:2d} {M:5d} {h * mass:7.4f} {-h * lS / M:8.4f} {h * E1:10.6f} {h * R:9.4f}"
                          f" {R / E1:7.3f} {b1a:8.1e} {b1b:7.4f} {b2:7.4f} {b3:7.4f}")
    print("  columns B-1a .. B-3: (smaller side)/(larger side) of the inequality, must be <= 1")
    print("  worst: " + ", ".join(f"{k} {v:.4f}" for k, v in worst.items()))
    print("  excess over 1 of the worst ratios: " + ", ".join(f"{k} {v - 1:.1e}" for k, v in worst.items() if v > .9999))
    print(f"  cases used {used}, skipped for size or underflow {skipped}")
    print(f"  Q3: R_i/E_1 between {q3[0]:.3f} and {q3[1]:.3f}")
    return worst, q3


# ---------------------------------------------------------------- part B+ (added after the registration)
def part_b_plus(pairs):
    """The recursion of the note with its own bounds only.  Input: kappa(h), and the trace S at the scale
    i_0 = 1.  kappa(2^i h) is replaced by its bound Q^(2^i)/2.4, Q = 2.4 kappa(h); the lower bound for
    s(M; Y) at the next scale is exp(-2 M mhat).  Output: the bound mhat_i for the gap against the gap."""
    print("\npart B+ (not registered): the recursion with its own bounds, started at i_0 = 1")
    print(f"{'K':>5} {'h':>3} {'r':>2} {'h m':>8} {'h m_low':>8} " + " ".join(f"{'i=' + str(i):>8}" for i in range(2, 9)) + "   (h mhat_i / h E_1)")
    worst = 0.0
    for K, h in pairs:
        mass = float(modes(K, 4096)[1].min())
        lQ = math.log(2.4) + lp1(K, h, 2 * h)
        lkap = lambda i: 2 ** i * lQ - math.log(2.4)          # log of the bound for kappa(2^i h)
        for r in (2, 4, 8):
            i = 1
            mhat = -ls(K, 2 * h, 2 * r * h) / (2 * h)          # true m_1
            row = []
            while i <= 7:
                M = 2 ** i * h
                j = (i + 1) // 2
                t = 2.0 ** -j
                ip = i - j
                lS = -M * mhat
                lom = LOG2 + 2 * r * lghat(lkap(i - 1))
                if lS > -30:
                    low = math.expm1(2 * math.log1p(math.exp(lS)) - math.exp(lom))
                    llow = math.log(low) if low > 0 else None
                else:
                    z = 2.0 - math.exp(min(lom - lS, 50.0))
                    llow = lS + math.log(z) if z > 0 else None
                if llow is None:
                    row.append("   fails")
                    break
                a = int(round(math.log2(r / t)))
                terms = [lghat(lkap(ip))]
                for b in range(a):
                    terms.append(-(b + 1) * math.log(4.0) + lPhi(lkap(ip + b)))
                    terms.append(-(b + 1) * math.log(4.0) + lghat(lkap(ip + b + 1)))
                lub = math.log(r / t) + lsum(*terms)
                lU = lub if lub < -30 else math.log(math.expm1(math.exp(lub)))
                mhat = (lU - llow) / ((1 - t) * M)
                E1 = gap(K, 2 * r * M)
                worst = max(worst, E1 / mhat)
                row.append(f"{mhat / E1:8.3f}")
                i += 1
            print(f"{K:5.2f} {h:3d} {r:2d} {h * mass:8.4f} {-lQ:8.4f} " + " ".join(row))
    print(f"  largest (gap)/(bound): {worst:.4f} (must be <= 1)")


if __name__ == "__main__":
    part_v()
    pairs = []
    for K in (.20, .25, .30, .34, .37, .40):
        for h in (2, 3, 4, 6, 8, 12, 16):
            if math.exp(lp1(K, h, 2 * h)) <= 1 / 19:
                pairs.append((K, h))
    print(f"\npairs (K, h) with kappa <= 1/19: {pairs}")
    part_a(pairs)
    part_b(pairs)
    part_b_plus(pairs)
