"""YM-R110xr: deterministic check of Lemma 7 of YM-R110x (the Gaussian cost for general quadratic forms).

usage: python3 lemma7_check.py FORM [l ...]      FORM in W A1 A2 A3 A4 E L

k_M(l) = -(1/2) sum_p (-1)^(k_1) log F(p) over the momenta of D = (6l, 6l; l, l),
p = (2 pi k_1/(6l), 2 pi k_2/(6l), 2 pi (i_3 + s_3)/l, 2 pi (i_4 + s_4)/l), (s_3, s_4) in {(0,1/2), (1/2,0), (1/2,1/2)}.
F(p) = e_3(H(p))/|v(p)|^2, H = d^* M d (4 x 4, one zero eigenvalue), v_mu = exp(i p_mu) - 1,
e_3 = third elementary symmetric function of the eigenvalues, from traces:
e_3 = (t1^3 - 3 t1 t2 + 2 t3)/6, t_j = tr H^j.  For l <= 8 the same number is also computed from the
eigenvalues themselves and the largest difference is printed.

Registered in registration.md before this file was written.
"""
import sys
import numpy as np

PAIRS = [(a, b) for a in range(4) for b in range(a + 1, 4)]
LIMIT = 0.003363


def author_form(seed, d0, reach, nterms):
    """The recipe of ledger/evidence/YM-R110x/gauss.py, rebuilt: M = d0 + R^* R, R = sum_k A_k exp(i p.o_k)."""
    rng = np.random.default_rng(seed)
    offs = [np.zeros(4, int)] + [rng.integers(-reach, reach + 1, 4) for _ in range(nterms)]
    A = [rng.normal(size=(6, 6)) for _ in range(nterms)]
    A = [a * 0.35 / np.linalg.norm(a, 2) for a in A]
    Q, _ = np.linalg.qr(rng.normal(size=(6, 6)))
    A0 = np.sqrt(1 - d0) * Q - sum(A)
    offs = np.array(offs, float)
    A = np.array([A0] + A)

    def M(p):
        ph = np.exp(1j * np.einsum("nm,km->nk", p, offs))   # (n, terms)
        R = np.einsum("nk,kij->nij", ph, A)
        return d0 * np.eye(6) + np.conj(np.swapaxes(R, 1, 2)) @ R
    return M


def even_form(seed=11, size=0.1):
    rng = np.random.default_rng(seed)
    C = []
    for _ in range(4):
        a = rng.normal(size=(6, 6))
        a = a + a.T
        C.append(a * size / np.linalg.norm(a, 2))
    C = np.array(C)

    def M(p):
        return np.eye(6) + np.einsum("nm,mij->nij", 1 - np.cos(p), C)
    return M


def odd_form(seed=12, size=0.2):
    rng = np.random.default_rng(seed)
    B = []
    for _ in range(4):
        a = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
        a = a + np.conj(a.T)
        B.append(a * size / np.linalg.norm(a, 2))
    B = np.array(B)

    def M(p):
        return np.eye(6) + np.einsum("nm,mij->nij", np.sin(p), B)
    return M


FORMS = {
    "W": lambda: None,
    "A1": lambda: author_form(1, .5, 1, 3),
    "A2": lambda: author_form(2, .2, 1, 4),
    "A3": lambda: author_form(3, .1, 2, 4),
    "A4": lambda: author_form(4, .05, 2, 6),
    "E": even_form,
    "L": odd_form,
}


def hmat(M, p):
    v = np.exp(1j * p) - 1
    n = len(p)
    d = np.zeros((n, 6, 4), complex)
    for i, (a, b) in enumerate(PAIRS):
        d[:, i, b] += v[:, a]
        d[:, i, a] -= v[:, b]
    dh = np.conj(np.swapaxes(d, 1, 2))
    H = dh @ d if M is None else dh @ M(p) @ d
    return H, (np.abs(v) ** 2).sum(1)


def logF(M, p, check=False):
    H, v2 = hmat(M, p)
    H2 = H @ H
    t1 = np.einsum("nii->n", H).real
    t2 = np.einsum("nii->n", H2).real
    t3 = np.einsum("nij,nji->n", H2, H).real
    e3 = (t1 ** 3 - 3 * t1 * t2 + 2 * t3) / 6
    out = np.log(e3 / v2)
    diff = 0.0
    if check:
        ev = np.linalg.eigvalsh(H)
        diff = np.abs(out - np.log(ev[:, 1] * ev[:, 2] * ev[:, 3] / v2)).max()
    return out, diff


def cost(M, l):
    n = 6 * l
    k = np.arange(n)
    p1 = 2 * np.pi * k / n
    g1, g2 = np.meshgrid(p1, p1, indexing="ij")
    sg = np.repeat((-1.0) ** k, n)
    p = np.empty((n * n, 4))
    p[:, 0] = g1.ravel()
    p[:, 1] = g2.ravel()
    tot, worst, low = 0.0, 0.0, np.inf
    for s3, s4 in ((0, .5), (.5, 0), (.5, .5)):
        for i3 in range(l):
            for i4 in range(l):
                p[:, 2] = 2 * np.pi * (i3 + s3) / l
                p[:, 3] = 2 * np.pi * (i4 + s4) / l
                lf, diff = logF(M, p, check=l <= 8)
                worst = max(worst, diff)
                tot += (sg * lf).sum()
    return -.5 * tot, worst


def spectrum(M):
    if M is None:
        return 1.0, 1.0
    rng = np.random.default_rng(7)
    ev = np.linalg.eigvalsh(M(rng.uniform(-np.pi, np.pi, (20000, 4))))
    return ev.min(), ev.max()


if __name__ == "__main__":
    name = sys.argv[1]
    ls = [int(x) for x in sys.argv[2:]] or [2, 3, 4, 6, 8, 12, 16, 24, 32]
    M = FORMS[name]()
    lo, hi = spectrum(M)
    zero = 0.0 if M is None else np.abs(M(np.zeros((1, 4)))[0] - np.eye(6)).max()
    print(f"form {name}: eigenvalues of M on 20000 random momenta in [{lo:.3f}, {hi:.3f}], |M(0) - 1| = {zero:.1e}", flush=True)
    for l in ls:
        c, w = cost(M, l)
        extra = f"   eigenvalue check: {w:.1e}" if l <= 8 else ""
        print(f"{name} l={l:3d}  k={c:.6f}  dev={c - LIMIT:+.6f}{extra}", flush=True)
