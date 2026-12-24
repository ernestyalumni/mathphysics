"""Numerical test of the Gaussian lemma of YM-R110x.

Quadratic forms of the type of the source on 2-forms: M(p) = d0 + R(p)^* R(p), a 6 x 6 matrix,
R(p) = sum_k A_k exp(i p.o_k), with M(0) = 1 (the condition `metric_zero`).
F(p) = det'(d1^* M d1)/|v|^2, v_mu = exp(i p_mu) - 1.  The cost of the shape (3l,6l;l,l) is
kappa_M(l) = -(1/2) sum_p (-1)^k log F(p), p in the momenta of D = (6l,6l;l,l), p_1 = 2 pi k/(6l),
over the three colors (m3, m4 half-integer unless periodic).
"""
import itertools, sys
import numpy as np

pairs = [(a, b) for a in range(4) for b in range(a + 1, 4)]


def make(seed, d0, reach, nterms, avg=False):
    rng = np.random.default_rng(seed)
    offs = [np.zeros(4, int)] + [rng.integers(-reach, reach + 1, 4) for _ in range(nterms)]
    A = [rng.normal(size=(6, 6)) for _ in range(nterms)]
    A = [a * 0.35 / np.linalg.norm(a, 2) for a in A]
    Q, _ = np.linalg.qr(rng.normal(size=(6, 6)))
    A0 = np.sqrt(1 - d0) * Q - sum(A)
    return offs, [A0] + A, d0


def Mmat(form, p):
    offs, A, d0 = form
    R = 0
    for o, a in zip(offs, A):
        R = R + np.exp(1j * (p @ o))[:, None, None] * a
    return d0 * np.eye(6) + np.conj(np.swapaxes(R, 1, 2)) @ R


def F(form, p):
    v = np.exp(1j * p) - 1
    n = len(p)
    d = np.zeros((n, 6, 4), complex)
    for i, (a, b) in enumerate(pairs):
        d[:, i, b] += v[:, a]
        d[:, i, a] -= v[:, b]
    H = np.conj(np.swapaxes(d, 1, 2))
    H = H @ d if form is None else H @ Mmat(form, p) @ d
    mu = np.argmax(np.abs(v), axis=1)
    out = np.empty(n)
    for m in range(4):
        s = mu == m
        if s.any():
            keep = [j for j in range(4) if j != m]
            out[s] = np.linalg.det(H[s][:, keep][:, :, keep]).real / np.abs(v[s, m]) ** 2
    return out


def kappa(form, l):
    n = 6 * l
    k = np.arange(n)
    tot = 0.0
    p1 = 2 * np.pi * k / n
    for s3, s4 in ((0, .5), (.5, 0), (.5, .5)):
        for i3 in range(l):
            for i4 in range(l):
                p3 = 2 * np.pi * (i3 + s3) / l
                p4 = 2 * np.pi * (i4 + s4) / l
                g1, g2 = np.meshgrid(p1, p1, indexing="ij")
                p = np.stack([g1.ravel(), g2.ravel(), np.full(n * n, p3), np.full(n * n, p4)], 1)
                sg = np.repeat((-1.0) ** k, n)
                tot += (sg * np.log(F(form, p))).sum()
    return -.5 * tot


def limit():
    """-2 sum over colors and x of log tanh(3|x|/2), x = (pi k/3, 2 pi(i3+s3), 2 pi(i4+s4))."""
    t = 0.0
    for s3, s4 in ((0, .5), (.5, 0), (.5, .5)):
        for k in range(-40, 41):
            for a in range(-8, 9):
                for b in range(-8, 9):
                    x = np.sqrt((np.pi * k / 3) ** 2 + (2 * np.pi) ** 2 * ((a + s3) ** 2 + (b + s4) ** 2))
                    t -= 2 * np.log(np.tanh(1.5 * x))
    return t


print("continuum limit of the cost for the shape (3l,6l;l,l):", round(limit(), 6))
ls = [2, 3, 4, 6, 8, 12]
print("form".ljust(34), *(f"l={l}".rjust(9) for l in ls))
print("Maxwell (Wilson)".ljust(34), *(f"{kappa(None, l):9.5f}" for l in ls), flush=True)
for seed, d0, reach, nt in ((1, .5, 1, 3), (2, .2, 1, 4), (3, .1, 2, 4), (4, .05, 2, 6)):
    f = make(seed, d0, reach, nt)
    rng = np.random.default_rng(7)
    ev = np.linalg.eigvalsh(Mmat(f, rng.uniform(-np.pi, np.pi, (4000, 4))))
    print(f"random {seed}: d0={d0}, M in [{ev.min():.2f},{ev.max():.2f}]".ljust(34),
          *(f"{kappa(f, l):9.5f}" for l in ls), flush=True)
