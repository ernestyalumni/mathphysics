"""Synthetic control for the statistical part of YM-N14 (no lattice data).

One symmetry sector with ten levels, four operators with random overlaps, correlation matrices at
t0 = 1 and t = 2 estimated from 40 blocks with Gaussian noise of the same absolute size at both times.
Target quantity: the sum over the two lowest levels of exp(-n E), n = 6 (the "true" value), and the
whole sector trace.

Two estimators of a lower sum:
  naive: generalized eigenvalues of the full-sample matrices, two levels kept, sum of mu^n;
  split: the two leading generalized eigenvectors V are taken from the first 20 blocks and frozen;
         on the other 20 blocks A = V^T C(2) V, B = V^T C(1) V, theta = trace((B^-1 A)^n);
         jackknife over those 20 blocks for the error and the bias; one-sided limit
         L = theta_corrected - 1.96 sigma - |bias|.
For a frozen V the exact value theta_pop(V) is at most the true two-level sum (Ritz values of a
compression), so L <= true sum is the event that the limit is a valid lower limit.

Run: uv run --with numpy python3 split_sample_check.py
"""
import numpy as np

rng = np.random.default_rng(20261209)
N = 6
ENERGIES = np.array([1.2, 1.9, 2.4, 2.8, 3.1, 3.3, 3.6, 3.8, 4.0, 4.3])
BLOCKS = 40


def gevp(c0, c1, k):
    w, v = np.linalg.eigh(c0)
    h = v @ np.diag(w ** -0.5) @ v.T
    mu, u = np.linalg.eigh(h @ c1 @ h)
    order = np.argsort(mu)[::-1][:k]
    return mu[order], h @ u[:, order]


def theta(a, b):
    m = np.linalg.solve(b, a)
    return float(np.trace(np.linalg.matrix_power(m, N)).real)


def trial(rel_noise):
    z = rng.normal(size=(4, len(ENERGIES)))
    exact = {t: z @ np.diag(np.exp(-ENERGIES * t)) @ z.T for t in (1, 2)}
    true2 = float(np.exp(-N * ENERGIES[:2]).sum())
    sigma = rel_noise * np.sqrt(BLOCKS) * np.mean(np.diag(exact[1]))  # per-block noise
    blocks = {}
    for t in (1, 2):
        e = rng.normal(scale=sigma, size=(BLOCKS, 4, 4))
        blocks[t] = exact[t][None, :, :] + (e + e.transpose(0, 2, 1)) / 2
    full = {t: blocks[t].mean(axis=0) for t in (1, 2)}
    if np.linalg.eigvalsh(full[1]).min() <= 0:
        return None
    mu, _ = gevp(full[1], full[2], 2)
    naive = float((np.clip(mu, 0, None) ** N).sum())
    half = BLOCKS // 2
    train = {t: blocks[t][:half].mean(axis=0) for t in (1, 2)}
    if np.linalg.eigvalsh(train[1]).min() <= 0:
        return None
    _, v = gevp(train[1], train[2], 2)
    ev = {t: np.einsum('ia,bij,jc->bac', v, blocks[t][half:], v) for t in (1, 2)}
    a, b = ev[2].mean(axis=0), ev[1].mean(axis=0)
    if np.linalg.eigvalsh(b).min() <= 0:
        return None
    th = theta(a, b)
    jk = np.array([theta((a * half - ev[2][i]) / (half - 1), (b * half - ev[1][i]) / (half - 1)) for i in range(half)])
    bias = (half - 1) * (jk.mean() - th)
    sig = np.sqrt((half - 1) / half * ((jk - jk.mean()) ** 2).sum())
    limit = (th - bias) - 1.96 * sig - abs(bias)
    pop = theta(v.T @ exact[2] @ v, v.T @ exact[1] @ v)
    return naive / true2, th / true2, pop / true2, limit <= true2, limit / true2


def main():
    print("relative noise of the t0 correlator (full sample) | naive/true: mean, share above 1 | split/true: mean | "
          "exact bound of the frozen subspace/true: mean | split limit valid: share | mean limit/true")
    for rel in (0.002, 0.005, 0.01, 0.02):
        rows = [r for r in (trial(rel) for _ in range(3000)) if r is not None]
        x = np.array([[r[0], r[1], r[2], float(r[3]), r[4]] for r in rows])
        print(f"{rel:.3f}  ({len(rows)} trials)   naive {x[:, 0].mean():.4f}, {np.mean(x[:, 0] > 1):.3f}   "
              f"split {x[:, 1].mean():.4f}   frozen exact {x[:, 2].mean():.4f}   valid {x[:, 3].mean():.4f}   limit {x[:, 4].mean():.4f}")


main()
