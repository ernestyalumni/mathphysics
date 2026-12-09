"""Exact control of the direction of the bound used by YM-N14 (linear algebra only, no Monte Carlo).

A nonnegative "transfer operator" T on a finite-dimensional space is a direct sum of symmetry
sectors; sector 0 contains the vacuum (the top eigenvector of T). In each sector take m random
"operator" vectors psi_j (in sector 0 they are made orthogonal to the vacuum, as vacuum-subtracted
operators are), form the exact correlation matrices C(t) = Psi^* (T/lambda_0)^t Psi, solve
C(t) v = mu C(t0) v and set E_k = -log(mu_k) / (t - t0).

Claim checked: mu_k <= exp(-(t - t0) E_k^exact) for the k-th level of the sector (Ritz values of a
compression lie below the eigenvalues), hence

    s_low(n) = sum over sectors and k of d * exp(-n E_k)  <=  s_n = sum over excited states exp(-n E),

and F(s_low) <= kappa(n) with F(s) = log((1+s)^2 / (1+s^2)).

Run: uv run --with numpy python3 ritz_lower_sum_check.py
"""
import numpy as np

rng = np.random.default_rng(20261208)


def one_trial(dim, sectors, m, n, t0, t):
    # exact spectrum: vacuum energy 0, excited energies random in [0.6, 4]
    energies = [np.sort(rng.uniform(0.6, 4.0, size=dim)) for _ in range(sectors)]
    energies[0][0] = 0.0
    mult = [1] + [int(rng.integers(1, 7)) for _ in range(sectors - 1)]  # multiplicity of each sector's levels
    s_exact = sum(d * np.exp(-n * e[(1 if a == 0 else 0):]).sum() for a, (e, d) in enumerate(zip(energies, mult)))
    s2_exact = sum(d * np.exp(-2 * n * e[(1 if a == 0 else 0):]).sum() for a, (e, d) in enumerate(zip(energies, mult)))
    kappa = 2 * np.log1p(s_exact) - np.log1p(s2_exact)
    s_low = 0.0
    worst = -np.inf
    for a, (e, d) in enumerate(zip(energies, mult)):
        basis = np.linalg.qr(rng.normal(size=(dim, dim)))[0]  # eigenvectors of this sector
        psi = rng.normal(size=(dim, m))
        if a == 0:
            psi[0, :] = 0.0  # coefficient along the vacuum removed (vacuum subtraction)
        psi = basis @ psi
        def corr(tt):
            return psi.T @ (basis @ np.diag(np.exp(-tt * e)) @ basis.T) @ psi
        c0, c1 = corr(t0), corr(t)
        w, v = np.linalg.eigh(c0)
        h = v @ np.diag(w ** -0.5) @ v.T
        mu = np.sort(np.linalg.eigvalsh(h @ c1 @ h))[::-1]
        ritz = -np.log(mu) / (t - t0)
        exact = e[(1 if a == 0 else 0):][:m]
        worst = max(worst, float(np.max(exact - ritz)))  # must be <= 0 up to rounding
        s_low += d * np.exp(-n * ritz).sum()
    f = np.log((1 + s_low) ** 2 / (1 + s_low ** 2))
    return s_low, s_exact, f, kappa, worst


def main():
    bad = 0
    ratios = []
    for trial in range(2000):
        dim = int(rng.integers(8, 40))
        sectors = int(rng.integers(1, 6))
        m = int(rng.integers(1, 6))
        n = int(rng.integers(2, 9))
        t0 = int(rng.integers(0, 3))
        t = t0 + int(rng.integers(1, 3))
        s_low, s_exact, f, kappa, worst = one_trial(dim, sectors, m, n, t0, t)
        ok = s_low <= s_exact * (1 + 1e-9) and worst <= 1e-9 and (s_exact > 1 or f <= kappa + 1e-12)
        bad += not ok
        ratios.append(s_low / s_exact)
    print(f"trials: 2000; violations of (Ritz energy >= exact energy, s_low <= s_n, F(s_low) <= kappa): {bad}")
    print(f"captured fraction s_low / s_n: min {min(ratios):.4f}, median {np.median(ratios):.4f}, max {max(ratios):.4f}")


main()
