"""Exact check of YM-R107b on two-dimensional SU(2) lattice gauge theory on a torus.

There A_e(L1, L2) = sum over k of (I_k(beta)/I_1(beta))^(L1 L2), k odd for e = 0 and k even
for e = 1 (k = 2j + 1), so every quantity of Theorem 1 is explicit and the hypotheses of the
abstract statement hold (A_e is the trace of the powers of a positive diagonal operator in
both directions and depends on the area only).

For each (beta, n) with kappa <= 1/19 the script checks, with y = exp(kappa) - 1,
  kappa0 <= kappa,   rho(B_0) <= (y/2)(1 + y^2),   -log rho(B_m) >= 4^m c(kappa), m = 0..4,
  c(kappa) = log(2/y) - log(1 + y^2) - (17/25) kappa,
at 200 digits, skipping kappa < 1e-60, and prints the smallest and the largest margin
  -log rho(B_m)/4^m - c(kappa)  over m = 0..4.

Run: uv run --with mpmath python3 twod_exact_check.py
"""
from mpmath import mp, mpf, besseli, log, exp

mp.dps = 200
KMAX = 400


def sectors(beta, area):
    i1 = besseli(1, beta)
    a0 = mpf(0)
    a1 = mpf(0)
    for k in range(1, KMAX + 1):
        term = exp(area * log(besseli(k, beta) / i1))
        if k % 2:
            a0 += term
        else:
            a1 += term
        if term < mpf(10) ** (-220) * a0:
            break
    else:
        raise AssertionError("series not converged")
    return a0, a1


def main():
    checked = 0
    skipped = 0
    print("beta  n   kappa         kappa0/kappa  rho0/bound    min margin    max margin")
    worst = mpf(0)
    worst_small = mpf(0)
    for beta in (1, 2, 3, 4, 6, 8, 12, 16):
        for n in range(1, 9):
            a0, a1 = sectors(beta, 2 * n * n)
            b0, b1 = sectors(beta, 4 * n * n)
            kappa = 2 * log(a0 + a1) - log(b0 + b1)
            if kappa > mpf(1) / 19:
                continue
            if kappa < mpf(10) ** (-60):
                skipped += 1  # far below the working precision of 200 digits after cancellation
                continue
            kappa0 = 2 * log(a0) - log(b0)
            rho0 = a1 / a0
            y = exp(kappa) - 1
            bound = y / 2 * (1 + y * y)
            c = log(2 / y) - log(1 + y * y) - mpf(17) / 25 * kappa
            assert kappa > 0 and kappa0 <= kappa and rho0 <= bound
            margins = []
            for m in range(5):
                x0, x1 = sectors(beta, 2 * 4 ** m * n * n)
                u = -log(x1 / x0)
                assert u >= 4 ** m * c
                margins.append(u / 4 ** m - c)
            checked += 1
            worst = max(worst, max(margins))
            if kappa <= mpf(1) / 1000:
                worst_small = max(worst_small, max(margins))
            print(f"{beta:4d} {n:2d}  {mp.nstr(kappa, 8):12s}  {mp.nstr(kappa0 / kappa, 6):12s}  "
                  f"{mp.nstr(rho0 / bound, 8):12s}  {mp.nstr(min(margins), 6):12s}  {mp.nstr(max(margins), 6)}")
    print(f"cases with 1e-60 <= kappa <= 1/19: {checked}; skipped with kappa < 1e-60: {skipped}; "
          f"all assertions hold")
    print(f"largest margin: {mp.nstr(worst, 6)}; largest margin among cases with kappa <= 1e-3: {mp.nstr(worst_small, 6)}")


main()
