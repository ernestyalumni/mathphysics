"""Exact two-point function of the SU(2) chiral model on an N-cycle with one bond carrying exp(i theta sigma_3).

C_m(theta) = < a0(g_0 g_m^{-1}) > along the arc of m bonds that does not carry the special bond:
  Z   = sum_d c_d^N chi_d(theta) / d^(N-1),            c_d = 2 d I_d(beta) / beta,  d = 2j + 1,
  N_m = sum_d b_d c_d^(N-m) chi_d(theta) / d^(N-m),    b_d = ( c_{d-1}^m / (d-1)^(m-1) + c_{d+1}^m / (d+1)^(m-1) ) / 2,
the formulas of ledger/evidence/YM-R108/cycle_general.py (on another branch), copied here so that the control is
self-contained.

Run: uv run --with mpmath python3 cycle_exact.py <N> <beta> <theta/pi>
"""
import sys
import mpmath as mp

mp.mp.dps = 40


def chi(d, theta):
    s = mp.sin(theta)
    if abs(s) < mp.mpf(10) ** (-30):
        return mp.mpf(d) if mp.cos(theta) > 0 else mp.mpf(d) * (-1) ** (d - 1)
    return mp.sin(d * theta) / s


def two_point(n, m, beta, theta, dmax=160):
    c = {d: 2 * d * mp.besseli(d, beta) / beta for d in range(1, dmax + 2)}
    z = mp.fsum(c[d] ** n * chi(d, theta) / mp.mpf(d) ** (n - 1) for d in range(1, dmax + 1))
    num = mp.mpf(0)
    for d in range(1, dmax + 1):
        lower = c[d - 1] ** m / mp.mpf(d - 1) ** (m - 1) if d > 1 else 0
        upper = c[d + 1] ** m / mp.mpf(d + 1) ** (m - 1)
        num += (lower + upper) / 2 * c[d] ** (n - m) * chi(d, theta) / mp.mpf(d) ** (n - m)
    return num / z


if __name__ == "__main__":
    n, beta, frac = int(sys.argv[1]), mp.mpf(sys.argv[2]), mp.mpf(sys.argv[3])
    for m in range(1, n):
        print(m, mp.nstr(two_point(n, m, beta, mp.pi * frac), 12))
