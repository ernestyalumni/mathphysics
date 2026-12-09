"""Model inputs for the design of YM-N14 (no Monte Carlo data; nothing here is a prediction of a run).

One free scalar band on the spatial torus (2n)^3 at inverse temperature n:
  s    = sum over the (2n)^3 momenta of exp(-n E(p)),
  cost = -sum log tanh(n E(p) / 2)     (the Bose gas of that band: 2 log(1+S(n)) - log(1+S(2n))),
with the free lattice dispersion cosh E = cosh m + sum_i (1 - cos p_i) or the continuum one
E^2 = m^2 + p^2 (momenta folded to the first zone).

The first block reproduces the exploratory table of YM-N06 (its lines 124-134): 0.020, 0.036,
0.0090, 0.019 for (n, beta) = (6, 2.25), (6, 2.30), (8, 2.35), (8, 2.40), with the masses printed
in the same note. The second block is the cell H6 of YM-N13 with the mass interpolated linearly in
beta between the two n = 6 couplings; the spin-two mass is a guess and is labelled so.

Run: python3 band_model.py
"""
import itertools
import math


def band(n, m, lattice):
    L = 2 * n
    s = 0.0
    cost = 0.0
    shells = {}
    for ks in itertools.product(range(L), repeat=3):
        q = [min(k, L - k) for k in ks]
        if lattice:
            e = math.acosh(math.cosh(m) + sum(1 - math.cos(2 * math.pi * k / L) for k in q))
        else:
            e = math.sqrt(m * m + sum((2 * math.pi * k / L) ** 2 for k in q))
        w = math.exp(-n * e)
        s += w
        cost += -math.log(math.tanh(n * e / 2))
        k2 = sum(k * k for k in q)
        shells[k2] = shells.get(k2, 0.0) + w
    return s, cost, shells


def main():
    print("block 1: YM-N06 masses, one scalar band")
    print(" n  beta   a m0    lattice: s       cost     continuum: s     cost")
    for n, beta, m in ((6, 2.25, 1.366), (6, 2.30, 1.221), (6, 2.35, 1.097), (8, 2.35, 1.086), (8, 2.40, 0.968)):
        sl, cl, _ = band(n, m, True)
        sc, cc, _ = band(n, m, False)
        print(f"{n:2d}  {beta:.2f}  {m:.3f}   {sl:.5f}  {cl:.5f}      {sc:.5f}  {cc:.5f}")

    n, beta = 6, 2.2841
    m0 = 1.366 + (1.221 - 1.366) * (beta - 2.25) / 0.05
    print(f"\nblock 2: cell H6 (n = 6, beta = {beta}), a m0 = {m0:.4f} by linear interpolation")
    sl, cl, shells = band(n, m0, True)
    sc, cc, _ = band(n, m0, False)
    print(f"scalar band:    lattice s = {sl:.5f} cost = {cl:.5f};  continuum s = {sc:.5f} cost = {cc:.5f}")
    print(f"zero-momentum term exp(-n m0) = {math.exp(-n * m0):.3e}")
    total = sum(shells.values())
    acc = 0.0
    line = []
    for k2 in sorted(shells):
        acc += shells[k2]
        if k2 in (0, 1, 2, 3, 4, 5, 6, 9, 14, 20, 27):
            line.append(f"p^2<={k2}: {acc / total:.3f}")
    print("cumulative share of the lattice sum by shell (units of (2 pi/12)^2):  " + "  ".join(line))
    m2 = 1.85
    s2l = 5 * band(n, m2, True)[0]
    s2c = 5 * band(n, m2, False)[0]
    print(f"five spin-two states at a m = {m2} (a guess): lattice s = {s2l:.5f}; continuum s = {s2c:.5f}")
    for label, s in (("lower sum p^2<=6, scalar only, lattice dispersion", sum(v for k, v in shells.items() if k <= 6)),
                     ("the same with the continuum dispersion", sum(v for k, v in band(n, m0, False)[2].items() if k <= 6))):
        f = math.log((1 + s) ** 2 / (1 + s * s))
        print(f"{label}: s = {s:.5f}, F(s) = {f:.5f}")
    print(f"threshold 1/45 = {1 / 45:.5f}")


main()
