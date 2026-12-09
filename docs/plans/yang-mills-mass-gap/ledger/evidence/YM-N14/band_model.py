"""Model inputs for the design of YM-N14 (no Monte Carlo data; nothing here is a prediction of a run).

One free scalar band on the spatial torus (2n)^3 at inverse temperature n:
  s    = sum over the (2n)^3 momenta of exp(-n E(p)),
  cost = -sum log tanh(n E(p) / 2)     (the Bose gas of that band: 2 log(1+S(n)) - log(1+S(2n))),
with the free lattice dispersion cosh E = cosh m + sum_i (1 - cos p_i) or the continuum one
E^2 = m^2 + p^2 (momenta folded to the first zone).

The first block reproduces the exploratory table of YM-N06 (its lines 124-134): 0.020, 0.036,
0.0090, 0.019 for (n, beta) = (6, 2.25), (6, 2.30), (8, 2.35), (8, 2.40), with the masses printed
in the same note. The second block is the cell H6 of YM-N13 with the mass interpolated linearly in
beta between the two n = 6 couplings; the spin-two mass is a guess and is labelled so. The third block
is the n = 8 cell at the same physical size.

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

    # block 3: the n = 8 cell at the same physical size x = 2.30 (added on December 9)
    n = 8
    table = [(2.2, 0.4690), (2.3, 0.3690), (2.4, 0.2660), (2.5, 0.1881), (2.6, 0.1326), (2.7, 0.1005)]
    target = math.log(2.30 / n)
    for (b0, a0), (b1, a1) in zip(table, table[1:]):
        if math.log(a1) <= target <= math.log(a0):
            beta = b0 + (target - math.log(a0)) / (math.log(a1) - math.log(a0)) * (b1 - b0)
    m0 = 1.086 + (0.968 - 1.086) * (beta - 2.35) / 0.05
    print(f"\nblock 3: cell H8 (n = 8, x = 2.30): beta = {beta:.4f} from the scale table, a m0 = {m0:.4f} by linear interpolation")
    sl, cl, shells = band(n, m0, True)
    sc, cc, shells_c = band(n, m0, False)
    print(f"scalar band:    lattice s = {sl:.5f} cost = {cl:.5f};  continuum s = {sc:.5f} cost = {cc:.5f}")
    total = sum(shells.values())
    acc = 0.0
    line = []
    for k2 in sorted(shells):
        acc += shells[k2]
        if k2 in (0, 1, 2, 3, 4, 6, 9, 14, 20, 27):
            line.append(f"p^2<={k2}: {acc / total:.3f}")
    print("cumulative share of the lattice sum by shell (units of (2 pi/16)^2):  " + "  ".join(line))
    m2 = 1.5 * m0
    print(f"five spin-two states at a m = {m2:.3f} (1.5 times the scalar mass, a guess): "
          f"lattice s = {5 * band(n, m2, True)[0]:.5f}; continuum s = {5 * band(n, m2, False)[0]:.5f}")
    for label, sh in (("lower sum p^2<=6, scalar only, lattice dispersion", shells), ("the same with the continuum dispersion", shells_c)):
        s6 = sum(v for k, v in sh.items() if k <= 6)
        print(f"{label}: s = {s6:.5f}, F(s) = {math.log((1 + s6) ** 2 / (1 + s6 * s6)):.5f}")
    print(f"sites of the spectroscopy lattice 16^3 x 40: {16 ** 3 * 40}")

    # block 4: validation cells (added on December 9 with the revision): the model value of the excited
    # trace without flux, which enters the factor c = 1 + S^c of the validation
    print("\nblock 4: validation cells, scalar band with the free lattice dispersion")
    for label, n, beta, m in (("E4 (x = 1.75)", 4, 2.2290, 1.519 + (1.372 - 1.519) * (2.2290 - 2.20) / 0.05),
                              ("F6 (x = 1.90)", 6, 2.3467, 1.221 + (1.097 - 1.221) * (2.3467 - 2.30) / 0.05)):
        sl, cl, _ = band(n, m, True)
        sc, cc, _ = band(n, m, False)
        print(f"{label}: n = {n}, beta = {beta}, a m0 = {m:.4f}: s = {sl:.4f} (lattice), {sc:.4f} (continuum)")


main()
