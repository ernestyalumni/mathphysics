"""YM-R66 stage 3: one-sided budgets for -log q from block-conditional seam ratios (cases C2-C5).

For a block B around stage j and a boundary datum eta, r_j(eta) = Z_B^(j)(eta) / Z_B^(j-1)(eta) and
q_j = E_(j-1)[r_j]. Exact consequences checked here:
  sandwich      inf r_j <= q_j <= sup r_j
  Jensen        D_j <= E_(j-1)[-log r_j] = D_j + KL_j,  KL_j = relative entropy of the boundary laws
  good set      D_j <= eps - log(1 - P_(j-1)(r_j < exp(-eps)))        (best eps reported)
  two-factor    D_j(t) - D_j(T) <= -log(1 - (sup r - inf r) tau_j / q_j(T)),  tau_j = TV of the boundary
                laws at loop lengths t and T (registered weaker form: (sup r / inf r - 1) tau_j)
SEED is the R57 threshold 1/90 for -log q.
"""
import sys
from fractions import Fraction as F

from ladder import (PB, PREF, PW, P58, Ladder, Ring, endpoint_ratio, flog, stage_stats, transfer_stages,
                    window_stage_blocks)

SEED = 1 / 90


def g(value, digits=6):
    return f"{value:.{digits}g}"


def c2():
    print("# C2. Product reference (Pref, s = 32, t = 64), slice windows of half-width w; totals are for 256 sites")
    lad = Ladder([PREF])
    s, t = 32, 64
    D1 = -flog(endpoint_ratio(lad, s, t))
    print(f"D_j = {D1:.9e}; 256 D_j = {256 * D1:.9e}; seed threshold 1/90 = {SEED:.9g}")
    for T in (128, 256):
        print(f"reference loop T = {T}: D_j(T) = {-flog(endpoint_ratio(lad, s, T)):.6e}")
    print("w\tsup(-log r)\tsup ratio to (4/5)^(2w+1)\tKL\tKL ratio to (4/5)^(4w+2)\tchi2\ttau (T=128)"
          "\ttwo-factor registered / D_j\ttwo-factor sharper / D_j\t256 sup\t256 (D_j+KL)\t256 sharper"
          "\tuniform passes\tJensen passes\ttwo-factor passes\ttwo-factor pushforward / D_j")
    first = {"uniform": None, "jensen": None}
    worst_sharper = 0.0
    for w in range(0, 31):
        b = window_stage_blocks(lad, s, t, (0,), w, 128)[0]
        b256 = window_stage_blocks(lad, s, t, (0,), w, 256)[0]
        assert abs(b["D"] - D1) < 1e-18
        rho = 0.8
        uni, jen = 256 * b["sup"] <= SEED, 256 * (b["D"] + b["KL"]) <= SEED
        two = 256 * (b["two_sharper"] + b["DT"]) <= SEED
        if uni and first["uniform"] is None:
            first["uniform"] = w
        if jen and first["jensen"] is None:
            first["jensen"] = w
        worst_sharper = max(worst_sharper, b["two_sharper"] / D1, b256["two_sharper"] / D1)
        print(w, g(b["sup"]), g(b["sup"] / rho ** (2 * w + 1)), g(b["KL"]), g(b["KL"] / rho ** (4 * w + 2)),
              g(b["chi2"]), g(float(b["tau"])), g(b["two_registered"] / D1), g(b["two_sharper"] / D1),
              g(256 * b["sup"]), g(256 * (b["D"] + b["KL"])), g(256 * (b["two_sharper"] + b["DT"])), uni, jen, two,
              g(b["two_push"] / D1), sep="\t")
    print(f"prediction 7: first w with uniform budget below 1/90: {first['uniform']} (predicted >= 20); "
          f"first w with Jensen window budget below 1/90: {first['jensen']} (predicted 9..14); "
          f"largest sharper two-factor bound / D_j over w and both T: {worst_sharper:.6g} (predicted <= 2)")


def c3_case(name, sites, c, s, t, T, widths):
    lad = Ladder(sites, c=c)
    order = tuple(range(lad.N))
    Dt, DT = -flog(endpoint_ratio(lad, s, t)), -flog(endpoint_ratio(lad, s, T))
    rows = []
    for w in widths:
        blocks = window_stage_blocks(lad, s, t, order, w, T)
        assert abs(sum(b["D"] for b in blocks) - Dt) < 1e-12 and abs(sum(b["DT"] for b in blocks) - DT) < 1e-12
        sup = sum(b["sup"] for b in blocks)
        kl = sum(b["KL"] for b in blocks)
        good = sum(b["good"] for b in blocks)
        reg = sum(b["two_registered"] for b in blocks)
        sharp = sum(b["two_sharper"] for b in blocks)
        push = sum(b["two_push"] for b in blocks)
        stage_thermal = [b["D"] - b["DT"] for b in blocks]
        thermal = Dt - DT
        rows.append((w, sharp / thermal if thermal > 0 else float("nan"), reg / thermal if thermal > 0 else float("nan")))
        print(name, c if not isinstance(c, list) else "mixed", w, g(Dt, 9), g(DT, 9), g(thermal, 9),
              g(min(b["D"] for b in blocks)), g(max(b["D"] for b in blocks)), g(sup), g(Dt + kl, 9), g(good, 9),
              g(max(b["chi2"] for b in blocks)), g(float(sum(b["tau"] for b in blocks))), g(reg), g(sharp),
              g(sharp / thermal) if thermal > 0 else "n/a", Dt <= SEED, sup <= SEED, Dt + kl <= SEED,
              DT + sharp <= SEED, g(push), g(push / thermal) if thermal > 0 else "n/a", DT + push <= SEED,
              g(min(stage_thermal)), g(max(stage_thermal)), sep="\t")
    return rows


def c3():
    print("\n# C3. Interacting ladder, slice windows by time transfer; all columns are sums over the N stages")
    print("case\tc\tw\tD(t)\tD(T)\tD(t)-D(T)\tmin D_j\tmax D_j\tsum sup(-log r)\tJensen D+sum KL\tsum good-set bound"
          "\tmax chi2\tsum tau\ttwo-factor registered\ttwo-factor sharper\tsharper / (D(t)-D(T))"
          "\tseed holds\tuniform passes\tJensen passes\tD(T)+two-factor passes\ttwo-factor pushforward"
          "\tpushforward / (D(t)-D(T))\tD(T)+pushforward passes\tmin_j D_j(t)-D_j(T)\tmax_j D_j(t)-D_j(T)")
    outcome = []
    for c in ("1", "5/4", "3/2", "2", "4"):
        rows = c3_case("C3a N=2", [PREF] * 2, c, 16, 32, 64, (0, 1, 2, 4, 8, 15))
        outcome.append(("C3a", c, rows))
    for c in ("1", "3/2", "4"):
        rows = c3_case("C3b N=3", [PREF] * 3, c, 16, 32, 64, (0, 1, 2, 4, 8, 15))
        outcome.append(("C3b", c, rows))
    c3_case("C3c N=3 nonuniform", [P58, PREF, PB], ["3/2", "5/4", "2"], 8, 16, 32, (0, 1, 2, 4, 7))
    mild = [ratio for name, c, rows in outcome if F(c) <= F(3, 2) for w, ratio, reg in rows if w >= 1]
    strong = [ratio for name, c, rows in outcome if F(c) == 4 for w, ratio, reg in rows if w >= 1]
    mild_reg = [reg for name, c, rows in outcome if F(c) <= F(3, 2) for w, ratio, reg in rows if w >= 1]
    print(f"prediction 8: sharper two-factor bound / (D(t)-D(T)) for c <= 3/2, w >= 1: max {max(mild):.6g} "
          f"(registered weaker form: max {max(mild_reg):.6g}; predicted <= 10); at c = 4, w >= 1: max {max(strong):.6g}")


def ring_profile(site, c, d, N, s=1, t=3):
    ring = Ring(site, c, d, s, t)
    W = ring.weights(N)
    D = [-flog(F(W[j], W[j - 1])) for j in range(1, N + 1)]
    acc, run = [], 0.0
    for value in D:
        run += value
        acc.append(run)
    return ring, W, D, acc


def c4():
    print("\n# C4. Homogeneous ring of Pw sites (excited ratio 1/20), s = 1, t = 3, contiguous stages, column transfer")
    print("c\td\tN\tD = -log q\tseed holds\tD/N\tD_1\tD_2\tD_mid\tD_(N-1)\tD_N\tmax accumulated\tmin accumulated"
          "\tbulk spread (max |D_j/D_mid - 1|, N/4 < j <= 3N/4)\tsw first\tsw mid\tsw last\tv first\tv mid\tv last")
    grid = [(c, "1") for c in ("1", "5/4", "3/2", "2")] + [("1", "2")]
    spread64 = []
    for c, d in grid:
        for N in (4, 8, 16, 32, 64):
            ring, W, D, acc = ring_profile(PW, c, d, N)
            mid = N // 2
            bulk = [abs(D[j - 1] / D[mid - 1] - 1) for j in range(N // 4 + 1, 3 * N // 4 + 1)]
            stats = [stage_stats(ring.stage_dist(N, j)) for j in (1, mid, N)]
            assert all(st["q"] == F(W[j], W[j - 1]) for st, j in zip(stats, (1, mid, N)))
            if N == 64 and (c, d) != ("1", "1"):
                spread64.append(max(bulk))
            print(c, d, N, g(acc[-1], 9), acc[-1] <= SEED, g(acc[-1] / N, 9), g(D[0], 9), g(D[1], 9), g(D[mid - 1], 9),
                  g(D[N - 2], 9), g(D[N - 1], 9), g(max(acc), 9), g(min(acc), 9), g(max(bulk)),
                  *(g(float(st["sw"])) for st in stats), *(g(float(st["var"])) for st in stats), sep="\t")
        sys.stdout.flush()
    print(f"prediction 5 (bulk stages equal to relative 1e-6 at N = 64, interacting rows): largest spread {max(spread64):.3g}")

    print("\n# C4 blocks. Middle stage of N = 16, spatial blocks of radius ell (all times), boundary = two columns")
    print("c\td\tell\tD_j\tinf(-log r)\tsup(-log r)\tKL\tchi2\tgood-set bound\tsup / D_j")
    for c, d in grid:
        ring = Ring(PW, c, d, 1, 3)
        for ell in (0, 1, 2, 3):
            b = ring.block(16, 8, ell)
            print(c, d, ell, g(b["D"], 9), g(b["inf"], 9), g(b["sup"], 9), g(b["KL"]), g(b["chi2"]), g(b["good"], 9),
                  g(b["sup"] / b["D"]) if b["D"] > 0 else "n/a", sep="\t")
        sys.stdout.flush()


def c5():
    print("\n# C5. Uniform hypothesis U(ell) on the ring, N = 16: sums over all 16 stages")
    print("c\td\tD = -log q\tseed holds\tell\tsum sup(-log r)\tU(ell) holds\tsum inf(-log r)\tJensen D + sum KL"
          "\tJensen passes\tsum good-set bound\tgood-set passes")
    falsified = []
    for c, d in [(c, "1") for c in ("1", "5/4", "3/2", "2")] + [("1", "2")]:
        ring = Ring(PW, c, d, 1, 3)
        W = ring.weights(16)
        D = -flog(F(W[16], W[0]))
        for ell in (0, 1, 2, 3):
            blocks = [ring.block(16, j, ell) for j in range(1, 17)]
            assert abs(sum(b["D"] for b in blocks) - D) < 1e-12
            sup = sum(b["sup"] for b in blocks)
            inf = sum(b["inf"] for b in blocks)
            kl = sum(b["KL"] for b in blocks)
            good = sum(b["good"] for b in blocks)
            assert inf <= D + 1e-15 <= sup + 2e-15 and D <= good + 1e-15 and kl >= -1e-15
            if D <= SEED and sup > SEED:
                falsified.append((c, d, ell))
            print(c, d, g(D, 9), D <= SEED, ell, g(sup, 9), sup <= SEED, g(inf, 9), g(D + kl, 9), D + kl <= SEED,
                  g(good, 9), good <= SEED, sep="\t")
        sys.stdout.flush()
    print(f"prediction 9: (c, d, ell) with the seed holding and U(ell) failing: {falsified}")


if __name__ == "__main__":
    parts = sys.argv[1:] or ["c2", "c3", "c4", "c5"]
    for part in parts:
        {"c2": c2, "c3": c3, "c4": c4, "c5": c5}[part]()
        sys.stdout.flush()
