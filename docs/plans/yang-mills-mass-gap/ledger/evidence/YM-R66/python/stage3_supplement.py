"""YM-R66 stage 3 supplement: cases added AFTER the registered C2-C5 outputs were read.

Reason for each addition (also in README.md, section Deviations):
  S1. Every interacting case of the registered C3 violates the seed (the in-slice coupling orders the Pref
      slices), so the temporal-window budgets had no interacting case in which the seed holds.
  S2. C4 showed junction costs of opposite sign at the first and last stage that exceed 1/90; this checks
      whether differencing against a longer loop removes them stage by stage.
  S3. Scaling of the budget excess with the number of sites on the interacting ring, and sample counts.
These are exploratory in the sense that their parameters were chosen with the registered outputs in view.
"""
import sys
from fractions import Fraction as F

from ladder import PREF, PW, Ring, flog, stage_stats
from stage3_budget import SEED, c3_case, g


def s1():
    print("# S1. Interacting temporal windows in cases where the seed holds (columns as in C3)")
    print("case\tc\tw\tD(t)\tD(T)\tD(t)-D(T)\tmin D_j\tmax D_j\tsum sup(-log r)\tJensen D+sum KL\tsum good-set bound"
          "\tmax chi2\tsum tau\ttwo-factor registered\ttwo-factor sharper\tsharper / (D(t)-D(T))"
          "\tseed holds\tuniform passes\tJensen passes\tD(T)+two-factor passes\ttwo-factor pushforward"
          "\tpushforward / (D(t)-D(T))\tD(T)+pushforward passes\tmin_j D_j(t)-D_j(T)\tmax_j D_j(t)-D_j(T)")
    c3_case("S1 N=2 Pref t=64 T=128", [PREF] * 2, "5/4", 32, 64, 128, (0, 1, 2, 4, 8))
    c3_case("S1 N=2 Pref t=96 T=192", [PREF] * 2, "3/2", 32, 96, 192, (0, 1, 2, 4, 8))
    for c in ("5/4", "3/2", "2"):
        c3_case("S1 N=3 Pw t=6 T=12", [PW] * 3, c, 4, 6, 12, (0, 1, 2))
    c3_case("S1 N=4 Pw t=6 T=12", [PW] * 4, "3/2", 4, 6, 12, (0, 1))
    sys.stdout.flush()


def s2():
    print("\n# S2. Ring of 16 Pw sites, s = 1: stage costs at loop length t = 3 against T = 5")
    print("c\tD(3)\tD(5)\tstage\tD_j(3)\tD_j(5)\tD_j(3)-D_j(5)")
    for c in ("5/4", "3/2"):
        costs = {}
        for t in (3, 5):
            W = Ring(PW, c, "1", 1, t).weights(16)
            costs[t] = [-flog(F(W[j], W[j - 1])) for j in range(1, 17)]
        diff = [a - b for a, b in zip(costs[3], costs[5])]
        for j in (1, 2, 3, 8, 14, 15, 16):
            print(c, g(sum(costs[3]), 9), g(sum(costs[5]), 9), j, g(costs[3][j - 1], 9), g(costs[5][j - 1], 9),
                  g(diff[j - 1], 9), sep="\t")
        print(f"c = {c}: sum_j |D_j(3)| = {sum(abs(v) for v in costs[3]):.9g}; sum_j |D_j(3)-D_j(5)| = "
              f"{sum(abs(v) for v in diff):.9g}; D(3)-D(5) = {sum(diff):.9g}; min_j difference = {min(diff):.6g}; "
              f"largest accumulated difference = {max(sum(diff[:j]) for j in range(1, 17)):.9g}")
        sys.stdout.flush()


def s3():
    print("\n# S3. Ring of Pw sites, c = 3/2, s = 1, t = 3: budget excess and sample count against the number of sites")
    print("N\tD\tell\tuniform excess sum(sup - D_j)\tJensen excess sum KL\tsum chi2\tsum_j sigma_j"
          "\tindependent stage samples for s.e. 1/900 (optimal allocation)")
    ring = Ring(PW, "3/2", "1", 1, 3)
    for N in (8, 12, 16, 24):
        W = ring.weights(N)
        D = -flog(F(W[N], W[0]))
        sigma = 0.0
        for j in range(1, N + 1):
            st = stage_stats(ring.stage_dist(N, j))
            sigma += 2 * float(st["var"]) ** 0.5 / (1 - float(st["mean"]) ** 2)
        for ell in (0, 1, 2):
            blocks = [ring.block(N, j, ell) for j in range(1, N + 1)]
            print(N, g(D, 9), ell, g(sum(b["sup"] - b["D"] for b in blocks), 9), g(sum(b["KL"] for b in blocks), 9),
                  g(sum(b["chi2"] for b in blocks), 9), g(sigma, 9), f"{(sigma * 900) ** 2:.4e}", sep="\t")
        sys.stdout.flush()


if __name__ == "__main__":
    for part in sys.argv[1:] or ["s1", "s2", "s3"]:
        {"s1": s1, "s2": s2, "s3": s3}[part]()
        sys.stdout.flush()
