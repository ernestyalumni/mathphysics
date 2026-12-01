"""YM-R66 stage 1: the R58 reference, the one-site stage identity, and what a good switch rate leaves open.

Cases A1-A3 and C1 of design.md. The R58 numbers quoted here are copied from
ledger/evidence/YM-R58/controls.tsv at revision 377091b of the PI branch (not on master); this script
recomputes them with its own code and compares.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import exp, fsum, log, sqrt

from ladder import (PB, PREF, P58, Ladder, endpoint_ratio, enumerate_stages, flog, stage_stats,
                    transfer_stages)

R58_TABLE = """0 1 85/156 1033/2496 89/156
0 2 5881/10124 211199/485952 6349/10124
0 4 1536541/2480828 380738525/833558208 11940295/17365796
1 1 5881/9945 2083/4080 5921/9945
1 2 142999/215135 1133053/2065296 144559/215135
1 4 274188709/369023165 10437890291/17713111920 39733867/52717595
3 1 10755787/16730883 4239817/6863952 10422179/16730883
3 2 274188709/361930469 4633009/6863952 261177997/361930469
3 4 546360046735/620822865551 21936813547577/29799497546448 513429934663/620822865551"""

R58_PRODUCT = """1 0.999999372 -3.13854988e-07 0.3199999 0.34000005 0.400000031 -0.013733277 0.0137320216
4 0.999997489 -1.25541995e-06 0.735932662 0.132033669 0.204800064 -0.054933108 0.0549280864
16 0.999989957 -5.02167981e-06 0.988538437 0.00573078156 0.0140737665 -0.219732432 0.219712346
64 0.999959827 -2.00867192e-05 0.999999859 7.02589746e-08 3.13856663e-07 -0.878929728 0.878849382
256 0.999839319 -8.03468768e-05 0.999999994 8.94789348e-27 7.76274636e-26 -3.51571891 3.51539753"""


def single_site(site, s, t):
    lad = Ladder([site])
    return stage_stats(transfer_stages(lad, s, t, (0,))["dists"][1])


def whole_seam(rho_dist, sites):
    """Exact distribution of the whole-seam ratio for independent identical sites, then its statistics."""
    common = 1
    for mass in rho_dist.values():
        common = common * mass.denominator // __import__("math").gcd(common, mass.denominator)
    single = {rho: int(mass * common) for rho, mass in rho_dist.items()}
    dist = {F(1): 1}
    for _ in range(sites):
        new = defaultdict(int)
        for rho, mass in dist.items():
            for rho1, mass1 in single.items():
                new[rho * rho1] += mass * mass1
        dist = new
    return stage_stats({(rho.numerator, rho.denominator): mass for rho, mass in dist.items()})


def geometric_brackets(rho_dist, sites, intervals):
    """Endpoint-slope brackets on log q along the geometric path, as R58 computed them."""
    total = sum(rho_dist.values())
    items = [(float(mass / total), flog(rho)) for rho, mass in rho_dist.items()]

    def slope(lam):
        weights = [p * exp(lam * lr) for p, lr in items]
        return sites * fsum(w * lr for w, (p, lr) in zip(weights, items)) / fsum(weights)

    slopes = [slope(j / intervals) for j in range(intervals + 1)]
    return fsum(slopes[:-1]) / intervals, fsum(slopes[1:]) / intervals


def main():
    print("# A1. R58 nonuniform single-site table recomputed (N = 1, P58)")
    print("s\tt\tq exact\told seam omitted\tendpoint half weights omitted\tequals R58 record")
    recorded = {tuple(row.split()[:2]): row.split()[2:] for row in R58_TABLE.splitlines()}
    lad = Ladder([P58])
    for s, t in product((0, 1, 3), (1, 2, 4)):
        E = enumerate_stages(lad, s, t, (0,))
        q = F(E["sums"][1], E["sums"][0])
        assert q == endpoint_ratio(lad, s, t)
        mine = [str(q), str(E["whole_drop"]), str(E["nohalf"][1])]
        same = mine == recorded[(str(s), str(t))]
        assert same
        print(s, t, *mine, same, sep="\t")

    print("\n# A2. Product reference (Pref sites, excited ratio 4/5, t = 64): whole seam against one-site stages")
    one = single_site(PREF, 0, 64)
    r, t = F(4, 5), 64
    assert one["q"] == 1 / (1 + r ** t)
    assert set(one["rho"]) == {F(9), F(1), F(1, 9)}
    print("sites\tq\tmean signed label\tvariance\twhole-seam switch\tswitch upper\tlog q lower 64\tlog q upper 64"
          "\tR58 digits reproduced\tone-site stage switch")
    for row in R58_PRODUCT.splitlines():
        cells = row.split()
        sites = int(cells[0])
        whole = whole_seam(one["rho"], sites)
        assert whole["q"] == one["q"] ** sites
        q = float(whole["q"])
        upper = whole["bc"] * sqrt(q) / (1 + q)
        low, high = geometric_brackets(one["rho"], sites, 64)
        mine = [f"{v:.9g}" for v in (q, float(whole["mean"]), float(whole["var"]), float(whole["sw"]), upper)]
        slopes_ok = abs(low - float(cells[6])) < 2e-9 * abs(low) and abs(high - float(cells[7])) < 2e-9 * abs(high)
        same = mine == cells[1:6] and slopes_ok
        assert same and float(whole["sw"]) <= upper
        print(sites, *mine, f"{low:.9g}", f"{high:.9g}", same, f"{float(one['sw']):.12g}", sep="\t")
    print(f"one-site switch minus 17/50 = {float(one['sw'] - F(17, 50)):.6e}")
    print(f"one-site: P(rho = 1) = {float(one['p_same'])}, lower bound P(rho = 1)/(1+q) = "
          f"{float(one['p_same'] / (1 + one['q'])):.12g}")

    print("\n# A3. Spectator cancellation: three independent nonuniform sites, s = 1, t = 2, full enumeration")
    print("order\tstage\tsite\tq_j staged\tq one-site\tsw_j staged\tsw one-site\trho law equal\tall equal")
    sites = [P58, PREF, PB]
    lad = Ladder(sites)
    isolated = [single_site(site, 1, 2) for site in sites]
    for order in ((0, 1, 2), (2, 0, 1)):
        E = enumerate_stages(lad, 1, 2, order)
        assert F(E["sums"][3], E["sums"][0]) == endpoint_ratio(lad, 1, 2)
        for j in range(1, 4):
            i = order[j - 1]
            st = stage_stats(E["dists"][j])
            total = sum(st["rho"].values())
            iso_total = sum(isolated[i]["rho"].values())
            law = {rho: mass / total for rho, mass in st["rho"].items()} == \
                  {rho: mass / iso_total for rho, mass in isolated[i]["rho"].items()}
            same = st["q"] == isolated[i]["q"] and st["sw"] == isolated[i]["sw"] and law
            assert same
            print(order, j, i, st["q"], isolated[i]["q"], st["sw"], isolated[i]["sw"], law, same, sep="\t")

    print("\n# C1. Precision of the product reference: one stage, and the total over m one-site stages")
    D1, v1, mean1 = one["D"], float(one["var"]), float(one["mean"])
    sigma2 = 4 * v1 / (1 - mean1 ** 2) ** 2
    print(f"D_j = {D1:.9e}\tJensen upper U_j = {one['U']:.9g}\tJensen lower L_j = {one['L']:.9g}"
          f"\tobserver variance v_j = {v1:.9g}\tvariance of log q_j per sample = {sigma2:.9g}")
    print(f"direct average of rho under W_(j-1): relative variance = "
          f"{float(sum(m * rho * rho for rho, m in one['rho'].items()) / sum(one['rho'].values()) / one['q'] ** 2 - 1):.9g}")
    eps = F(1, 900)
    print("sites m\tD = -log q\tsum of U_j\tstage samples for s.e. 1/900 (equal allocation)\t"
          "whole-seam samples if the mixture could be drawn independently\twhole-seam label refreshes per switch")
    for sites in (1, 4, 16, 64, 256):
        whole = whole_seam(one["rho"], sites)
        staged = sites ** 2 * sigma2 / float(eps) ** 2
        wv, wm = float(whole["var"]), float(whole["mean"])
        direct = 4 * wv / (1 - wm ** 2) ** 2 / float(eps) ** 2
        print(sites, f"{sites * D1:.9e}", f"{sites * one['U']:.9g}", f"{staged:.4e}", f"{direct:.4e}",
              f"{1 / float(whole['sw']):.4e}", sep="\t")


if __name__ == "__main__":
    main()
