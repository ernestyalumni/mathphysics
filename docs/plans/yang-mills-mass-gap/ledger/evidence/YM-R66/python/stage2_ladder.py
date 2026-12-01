"""YM-R66 stage 2: staged seam replacement on the interacting ladder, cases B0-B7 of design.md.

Every case is computed three ways (enumeration E, time transfer T, column transfer S). Identities are
asserted; the outcomes of the registered predictions are printed, not asserted.
"""
from fractions import Fraction as F

from ladder import (PB, PREF, P3A, P3U, P58, Ladder, column_stage_sums, endpoint_ratio, enumerate_stages,
                    flog, prod, stage_stats, transfer_stages)

CASES = [
    ("B0", "N=2 (Pref,Pref) c=1 d=1 s=2 t=3: independent limit", [PREF, PREF], 1, 1, [(2, 3)], [(0, 1)]),
    ("B1", "N=2 (Pref,Pref) c=3/2 d=1 s=2 t=3", [PREF, PREF], "3/2", 1, [(2, 3)], [(0, 1)]),
    ("B2", "N=3 (P58,Pref,Pb) c=(3/2,5/4,2) d=1 s=1 t=2", [P58, PREF, PB], ["3/2", "5/4", 2], 1, [(1, 2)],
     [(0, 1, 2)]),
    ("B3", "N=3 Pref c=1 d=2 s=1 t=3", [PREF] * 3, 1, 2, [(1, 3)], [(0, 1, 2)]),
    ("B4", "N=4 (P58,Pb,Pref,P58) c=3/2 d=4/3 s=1 t=2", [P58, PB, PREF, P58], "3/2", "4/3", [(1, 2)],
     [(0, 1, 2, 3), (0, 2, 1, 3)]),
    ("B5", "N=3 Pref c=4 d=1 s=2 t=3", [PREF] * 3, 4, 1, [(2, 3)], [(0, 1, 2)]),
    ("B6", "N=2 (P58,Pb) c=3/2 d=5/4, edge lengths", [P58, PB], "3/2", "5/4", [(0, 1), (0, 2), (1, 1)], [(0, 1)]),
    ("B7", "N=2 three-state (P3a,P3u) c=3/2 d=1 s=1 t=2", [P3A, P3U], "3/2", 1, [(1, 2)], [(0, 1)]),
]
HALF_CONTROL_MUST_EQUAL = {"B0", "B3"}   # no half weight changes there (prediction 3)


def main():
    min_sw, min_case = None, None
    var_range = [None, None]
    control_outcomes = []
    for name, text, sites, c, d, lengths, orders in CASES:
        lad = Ladder(sites, c=c, d=d)
        for s, t in lengths:
            q = endpoint_ratio(lad, s, t)
            print(f"# {name}  {text}  [s={s} t={t}]")
            print(f"q = {q} = {float(q):.15g}\tD = -log q = {-flog(q):.12g}")
            for order in orders:
                E = enumerate_stages(lad, s, t, order)
                T = transfer_stages(lad, s, t, order)
                S = column_stage_sums(lad, s, t, order)
                N = lad.N
                qE = [F(E["sums"][j], E["sums"][j - 1]) for j in range(1, N + 1)]
                qT = [T["sums"][j] / T["sums"][j - 1] for j in range(1, N + 1)]
                qS = [S[j] / S[j - 1] for j in range(1, N + 1)]
                stE = [stage_stats(E["dists"][j]) for j in range(1, N + 1)]
                stT = [stage_stats(T["dists"][j]) for j in range(1, N + 1)]
                assert qE == qT == qS and prod(qE) == q, "methods disagree"
                assert list(T["sums"]) == list(S), "absolute normalization of T and S"
                assert all(a["q"] == b["q"] == e and a["sw"] == b["sw"] for a, b, e in zip(stE, stT, qE))
                drop = prod(E["drop"][1:])
                nohalf = prod(E["nohalf"][1:])
                print(f"order {order}: E = T = S as rationals, product of stage ratios = q: True")
                print(f"controls: whole old seam omitted {float(E['whole_drop']):.12g} (differs from q: "
                      f"{E['whole_drop'] != q}); staged old factor dropped {float(drop):.12g} (differs: {drop != q}); "
                      f"half weight omitted {float(nohalf):.12g} (differs: {nohalf != q})")
                control_outcomes.append((name, s, t, E["whole_drop"] != q, drop != q, nohalf != q))
                print("stage\tsite\tq_j\tD_j\taccumulated -log\tsw_j\tfloor 1/(2cosh^2(Delta/2))\tfloor P(rho=1)/(1+q_j)"
                      "\tv_j\tBC_j\tU_j\tL_j\tmax|log rho|")
                acc = 0.0
                for j, st in enumerate(stE, 1):
                    acc += st["D"]
                    sw = float(st["sw"])
                    assert sw >= st["sw_floor"] * (1 - 1e-12) and st["sw"] >= st["p_same"] / (1 + st["q"])
                    assert st["L"] <= st["D"] + 1e-15 <= st["U"] + 2e-15
                    if min_sw is None or sw < min_sw:
                        min_sw, min_case = sw, f"{name} s={s} t={t} order {order} stage {j}"
                    v = float(st["var"])
                    if lad.c != [F(1)] * len(lad.c) or lad.d != [F(1)] * len(lad.d):
                        var_range = [v if var_range[0] is None else min(v, var_range[0]),
                                     v if var_range[1] is None else max(v, var_range[1])]
                    print(j, order[j - 1], f"{float(st['q']):.12g}", f"{st['D']:.12g}", f"{acc:.12g}", f"{sw:.12g}",
                          f"{st['sw_floor']:.6g}", f"{float(st['p_same'] / (1 + st['q'])):.6g}", f"{v:.9g}",
                          f"{st['bc']:.9g}", f"{st['U']:.9g}", f"{st['L']:.9g}", f"{st['delta']:.6g}", sep="\t")
                assert abs(acc + flog(q)) < 1e-12
            print()

    print("# Outcome of the registered predictions for stage 2")
    print("1. E = T = S and exact telescoping in every case and order: True (asserted)")
    lad = Ladder([PREF])
    one = stage_stats(transfer_stages(lad, 2, 3, (0,))["dists"][1])
    lad2 = Ladder([PREF, PREF])
    two = [stage_stats(d) for d in enumerate_stages(lad2, 2, 3, (0, 1))["dists"][1:]]
    print(f"2. B0 stages equal the isolated one-site ratio and switch probability: "
          f"{all(st['q'] == one['q'] and st['sw'] == one['sw'] for st in two)}")
    expected = all((whole and dropped) and (half or name in HALF_CONTROL_MUST_EQUAL)
                   for name, s, t, whole, dropped, half in control_outcomes if name != "B0" and name != "B3")
    must_equal = all(not half for name, s, t, whole, dropped, half in control_outcomes
                     if name in HALF_CONTROL_MUST_EQUAL)
    print(f"3. both wrong estimators differ from q in B1, B2, B4-B7: {expected}; "
          f"half-weight control equals q where no half weight changes (B0, B3): {must_equal}")
    print(f"4. smallest stage switch probability over all B cases: {min_sw:.9g} at {min_case}; all >= 0.1: {min_sw >= 0.1}")
    print(f"6. observer variance over interacting stages: [{var_range[0]:.6g}, {var_range[1]:.6g}]; "
          f"inside [0.15, 0.6]: {0.15 <= var_range[0] and var_range[1] <= 0.6}")


if __name__ == "__main__":
    main()
