"""Registered readings of YM-R109v from the eighteen run files (see design.md).

Run: python3 reduce.py
"""
import math


def load(name):
    out = {}
    for line in open(name):
        if line.startswith("#"):
            continue
        label, r, mean, err = line.split()
        out[(label, int(r))] = (float(mean), float(err))
    return out


def main():
    print("values at separation (8,8) [diagonal] and (1,0); one standard error in parentheses")
    print("beta start  C_flat(8,8)      C_diag(8,8)      C_left(8,8)      E_diag(8,8)      E_diag(1,0)      E_flat(8,8)      E_left(8,8)")
    verdict = {}
    for beta in (2, 4, 6):
        ok2 = ok3 = True
        for start in ("hot", "cold"):
            d = {f: load(f"run-{f}-b{beta}-{start}.txt") for f in ("flat", "diag", "left")}
            cf, cd, cl = d["flat"][("C_diag", 8)], d["diag"][("C_diag", 8)], d["left"][("C_diag", 8)]
            ed, ed1 = d["diag"][("E_diag", 8)], d["diag"][("E_axis", 1)]
            ef, el = d["flat"][("E_diag", 8)], d["left"][("E_diag", 8)]
            z2 = (cd[0] - cf[0]) / math.hypot(cd[1], cf[1])
            sym_flat = (ef[0] - cf[0] / 4) / math.hypot(ef[1], cf[1] / 4)
            sym_left = (el[0] - cl[0] / 4) / math.hypot(el[1], cl[1] / 4)
            r2 = z2 > 5
            r3 = ed[0] >= 0.2 and ed[0] >= 0.5 * ed1[0] and abs(sym_flat) <= 5 and abs(sym_left) <= 5
            ok2 &= r2
            ok3 &= r3
            fmt = lambda v: f"{v[0]:.4f}({v[1]:.4f})"
            print(f"{beta:3d}  {start:4s}  {fmt(cf):15s}  {fmt(cd):15s}  {fmt(cl):15s}  {fmt(ed):15s}  {fmt(ed1):15s}  {fmt(ef):15s}  {fmt(el):15s}")
            print(f"           reading 2: (C_diag - C_flat)/error = {z2:+.1f} -> {r2};  reading 3: {r3}"
                  f"  [E = C/4 checks: flat {sym_flat:+.2f}, left {sym_left:+.2f} standard errors]")
        verdict[beta] = (ok2, ok3)
    print()
    for beta, (a, b) in verdict.items():
        print(f"beta = {beta}: reading 2 (violation, both replicas) {a}; reading 3 (no decay, both replicas) {b}")
    print("\ndecay of E along the diagonal, hot replicas (r = 1 .. 8):")
    for beta in (2, 4, 6):
        for f in ("flat", "diag", "left"):
            d = load(f"run-{f}-b{beta}-hot.txt")
            print(f"  beta={beta} {f:4s}: " + " ".join(f"{d[('E_diag', r)][0]:.3f}" for r in range(1, 9)))


main()
