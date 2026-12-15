"""K5c6b. K5c4b independent selection with family and grid sizes updated."""
import sys
from fractions import Fraction

U = 10 ** 18
FAMS = "DFLTXYR"


def main():
    with open(sys.argv[1]) as f:
        tok = f.read().split()
    if len(tok) % 17:
        raise SystemExit("bad token count")
    groups = {}
    for i in range(0, len(tok), 17):
        r = tok[i:i + 17]
        c = r[0]
        fam = r[1]
        J = int(r[2])
        d = int(r[3])
        p = int(r[4])
        v = [int(x) for x in r[5:]]
        row = {
            "fam": fam, "J": J, "d": d,
            "W0lo": v[0], "W0hi": v[1],
            "W7lo": v[2], "W7hi": v[3],
            "Wlo": v[6], "Whi": v[7],
            "WXlo": v[8], "WXhi": v[9],
            "Dlo": v[10], "Dhi": v[11],
        }
        groups.setdefault((Fraction(c), p, c), []).append(row)

    # tier: (W0 num, W0 den, W num, W den, WX num, WX den, D num, D den)
    tiers = [
        ("P", (9999, 10000), (999, 1000), (99, 100), (1, 100)),
        ("S", (999999, 1000000), (999999, 1000000), (999, 1000), (1, 1000)),
    ]

    out = []
    for key in sorted(groups, key=lambda k: (k[0], k[1])):
        c = key[2]
        p = key[1]
        rows = groups[key]
        w7 = set((r["W7lo"], r["W7hi"]) for r in rows)
        if len(w7) != 1:
            raise SystemExit("W7 not constant for c=%s p=%d" % (c, p))
        w7lo, w7hi = next(iter(w7))
        for tname, t0, tw, tx, td in tiers:
            for flt in "*"+FAMS:
                sel = rows if flt == "*" else [r for r in rows if r["fam"] == flt]
                need = 105 if flt == "*" else 15
                if len(sel) != need:
                    raise SystemExit("bad row count for c=%s p=%d %s: %d" % (c, p, flt, len(sel)))

                def ge(x, t):
                    return x * t[1] >= t[0] * U

                def le(x, t):
                    return x * t[1] <= t[0] * U

                npass = nfail = nunk = 0
                best = None
                bestkey = None
                for r in sel:
                    ok = (ge(r["W0lo"], t0) and ge(r["Wlo"], tw)
                          and ge(r["WXlo"], tx) and le(r["Dhi"], td))
                    if ok:
                        npass += 1
                        idx = FAMS.index(r["fam"])
                        k = (r["d"], r["J"], -r["Wlo"], -r["WXlo"], idx)
                        if bestkey is None or k < bestkey:
                            bestkey = k
                            best = r
                        continue
                    fail = not (ge(r["W0hi"], t0) and ge(r["Whi"], tw)
                                and ge(r["WXhi"], tx) and le(r["Dlo"], td))
                    if fail:
                        nfail += 1
                    else:
                        nunk += 1
                imp = 1 if w7hi * tw[1] < tw[0] * U else 0
                if best is not None:
                    tail = "%s %d %d" % (best["fam"], best["J"], best["d"])
                else:
                    tail = "- 0 -1"
                out.append("%s %d %s %s %d %d %d %d %s" % (
                    c, p, tname, flt, npass, nfail, nunk, imp, tail))
    if out:
        print("\n".join(out))


if __name__ == "__main__":
    main()
