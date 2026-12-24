# YM-GLUE19: boxes with sides n_1 x ... x n_4 in Z^4, with or without the gauge of YM-GLUE12 (one link of every plaquette set to 1).
# Threshold: boxes are taken in all orientations and positions; N0 = boxes containing a link, N1 = boxes containing an adjacent pair, threshold 1 - N1/N0.
import itertools, numpy as np
AXIS = {}  # YM-GLUE12, Lemma 1: direction of the gauge link at a site, by parities
for d, w in enumerate(("0000 1000 0111 1111", "0010 0110 1001 1101", "0001 0011 1100 1110", "0100 0101 1010 1011")):
    for p in w.split(): AXIS[tuple(int(c) for c in p)] = d
ad = lambda x, m, s=1: tuple(x[j]+s*(j == m) for j in range(4))
def gauge_link(l): return AXIS[tuple(c % 2 for c in l[0])] == l[1]
class Box:
    def __init__(s, sides, gauge, origin=(0, 0, 0, 0)):
        s.sides = sides; s.L = [(x, m) for x in itertools.product(*[range(k) for k in sides]) for m in range(4) if x[m] < sides[m]-1]; ix = {l: i for i, l in enumerate(s.L)}; s.nl = len(s.L)
        s.fixed = np.array([gauge and gauge_link((tuple(a+b for a, b in zip(x, origin)), m)) for x, m in s.L]); s.act = np.flatnonzero(~s.fixed); s.S = []
        for x, m in s.L:
            r = []
            for k in range(4):
                if k == m: continue
                if x[k] < sides[k]-1: r.append((ix[(x, k)], ix[(ad(x, k), m)], ix[(ad(x, m), k)], 1))
                if x[k] > 0: y = ad(x, k, -1); r.append((ix[(y, k)], ix[(y, m)], ix[(ad(y, m), k)], 0))
            s.S.append(r)
        s.m = np.array([6-len(r) for r in s.S], float)
    def geometry(s): return "\n".join([f"{s.nl} {len(s.act)}", " ".join(map(str, s.act))]+[f"{len(r)} "+" ".join(f"{a} {b} {c} {t}" for a, b, c, t in r) for r in s.S])+"\n"
def threshold(sides):
    """count over all placements of the orientations of the box, for a link and for its 18 neighbors; also checks that other pairs lie in no more boxes"""
    O = sorted(set(itertools.permutations(sides))); l0 = ((0, 0, 0, 0), 0); R = range(-max(sides)+1, 1); inside = lambda l, o, b: all(b[j] <= l[0][j] and l[0][j]+(j == l[1]) <= b[j]+o[j]-1 for j in range(4))
    P = [(o, b) for o in O for b in itertools.product(R, repeat=4) if inside(l0, o, b)]; adj = set()
    for k in (1, 2, 3):
        for y in ((0, 0, 0, 0), ad((0, 0, 0, 0), k, -1)): adj |= {(y, 0), (ad(y, 0), k), (ad(y, k), 0), (y, k)}
    adj.discard(l0); r = max(sides); cnt = {(x, m): sum(inside((x, m), o, b) for o, b in P) for x in itertools.product(range(-r+1, r), repeat=4) for m in range(4) if (x, m) != l0}
    a = {cnt[l] for l in adj}; other = max(v for l, v in cnt.items() if l not in adj); assert len(a) == 1 and other <= min(a), (a, other); return 1-min(a)/len(P), len(P), min(a), other
if __name__ == "__main__":
    for s in ((2,2,1,1), (2,2,2,1), (2,2,2,2), (3,3,3,3)): t = threshold(s) if max(s) < 3 else threshold(s); g = Box(s, True); print("box", s, "links", g.nl, "free in the gauge", len(g.act), "largest field", int(max(g.m)), "threshold %.4f" % t[0], "boxes per link, per adjacent pair, most for another pair", t[1:])
    k = {}
    for o in itertools.product(range(2), repeat=4):
        g = Box((2, 2, 2, 2), True, o); k.setdefault((len(g.act), tuple(sorted(sum(1 for t in g.S[l] for e in t[:3] if not g.fixed[e]) for l in g.act))), []).append(o)
    print("hypercubes at the 16 positions of the gauge pattern:", {a: len(b) for a, b in k.items()})
