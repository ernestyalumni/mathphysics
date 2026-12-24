# YM-GLUE19: the boxes of the ladder at the 16 positions of the gauge pattern of YM-GLUE12 (remark of YM-GLUE19r on item 1.4 (a)).
# Two positions are equivalent if a signed permutation of the axes of the box (a relabeling of its 2^d sites) maps one set of fixed links to the other.
import itertools; from geo import Box, gauge_link
def classes(sides):
    d = [i for i in range(4) if sides[i] == 2]; out = {}
    for o in itertools.product(range(2), repeat=4):
        for ori in set(itertools.permutations(sides)):
            B = Box(ori, True, o); D = [i for i in range(4) if ori[i] == 2]; F = {(tuple(x[i] for i in D), D.index(m)) for (x, m), f in zip(B.L, B.fixed) if f}; best = None
            for p in itertools.permutations(range(len(D))):
                for fl in itertools.product(range(2), repeat=len(D)):
                    G = []
                    for x, m in F:
                        y = [0]*len(D); 
                        for i in range(len(D)): y[p[i]] = x[i] ^ fl[i]
                        y[p[m]] = 0; G.append((tuple(y), p[m]))
                    G = tuple(sorted(G)); best = G if best is None or G < best else best
            out.setdefault(best, []).append((ori, o))
    return out
for s in ((2, 2, 1, 1), (2, 2, 2, 1), (2, 2, 2, 2)):
    c = classes(s); print("box", s, "patterns up to the symmetry of the box:", len(c), "; fixed links and number of placements:", sorted((len(k), len(v)) for k, v in c.items()), "; the class of ladder.py contains", [len(v) for k, v in c.items() if (s, (0, 0, 0, 0)) in v][0], "placements")
