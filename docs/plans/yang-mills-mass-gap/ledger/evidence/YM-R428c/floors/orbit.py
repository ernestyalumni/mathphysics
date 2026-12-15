"""Compress or expand K5c2 positive witnesses by the 48 cube symmetries."""
from itertools import permutations
from pathlib import Path
from fractions import Fraction as F
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubeio import Cube, TRIPLES, check, labels
from floors import C, LEVELS, indices


def edge_actions():
    edges = [next((v, d) for v, star in enumerate(TRIPLES)
                  for d, link in enumerate(star) if link == e) for e in range(12)]
    result = []
    for axes in permutations(range(3)):
        for t in range(8):
            action = []
            for v, d in edges:
                w = sum(((v >> j) & 1) << axes[j] for j in range(3)) ^ t
                action.append(TRIPLES[w][axes[d]])
            check(sorted(action) == list(range(12)), "edge permutation")
            result.append(tuple(action))
    check(len(set(result)) == 48, "cube group")
    return result


def orbits(G):
    actions = edge_actions()
    inverse = {w: i for i, w in enumerate(G.w)}
    assigned = set()
    groups = []
    for i, w in enumerate(G.w):
        if i in assigned or G.degree[i] > 20 or G.K[i] < 9:
            continue
        l = labels(w)
        group = sorted({inverse[sum(a << (4*e) for a, e in zip(l, action))]
                        for action in actions})
        check(group[0] == i and 48 % len(group) == 0, "orbit representative")
        check(not assigned.intersection(group), "orbit collision")
        check(all((G.R[j], G.K[j], G.degree[j]) == (G.R[i], G.K[i], G.degree[i])
                  for j in group), "metric and costs")
        groups.append(group)
        assigned.update(group)
    check(assigned == set(indices(G, 9)), "partition")
    return {E: [g for g in groups if G.K[g[0]] >= E] for E in LEVELS}


def transform(G, source, mode):
    blocks = orbits(G)
    lengths = {}
    with open(source) as reader:
        for c in C:
            for E in LEVELS:
                a, b, e, g, d, n, *seq = map(int, next(reader).split())
                check((F(a, b), e, len(seq)) == (c, E, n), "header")
                if n == 0:
                    check(F(g, d) == E-6*c, "baseline")
                    out = []
                else:
                    I = indices(G, E)
                    groups = blocks[E]
                    check(min(seq) > 0, "strict entries")
                    if mode == "pack":
                        check(n == len(I), "full vector")
                        vec = dict(zip(I, seq))
                        out = [(48//len(block))*sum(vec[j] for j in block) for block in groups]
                    else:
                        check(n == len(groups), "short vector")
                        vec = {j: h for h, block in zip(seq, groups) for j in block}
                        out = [vec[j] for j in I]
                    lengths[E] = len(I), len(groups)
                print(a, b, E, g, d, len(out), *out)
        check(not reader.read().strip(), "trailing input")
    print(lengths, file=sys.stderr)


if __name__ == "__main__":
    check(len(sys.argv) == 4 and sys.argv[1] in ("pack", "expand"), "pack/expand GRAPH INPUT")
    transform(Cube(sys.argv[2]), sys.argv[3], sys.argv[1])
