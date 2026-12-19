#!/usr/bin/env python3
"""Exact zero-temperature block heat-bath nullity on the open Boolean Z2 d-cube.

Independent reducer via regauged single-link toggles.

Vertices are integers 0..2^d-1. Positive edges (v, i) run along bits i unset in v,
from v to v | (1 << i). The tree parent of v > 0 is v minus its highest set bit;
tree links are gauged to zero with site flips, so the chord bits label the gauge
orbit. The defect of a state is the number of negative elementary plaquettes.

At each vertex v, all positive outgoing links of v are varied. Each single-link
toggle, regauged to the tree, is a GF(2) vector in chord coordinates. These span a
subspace W_v. The state space is partitioned into cosets of W_v. Within each coset,
the minimum-defect members are joined in one equality class (union-find star), and
every nonminimum member is marked downhill. Equality components are collected over
all vertices. A component is closed if none of its members is downhill.

Usage: python3 block_nullity.py d     (d in {2, 3, 4})
"""

import argparse
import json
import sys
from collections import Counter
from math import comb

import numpy as np


def build_lattice(d):
    V = 1 << d
    edges = []
    for v in range(V):
        for i in range(d):
            if not (v >> i) & 1:
                edges.append((v, i))
    eidx = {e: k for k, e in enumerate(edges)}
    E = len(edges)
    assert E == d * (1 << (d - 1))

    # Tree: parent(v) = v minus its highest set bit, via edge (parent, h).
    parent = [None] * V
    tree_edge = [None] * V
    for v in range(1, V):
        h = v.bit_length() - 1
        p = v ^ (1 << h)
        assert not (p >> h) & 1
        parent[v] = p
        tree_edge[v] = eidx[(p, h)]
    tree_set = set(tree_edge[1:])
    assert len(tree_set) == V - 1

    chords = [k for k in range(E) if k not in tree_set]
    chord_pos = {k: j for j, k in enumerate(chords)}
    C = len(chords)
    assert C == E - V + 1

    # Plaquettes: (v, i<j) with both bits unset in v.
    plaqs = []
    for v in range(V):
        for i in range(d):
            if (v >> i) & 1:
                continue
            for j in range(i + 1, d):
                if (v >> j) & 1:
                    continue
                plaqs.append((
                    eidx[(v, i)],
                    eidx[(v, j)],
                    eidx[(v | (1 << i), j)],
                    eidx[(v | (1 << j), i)],
                ))
    assert len(plaqs) == comb(d, 2) * (1 << (d - 2))

    return V, edges, eidx, parent, tree_edge, chords, chord_pos, plaqs


def canonicalize(x, V, edges, parent, tree_edge, chords):
    """Gauge-fix a link configuration x (list of 0/1 per edge) so all tree links
    are zero; return the chord bits as an integer."""
    g = [0] * V
    for v in range(1, V):  # parent(v) < v, so increasing order suffices
        g[v] = g[parent[v]] ^ x[tree_edge[v]]
    # Check that tree links vanish after the gauge transformation.
    for v in range(1, V):
        u, i = edges[tree_edge[v]]
        assert (x[tree_edge[v]] ^ g[u] ^ g[u | (1 << i)]) == 0
    out = 0
    for j, k in enumerate(chords):
        u, i = edges[k]
        if x[k] ^ g[u] ^ g[u | (1 << i)]:
            out |= 1 << j
    return out


def echelon_insert(basis, x):
    """basis: dict pivot -> vector, fully reduced (each pivot bit appears only in
    its own vector). Insert x; return True if the rank increased."""
    for p, b in basis.items():
        if (x >> p) & 1:
            x ^= b
    if x == 0:
        return False
    p = x.bit_length() - 1
    for q in list(basis.keys()):
        if (basis[q] >> p) & 1:
            basis[q] ^= x
    basis[p] = x
    return True


class UnionFind:
    def __init__(self, n):
        self.parent = list(range(n))
        self.size = [1] * n

    def find(self, a):
        par = self.parent
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    def union(self, a, b):
        ra = self.find(a)
        rb = self.find(b)
        if ra == rb:
            return
        if self.size[ra] < self.size[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        self.size[ra] += self.size[rb]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("d", type=int, choices=[2, 3, 4])
    args = ap.parse_args()
    d = args.d

    V, edges, eidx, parent, tree_edge, chords, chord_pos, plaqs = build_lattice(d)
    E = len(edges)
    C = len(chords)
    N = 1 << C
    assert N <= (1 << 17)

    # Regauged single-link toggle vectors in chord coordinates.
    toggle = []
    for k in range(E):
        x = [0] * E
        x[k] = 1
        c = canonicalize(x, V, edges, parent, tree_edge, chords)
        if k in chord_pos:
            assert c == (1 << chord_pos[k])
        toggle.append(c)

    # Defects, exact integer arithmetic.
    states = np.arange(N, dtype=np.int64)
    chord_bits = [((states >> j) & 1).astype(np.int64) for j in range(C)]
    zero = np.zeros(N, dtype=np.int64)
    defect = np.zeros(N, dtype=np.int64)
    for pl in plaqs:
        par = zero.copy()
        for k in pl:
            if k in chord_pos:
                par ^= chord_bits[chord_pos[k]]
        defect += par
    del chord_bits

    uf = UnionFind(N)
    downhill = np.zeros(N, dtype=bool)

    for v in range(V):
        basis = {}
        for i in range(d):
            if not (v >> i) & 1:
                echelon_insert(basis, toggle[eidx[(v, i)]])
        # Coset representative: clear all pivot bits (unique by full reduction).
        rep = states.copy()
        for p, b in basis.items():
            m = (rep >> p) & 1
            rep ^= m * np.int64(b)
        if basis:
            for p in basis:
                assert not np.any((rep >> p) & 1)

        order = np.lexsort((defect, rep))
        sr = rep[order]
        sd = defect[order]
        start = np.empty(N, dtype=bool)
        start[0] = True
        start[1:] = sr[1:] != sr[:-1]
        gid = np.cumsum(start) - 1
        first_pos = np.flatnonzero(start)
        leader_sorted = order[first_pos][gid]
        min_sorted = sd[first_pos][gid]
        is_min = sd == min_sorted

        # Coset sizes must equal 2^rank.
        sizes = np.diff(np.append(first_pos, N))
        assert np.all(sizes == (1 << len(basis)))

        downhill[order[~is_min]] = True

        sel = is_min & ~start
        members = order[sel].tolist()
        leaders = leader_sorted[sel].tolist()
        for a, b in zip(members, leaders):
            uf.union(a, b)

    roots = np.fromiter((uf.find(i) for i in range(N)), dtype=np.int64, count=N)
    uniq_roots, comp_sizes = np.unique(roots, return_counts=True)
    size_of = dict(zip(uniq_roots.tolist(), comp_sizes.tolist()))
    n_components = len(uniq_roots)

    # Components are uniform in defect (unions only join equal-minimum members).
    root_defect = {}
    for r, dv in zip(roots.tolist(), defect.tolist()):
        if r in root_defect:
            assert root_defect[r] == dv
        else:
            root_defect[r] = dv

    downhill_roots = set(np.unique(roots[downhill]).tolist())
    closed_roots = [r for r in uniq_roots.tolist() if r not in downhill_roots]

    tally = Counter((root_defect[r], size_of[r]) for r in closed_roots)
    closed = sorted([dv, sz, mult] for (dv, sz), mult in tally.items())

    # Assertions: unique flat (vacuum) state, closed singleton component.
    assert int(np.count_nonzero(defect == 0)) == 1
    assert int(defect[0]) == 0
    r0 = uf.find(0)
    assert r0 in closed_roots
    assert size_of[r0] == 1
    assert [c for c in closed if c[0] == 0] == [[0, 1, 1]]
    if d == 2:
        assert len(closed_roots) == 1

    result = {
        "dimension": d,
        "states": N,
        "downhill": int(np.count_nonzero(downhill)),
        "components": n_components,
        "closed": closed,
    }
    json.dump(result, sys.stdout)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
