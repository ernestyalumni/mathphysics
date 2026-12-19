#!/usr/bin/env python3
"""Exact nullspace count of the zero-temperature block generator."""
from collections import Counter
import argparse
import json
import numpy as np

from block_oracle import geometry, cycle_basis, project, syndrome


def compute(dimension):
    vertices, edges, faces = geometry(dimension)
    _, chords = cycle_basis(vertices, edges, range(len(edges)))
    states = np.arange(1 << len(chords), dtype=np.int32)
    parity = np.fromiter((i.bit_count() & 1 for i in range(states.size)),
                         dtype=np.uint8, count=states.size)
    defect = np.zeros(states.size, dtype=np.int16)
    for face in faces:
        defect += parity[states & project(sum(1 << e for e in face[3]), chords)]
    parent = list(range(states.size))
    size = [1] * states.size
    downhill = np.zeros(states.size, dtype=bool)

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def unite(x, y):
        a, b = root(x), root(y)
        if a != b:
            if size[a] < size[b]:
                a, b = b, a
            parent[b] = a
            size[a] += size[b]

    for v in vertices:
        outside = [i for i, (a, _) in enumerate(edges) if a != v]
        cycles, _ = cycle_basis(vertices, edges, outside)
        masks = [project(mask, chords) for mask in cycles]
        keys = syndrome(states, masks, parity)
        classes = 1 << len(masks)
        width = states.size // classes
        order = np.argsort(keys, kind="stable").reshape(classes, width)
        energy = defect[order]
        minima = energy.min(axis=1)
        is_min = energy == minima[:, None]
        downhill[order[~is_min]] = True
        for group, flags in zip(order.tolist(), is_min.tolist()):
            min_members = [x for x, flag in zip(group, flags) if flag]
            for x in min_members[1:]:
                unite(min_members[0], x)
    marked = {root(i) for i in np.flatnonzero(downhill).tolist()}
    closed = Counter()
    components = 0
    for i, p in enumerate(parent):
        if p != i:
            continue
        components += 1
        if i not in marked:
            closed[(int(defect[i]), size[i])] += 1
    assert closed[0, 1] == 1
    if dimension == 2:
        assert sum(closed.values()) == 1
    return {"dimension": dimension, "states": states.size,
            "downhill": int(downhill.sum()), "components": components,
            "closed": [[e, s, c] for (e, s), c in sorted(closed.items())]}


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("dimension", type=int, choices=(2,3,4))
    print(json.dumps(compute(cli.parse_args().dimension), sort_keys=True))
