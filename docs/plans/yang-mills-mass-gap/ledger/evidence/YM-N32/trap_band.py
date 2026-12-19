#!/usr/bin/env python3
"""Exact finite low-temperature Schur matrix in the six trap basis."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import json
import numpy as np

from block_oracle import geometry, cycle_basis, project, syndrome


def encode(x):
    return [x.numerator, x.denominator]


def solve(matrix, rhs):
    """Gauss-Jordan block solve over rational numbers with exact residual."""
    n = len(matrix)
    width = len(rhs[0])
    work = [list(row) + list(vector) for row, vector in zip(matrix, rhs)]
    for p in range(n):
        pivot = next(i for i in range(p, n) if work[i][p])
        work[p], work[pivot] = work[pivot], work[p]
        scale = work[p][p]
        work[p] = [x / scale for x in work[p]]
        for i in range(n):
            if i != p and work[i][p]:
                multiplier = work[i][p]
                work[i] = [a-multiplier*b for a,b in zip(work[i], work[p])]
    result = [row[n:] for row in work]
    for i in range(n):
        for j in range(width):
            assert sum(matrix[i][k]*result[k][j] for k in range(n)) == rhs[i][j]
    return result


def main():
    vertices, edges, faces = geometry(4)
    full, chords = cycle_basis(vertices, edges, range(len(edges)))
    states = np.arange(1 << len(chords), dtype=np.int32)
    parity = np.fromiter((i.bit_count() & 1 for i in range(states.size)),
                         dtype=np.uint8, count=states.size)
    defect = np.zeros(states.size, dtype=np.int16)
    for face in faces:
        defect += parity[states & project(sum(1 << e for e in face[3]), chords)]
    labels = list(combinations(range(4), 2))
    traps = []
    for i,j in labels:
        field = sum(1 << e for e, (v,u) in enumerate(edges)
                    if (u ^ v) == (1 << i) and (v & (1 << j)))
        orbit = sum(((field & f).bit_count() & 1) << k for k,f in enumerate(full))
        assert defect[orbit] == 4
        traps.append(orbit)
    assert len(set(traps)) == 6
    level = states[defect == 5]
    assert level.size == 288
    n = level.size
    H = [defaultdict(Fraction) for _ in range(n)]
    V = [[Fraction(0) for _ in traps] for _ in level]
    for v in vertices:
        exterior = [e for e, (a, _) in enumerate(edges) if a != v]
        cycles, _ = cycle_basis(vertices, edges, exterior)
        masks = [project(m, chords) for m in cycles]
        key = syndrome(states, masks, parity)
        minimum = np.full(1 << len(masks), 100, dtype=np.int16)
        np.minimum.at(minimum, key, defect)
        min_groups = defaultdict(list)
        for a, state in enumerate(level.tolist()):
            H[a][a] += 1
            k = int(key[state])
            if minimum[k] == 5:
                min_groups[k].append(a)
            for j, x in enumerate(traps):
                if k == int(key[x]):
                    V[a][j] += 1
        for group in min_groups.values():
            weight = Fraction(1, len(group))
            for a in group:
                for b in group:
                    H[a][b] -= weight
    incidence = [sum(row[j] for row in V) for j in range(6)]
    assert incidence == [18]*6
    X = [[Fraction(0) for _ in traps] for _ in level]
    unseen = set(range(n))
    block_sizes = []
    while unseen:
        seed = min(unseen)
        stack = [seed]
        unseen.remove(seed)
        block = []
        while stack:
            i = stack.pop()
            block.append(i)
            for j, value in H[i].items():
                if value and j in unseen:
                    unseen.remove(j)
                    stack.append(j)
        block_sizes.append(len(block))
        answer = solve([[H[i][j] for j in block] for i in block],
                       [V[i] for i in block])
        for i, row in zip(block, answer):
            X[i] = row
    E = [[(incidence[i] if i == j else Fraction(0))
          - sum(V[k][i]*X[k][j] for k in range(n))
          for j in range(6)] for i in range(6)]
    a, b, c = E[0][0], E[0][1], E[0][5]
    for i, pair1 in enumerate(labels):
        for j, pair2 in enumerate(labels):
            expected = a if i==j else (b if set(pair1) & set(pair2) else c)
            assert E[i][j] == expected
    eigenvalues = [a+4*b+c, a-c, a-2*b+c]
    assert min(eigenvalues) > 0 and min(eigenvalues) == eigenvalues[0]
    output = {"incidence": [int(x) for x in incidence], "saddle_states": int(n),
              "block_sizes": sorted(block_sizes),
              "matrix": [[encode(x) for x in row] for row in E],
              "eigenvalues": [encode(x) for x in eigenvalues]}
    print(json.dumps(output, sort_keys=True))


if __name__ == "__main__":
    main()
