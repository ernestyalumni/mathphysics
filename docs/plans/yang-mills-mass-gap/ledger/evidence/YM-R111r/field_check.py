"""Independent integer field, graph, and real-arithmetic checks for YM-R111r."""
from collections import deque
from itertools import product
from math import log, pi, sqrt

one = (1, 0, 0, 0)
iunit = (0, 1, 0, 0)
junit = (0, 0, 1, 0)


def inverse(q):
    return (q[0], -q[1], -q[2], -q[3])


def multiply(q, r):
    a, b, c, d = q
    u, v, w, x = r
    return (a*u-b*v-c*w-d*x, a*v+b*u+c*x-d*w,
            a*w-b*x+c*u+d*v, a*x+b*w-c*v+d*u)


def link(x, y, dx, dy):
    if dy:
        return one
    if dx == -1:
        return inverse(link(x-1, y, 1, 0))
    return {(0, 0): iunit, (3, 0): inverse(iunit),
            (1, 2): junit, (2, 2): inverse(junit)}.get((x % 4, y % 4), one)


def loop(x, y):
    h = one
    for dx, dy in ((1, 0), (0, 1), (-1, 0), (0, -1)):
        h = multiply(h, link(x, y, dx, dy))
        x, y = x+dx, y+dy
    return h


def distances(neighbors, start):
    found = {start: 0}
    queue = deque([start])
    while queue:
        p = queue.popleft()
        for q in neighbors[p]:
            if q not in found:
                found[q] = found[p] + 1
                queue.append(q)
    return found


def main():
    # All residues include both orientations. Even mirrors agree modulo four.
    directions = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    for x, y in product(range(4), repeat=2):
        for dx, dy in directions:
            b = link(x, y, dx, dy)
            assert b == link(x+4, y, dx, dy) == link(x, y+4, dx, dy)
            assert inverse(b) == link(x+dx, y+dy, -dx, -dy)
            for a in [0, 2]:
                assert b == link(2*a-x, y, -dx, dy) == link(x, 2*a-y, dx, -dy)
    names = {one: '1', iunit: 'i', inverse(iunit): '-i', junit: 'j', inverse(junit): '-j'}
    rows = [' '.join(names[loop(x, y)] for x in range(4)) for y in range(4)]
    assert rows == ['i 1 1 -i', '1 -j j 1', '1 j -j 1', '-i 1 1 i']
    print('Plaquettes, increasing y:', ' / '.join(rows))
    sites = list(product(range(5), repeat=2))
    trivial = {z: [] for z in sites}
    counts = [0, 0, 0]
    for x, y in sites:
        for dx, dy in directions[:2]:
            q = (x+dx, y+dy)
            if q not in trivial:
                continue
            counts[0] += 1
            on_boundary = (dx == 1 and y in (0, 4)) or (dy == 1 and x in (0, 4))
            counts[1] += on_boundary
            b = link(x, y, dx, dy)
            counts[2] += b != one
            if b == one:
                trivial[x, y].append(q)
                trivial[q].append((x, y))
    lengths = distances(trivial, (0, 0))
    assert counts == [40, 16, 6] and len(lengths) == 25 and max(lengths.values()) == 8
    for path in [[(0, 0), (0, 1), (1, 1), (1, 0)],
                 [(1, 2), (1, 1), (2, 1), (2, 2)],
                 [(0, 0), (0, 1), (1, 1), (1, 2)]]:
        assert all(q in trivial[p] for p, q in zip(path, path[1:]))
    basis = [tuple(int(k == l) for k in range(4)) for l in range(4)]
    for u in (iunit, junit):
        for e in basis:
            transformed = multiply(multiply(u, e), inverse(u))
            assert transformed in (e, tuple(-v for v in e))
    fixed = [e for e in basis if all(multiply(u, e) == multiply(e, u) for u in (iunit, junit))]
    assert fixed == [one]
    print('Block: 40 bonds, 16 boundary, 6 nonidentity links; 25 sites connected by identity links; radius 8.')
    print('Common fixed coordinate axes:', fixed)
    a = 8/(3*pi**3)
    kappa = 630000
    logw = -16*log(a)+64+24*log(kappa)-kappa/1436
    assert (sqrt(116)+16)**2 < 718 and logw < -log(2144)
    print(f'Squared mismatch coefficient {(sqrt(116)+16)**2:.9f}, a {a:.10f}, log(w) {logw:.10f}.')
    print('FIELD CHECK PASSED')


if __name__ == '__main__':
    main()
