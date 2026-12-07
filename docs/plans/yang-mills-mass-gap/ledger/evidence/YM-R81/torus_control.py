"""Exact algebra and lattice incidence checks for the fixed four-torus argument."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def based_edge_word(site, axis, lengths):
    end = list(site)
    end[axis] = (end[axis]+1) % lengths[axis]
    def tree_path(v):
        return [j+1 for j, s in enumerate(v) for _ in range(s)]
    return tree_path(site)+[axis+1]+[-s for s in reversed(tree_path(end))]


def filling_area(word):
    # A swap of two different coordinate steps inserts one elementary plaquette.
    # Inverse steps next to one another cancel without using a plaquette.
    word = word[:]
    swaps = 0
    for end in range(len(word), 1, -1):
        for k in range(end-1):
            if abs(word[k]) > abs(word[k+1]):
                word[k], word[k+1] = word[k+1], word[k]
                swaps += 1
    stack = []
    for s in word:
        if stack and stack[-1] == -s:
            stack.pop()
        else:
            stack.append(s)
    assert not stack
    return swaps


for lengths in [(3, 3, 3, 2), (3, 3, 3, 4), (4, 4, 4, 2)]:
    areas = []
    distinct = set()
    for site in product(*(range(n) for n in lengths)):
        for axis, length in enumerate(lengths):
            loop = based_edge_word(site, axis, lengths)
            if site[axis] == length-1:
                # A straight winding representative based at the origin.
                loop += [-(axis+1)]*length
            areas.append(filling_area(loop))
            distinct.add((site, axis))
    for i, j in combinations(range(4), 2):
        a, b = [i+1]*lengths[i], [j+1]*lengths[j]
        areas.append(filling_area(a+b+[-s for s in a]+[-s for s in b]))
    sites = prod(lengths)
    edges = len(distinct)
    chords = edges-sites+1
    print(f"shape={lengths} edges={edges}, chords={chords}, winding=4, "
          f"other chords={chords-4}, maximum tested filling={max(areas)}")
    assert chords-4 == 3*sites-3


def cross(u, v):
    return (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])


def multiply(q, r):
    w, u = q[0], q[1:]
    t, v = r[0], r[1:]
    return (w*t-sum(a*b for a, b in zip(u, v)),
            *(w*b+t*a+c for a, b, c in zip(u, v, cross(u, v))))


def unit(v):
    norm = sum(a*a for a in v)
    return (F(1-norm, 1+norm), *(F(2*a, 1+norm) for a in v))


def inverse(q):
    return (q[0], *(-a for a in q[1:]))


quaternions = [unit(v) for v in [(0, 0, 0), (1, 0, 0), (1, 2, -1), (-3, 1, 2), (2, -2, 1)]]
for q, r in product(quaternions, repeat=2):
    comm = multiply(multiply(q, r), multiply(inverse(q), inverse(r)))
    assert 1-comm[0] == 2*sum(t*t for t in cross(q[1:], r[1:]))
print("25 exact quaternion Wilson commutator identities agree")
