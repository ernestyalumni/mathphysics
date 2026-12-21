from fractions import Fraction as F
from itertools import product


def G(d):
    if not any(d):
        return F(1)
    if max(map(abs, d)) > 1:
        return F(0)
    k = sum(v != 0 for v in d)
    if k == 1:
        return F(1, 4)
    if k in (3, 4):
        return F(-1, 16)
    return F(0)


def solve_ones(a):
    n = len(a)
    a = [row[:] + [F(1)] for row in a]
    for c in range(n):
        p = next(i for i in range(c, n) if a[i][c])
        a[c], a[p] = a[p], a[c]
        q = a[c][c]
        a[c] = [v / q for v in a[c]]
        for i in range(n):
            if i != c and a[i][c]:
                q = a[i][c]
                a[i] = [u - q * v for u, v in zip(a[i], a[c])]
    return [a[i][-1] for i in range(n)]


for r in range(1, 7):
    pts = list(product(range(r), repeat=4))

    def rep(p):
        return tuple(sorted(min(v, r - 1 - v) for v in p))

    orbits = {}
    for p in pts:
        orbits.setdefault(rep(p), []).append(p)
    reps = sorted(orbits)
    index = {s: i for i, s in enumerate(reps)}
    sizes = [len(orbits[s]) for s in reps]
    assert sum(sizes) == r**4

    def row(p):
        return [
            sum((G(tuple(u - v for u, v in zip(p, q)))
                 for q in orbits[t]), F(0))
            for t in reps
        ]

    a = [row(orbits[s][0]) for s in reps]
    for k, s in enumerate(reps):
        assert all(row(p) == a[k] for p in orbits[s])

    x = solve_ones(a)
    full_x = [x[index[rep(p)]] for p in pts]

    for p in pts:
        residual = sum((
            G(tuple(u - v for u, v in zip(p, q))) * y
            for q, y in zip(pts, full_x)
        ), F(0)) - 1
        assert residual == 0

    total = sum((F(w) * y for w, y in zip(sizes, x)), F(0))
    assert total == sum(full_x, F(0))
    gamma = F(r**4) / total
    ge_one = int(gamma >= 1)
    print(r, gamma, ge_one, sep=",")


def coefficient(d):
    p = F(1)
    for v in d:
        p *= max(F(1) - F(abs(v), 4), F(0))
    sign = 1 if sum(d) % 2 == 0 else -1
    return F(1) - F(32, 21) * p - F(sign, 7)


classes = []
for k in range(1, 5):
    values = {
        coefficient(d)
        for d in product((-1, 0, 1), repeat=4)
        if sum(v != 0 for v in d) == k
    }
    assert len(values) == 1
    classes.append(values.pop())

min_far = min(
    coefficient(d)
    for d in product(range(-4, 5), repeat=4)
    if max(map(abs, d)) > 1
)
assert classes == [F(0), F(0), F(1, 2), F(3, 8)]
assert min_far == F(2, 21)
print("class=" + ",".join(map(str, classes)) + ",min_far=" + str(min_far))
