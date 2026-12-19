#!/usr/bin/env python3
"""DS4 independent-set candidate generation and exact hereditary column check."""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
import random
import numpy as np

D = 4
CLASS_LINKS = tuple((x, a) for x in product(range(2), repeat=D) for a in range(D))
ZERO = (0,) * D
W4_CODES = (
    "0000:0 0000:1 0000:2 0000:3 1100:0 1100:2 1010:2 1010:3 "
    "0110:1 1001:3 0101:1 0011:1 1011:1 0111:0 1111:2"
).split()
W4 = {(tuple(map(int, p[:4])), int(p[-1])) for p in W4_CODES}
CONFIGS = (
    ("universal", set(), ".26", (".24", ".25", ".26", ".27", ".28", ".29")),
    ("G116", {(ZERO, a) for a in range(D)}, ".28",
     (".25", ".26", ".27", ".28", ".30")),
    ("W4F", W4, ".34", (".3163", ".32", ".33", ".34", ".35", ".36", ".38", ".40")),
)


def residue(edge):
    x, a = edge
    return tuple(t % 2 for t in x), a


def label(edge):
    x, a = edge
    return "".join(map(str, x)) + ":" + str(a)


def sqrt_bounds(q):
    unit = 10**6
    lo = isqrt(q.numerator * unit**2 // q.denominator)
    return F(lo, unit), F(lo + 1, unit)


def parameters(beta):
    radius = 6 * beta
    assert radius * radius <= 12
    upper_u = 1 + sqrt_bounds(9 + radius * radius)[1]
    lower_hessian = (8 - upper_u) / upper_u**2
    gradient = 5 * beta / (1 + sqrt_bounds(9 + (5 * beta)**2)[0])
    third = radius / 16
    if radius <= F(2088, 1000):
        lower_v, upper_v = (F(3, 2) + x for x in sqrt_bounds(radius**2 + F(25, 4)))
        source_third = max(
            radius / 24,
            radius * (5 * upper_v + 8) / ((lower_v + 1) * lower_v**3),
        )
        third = min(third, source_third)
    omega = beta**2 * (F(1, 4) - lower_hessian) / 2
    tangent = 11 * beta / 96 + (F(25, 768) + F(5, 576) + F(1, 1536)) * beta**3
    direct, same, different = [], [], []
    for r in range(7):
        x = r * omega
        assert 0 <= x <= 1
        exponential = 1 + x + x*x
        s = F(1, 4) + (exponential - 1) * exponential * F(289, 1000)
        direct.append(beta * s)
        same.append(beta * s * gradient + F(5, 3) * beta**3 * tangent * exponential)
        different.append(beta**2 * s / 4 + beta**3 * third * exponential / 3)
    return direct, same, different


class Geometry:
    def __init__(self, side, fixed):
        self.fixed = fixed
        self.classes = tuple(e for e in CLASS_LINKS if e not in fixed)
        self.class_graph = {}
        sites = list(product(range(side), repeat=D))

        def shift(x, a):
            return tuple((u + (i == a)) % side for i, u in enumerate(x))

        incident = {}
        self.plaq = []
        for x in sites:
            for a, b in combinations(range(D), 2):
                plaquette = ((x, a), (shift(x, a), b), (shift(x, b), a), (x, b))
                number = len(self.plaq)
                self.plaq.append(plaquette)
                for e in plaquette:
                    incident.setdefault(e, []).append(number)
        self.incident = incident
        assert all(len(blocks) == 6 for blocks in incident.values())
        self.partners = {
            e: frozenset(v for block in blocks for v in self.plaq[block]
                         if v != e and residue(v) not in fixed)
            for e, blocks in incident.items()
        }
        for k in self.classes:
            self.class_graph[k] = frozenset(residue(h) for h in self.partners[k])
            assert k not in self.class_graph[k]
        for k, neighbors in self.class_graph.items():
            assert all(k in self.class_graph[h] for h in neighbors)

    def independent(self, chosen):
        chosen = frozenset(chosen)
        if not chosen <= set(self.classes):
            return False
        return all(not (self.class_graph[j] & chosen) for j in chosen)

    def check_actual_plaquettes(self, chosen):
        return all(sum(residue(e) in chosen for e in p) <= 1 for p in self.plaq)

    def rows(self, chosen):
        chosen = frozenset(chosen)
        if not self.independent(chosen):
            raise ValueError("non-independent eliminated class set")
        survivors = tuple(h for h in self.classes if h not in chosen)
        index = {h: i for i, h in enumerate(survivors)}
        counts = [
            sum(residue(j) in chosen for j in self.partners[h])
            for h in survivors
        ]
        assert all(r <= 6 for r in counts)
        rows = []
        for k in survivors:
            direct = tuple(
                index[residue(h)] for h in self.partners[k]
                if residue(h) in index
            )
            eliminated = []
            for j in self.partners[k]:
                if residue(j) not in chosen:
                    continue
                shared = [self.plaq[p] for p in self.incident[k]
                          if j in self.plaq[p]]
                assert len(shared) == 1
                shared = shared[0]
                same = tuple(
                    index[residue(h)] for h in shared
                    if h != k and residue(h) in index
                )
                different = tuple(
                    index[residue(h)] for h in self.partners[j]
                    if h not in shared and residue(h) in index
                )
                eliminated.append((same, different))
            rows.append((direct, eliminated))
        return survivors, counts, rows


def floating_operator(rows, counts, params):
    size = len(rows)
    direct, same, different = [[float(values[r]) for r in counts] for values in params]
    base = np.zeros((size, size))
    delta_rows = []
    owners = []
    for k, (partners, eliminated) in enumerate(rows):
        for h in partners:
            base[k, h] += direct[h]
        for same_set, different_set in eliminated:
            vector = np.zeros(size)
            for h in same_set:
                vector[h] += same[h] - direct[h]
            for h in different_set:
                vector[h] += different[h]
            delta_rows.append(vector)
            owners.append(k)
    delta = np.asarray(delta_rows).reshape((-1, size))
    owner = np.asarray(owners, dtype=np.int64)

    def apply(weights):
        result = base @ weights
        if len(delta):
            values = np.maximum(0.0, delta @ weights)
            result += np.bincount(owner, weights=values, minlength=size)
        return result

    return apply


def optimize(rows, counts, params, iterations):
    operator = floating_operator(rows, counts, params)
    weights = np.ones(len(rows))
    best = float("inf")
    best_weights = weights.copy()
    for _ in range(iterations + 1):
        updated = operator(weights)
        ratio = float(np.max(updated / weights))
        if ratio < best:
            best = ratio
            best_weights = weights.copy()
        scale = float(np.max(updated))
        if scale == 0.0:
            break
        weights = 0.5 * weights + 0.5 * updated / scale
        weights = np.maximum(weights, 1e-6)
        weights /= np.max(weights)
    integer_weights = [max(1, round(100000 * w)) for w in best_weights]
    return best, integer_weights


def exact_rows(rows, counts, params, weights):
    direct, same, different = [[values[r] for r in counts] for values in params]
    results = []
    for k, (partners, eliminated) in enumerate(rows):
        column = sum(weights[h] * direct[h] for h in partners)
        for same_set, different_set in eliminated:
            change = sum(weights[h] * (same[h] - direct[h]) for h in same_set)
            change += sum(weights[h] * different[h] for h in different_set)
            column += max(F(0), change)
        results.append(column / weights[k])
    return results


def candidate_sets(geometry, rng):
    yield frozenset()
    orders = (
        sorted(geometry.classes, key=lambda k: len(geometry.class_graph[k])),
        sorted(geometry.classes, key=lambda k: -len(geometry.class_graph[k])),
    )
    for order in orders:
        chosen = set()
        for k in order:
            if not (geometry.class_graph[k] & chosen):
                chosen.add(k)
        yield frozenset(chosen)
    for sample in range(256):
        order = list(geometry.classes)
        rng.shuffle(order)
        keep = (0.65, 0.8, 1.0, 1.0)[sample % 4]
        chosen = set()
        for k in order:
            if not (geometry.class_graph[k] & chosen) and rng.random() <= keep:
                chosen.add(k)
        yield frozenset(chosen)


def mutate(geometry, chosen, rng):
    candidate = set(chosen)
    vertex = rng.choice(geometry.classes)
    if vertex in candidate:
        candidate.remove(vertex)
    else:
        candidate.difference_update(geometry.class_graph[vertex])
        candidate.add(vertex)
    order = list(geometry.classes)
    rng.shuffle(order)
    for k in order:
        if not (geometry.class_graph[k] & candidate) and rng.random() < 0.4:
            candidate.add(k)
    return frozenset(candidate)


def search(geometry, beta, rng):
    params = parameters(beta)
    evaluated = {}

    def evaluate(chosen):
        if chosen in evaluated:
            return
        survivors, counts, rows = geometry.rows(chosen)
        best, _ = optimize(rows, counts, params, 60)
        evaluated[chosen] = best

    for chosen in candidate_sets(geometry, rng):
        evaluate(chosen)
    first = sorted(evaluated, key=evaluated.get)[:4]
    for chosen in first:
        for _ in range(36):
            proposal = mutate(geometry, chosen, rng)
            evaluate(proposal)
            if evaluated[proposal] < evaluated[chosen]:
                chosen = proposal
    ordered = sorted(evaluated, key=evaluated.get)
    return len(evaluated), ordered[:12]


def run_pattern(name, fixed, search_beta, targets):
    geometry = Geometry(4, fixed)
    validation = Geometry(6, fixed)
    assert geometry.class_graph == validation.class_graph
    first = next(k for k in geometry.classes if geometry.class_graph[k])
    adjacent = next(iter(geometry.class_graph[first]))
    assert not geometry.independent({first, adjacent})
    assert not geometry.check_actual_plaquettes({first, adjacent})
    count, candidates = search(geometry, F(search_beta), random.Random(20261219))
    print(name, "candidate sets", count, "retained", len(candidates), flush=True)
    empty_survivors, empty_counts, empty_rows = geometry.rows(frozenset())
    for endpoint in targets:
        beta = F(endpoint)
        params = parameters(beta)
        empty_float, empty_weights = optimize(empty_rows, empty_counts, params, 100)
        empty_exact = max(exact_rows(empty_rows, empty_counts, params, empty_weights))
        best = None
        for chosen in candidates + [frozenset()]:
            survivors, counts, rows = geometry.rows(chosen)
            approximate, weights = optimize(rows, counts, params, 100)
            certified_rows = exact_rows(rows, counts, params, weights)
            exact = max(certified_rows)
            if best is None or exact < best[0]:
                best = exact, chosen, survivors, counts, rows, weights, approximate
        exact, chosen, survivors, counts, rows, weights, approximate = best
        assert geometry.check_actual_plaquettes(chosen)
        assert validation.check_actual_plaquettes(chosen)
        survivors6, counts6, rows6 = validation.rows(chosen)
        assert survivors == survivors6 and counts == counts6
        check4 = exact_rows(rows, counts, params, weights)
        check6 = exact_rows(rows6, counts6, params, weights)
        assert check4 == check6
        worst = max(range(len(check4)), key=check4.__getitem__)
        print(
            name, endpoint, "empty upper", f"{float(empty_exact):.15f}",
            "selected size", len(chosen), "float proposal", f"{approximate:.15f}",
            "exact upper", exact, "decimal", f"{float(exact):.15f}",
            "worst", label(survivors[worst]), "passes", exact < 1,
            flush=True,
        )
        print(" eliminated", " ".join(label(e) for e in sorted(chosen)), flush=True)
        print(" weights", ",".join(f"{label(e)}={w}" for e, w in zip(survivors, weights)),
              flush=True)


def main():
    for config in CONFIGS:
        run_pattern(*config)


if __name__ == "__main__":
    main()
