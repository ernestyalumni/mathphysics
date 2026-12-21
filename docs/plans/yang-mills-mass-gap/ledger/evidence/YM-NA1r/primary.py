"""Direct exact finite-state sums for the registered fork estimator controls."""

import json
from fractions import Fraction as F


def power(kernel, time):
    size = len(kernel)
    result = [[F(i == j) for j in range(size)] for i in range(size)]
    for _ in range(time):
        result = [
            [sum(result[i][k] * kernel[k][j] for k in range(size))
             for j in range(size)]
            for i in range(size)
        ]
    return result


def row(identifier, pi, kernel, values, time):
    """Expand the joint marginal for each estimator, with no spectral formula."""
    count = len(pi)
    step = power(kernel, time)
    assert all(sum(entry) == 1 for entry in step)
    assert [sum(pi[i] * step[i][j] for i in range(count))
            for j in range(count)] == pi
    mean = sum(p * x for p, x in zip(pi, values))
    variance = sum(p * (x - mean)**2 for p, x in zip(pi, values))
    old = sum(pi[i] * step[i][j] * (values[i] - values[j])**2 / 2
              for i in range(count) for j in range(count))
    lower = F(0)
    upper = F(0)
    for i in range(count):
        for j in range(count):
            for k in range(count):
                lower += (pi[i] * step[i][j] * step[i][k]
                          * (values[j] - values[k])**2 / 2)
                upper += (pi[i] * step[0][j] * step[0][k]
                          * (values[i] - values[j]) * (values[i] - values[k]))
    conditional_means = [sum(p * v for p, v in zip(entry, values))
                         for entry in step]
    assert upper == variance + (mean - conditional_means[0])**2
    assert lower == variance - sum(
        p * (x - mean)**2 for p, x in zip(pi, conditional_means)
    )
    assert lower <= variance <= upper
    return dict(id=identifier, V=variance, D=old, L=lower, U=upper)


def slow_rows():
    states = [(a, c) for a in (0, 1) for c in (0, 1)]
    pi = [F(1, 4)] * 4
    lam = F(999, 1000)
    kernel = [
        [F(1, 2) * (lam * (c == target_c) + (1 - lam) / 2)
         for _, target_c in states]
        for _, c in states
    ]
    values = [F(a + c, 2) for a, c in states]
    rows = []
    for t in (1, 10, 20, 50):
        result = row(f"slow-{t}", pi, kernel, values, t)
        assert result["V"] == F(1, 8)
        assert result["D"] == (2 - lam**t) / 16
        assert result["L"] == (2 - lam**(2*t)) / 16
        assert result["U"] == (2 + lam**(2*t)) / 16
        rows.append(result)
    d10, d20 = rows[1]["D"], rows[2]["D"]
    assert d20 / rows[2]["V"] <= F(51, 100)
    assert (d20 - d10) / d20 <= F(1, 100)
    return rows


def cycle_rows():
    rows = []
    for eps in (F(1, 10), F(1, 2), F(9, 10)):
        kernel = [[(1 - eps) * (j == (i + 1) % 3) + eps / 3
                   for j in range(3)] for i in range(3)]
        result = row(f"cycle-{eps}", [F(1, 3)] * 3, kernel, [1, 0, 0], 1)
        assert result["V"] == F(2, 9)
        assert result["D"] == (3 - eps) / 9
        assert result["L"] == F(2, 9) * (1 - (1 - eps)**2)
        assert result["U"] == F(2, 9) + (1 - eps)**2 / 9
        assert result["D"] > result["V"]
        rows.append(result)
    return rows


def pin_rows():
    rows = []
    weights = (F(1, 4), F(3, 4))
    lam = F(2, 3)
    for t in (1, 3):
        conditional = []
        for b, p in enumerate(weights):
            pi = [1 - p, p]
            kernel = [[lam * (i == j) + (1 - lam) * pi[j]
                       for j in range(2)] for i in range(2)]
            result = row(f"pin-{b}-{t}", pi, kernel, [0, 1], t)
            assert result["V"] == F(3, 16)
            assert result["D"] == (1 - lam**t) * result["V"]
            assert result["L"] == (1 - lam**(2*t)) * result["V"]
            assert result["U"] == result["V"] + (lam**t * p)**2
            conditional.append(result)
        average = {key: sum(w * r[key] for w, r in zip(weights, conditional))
                   for key in ("V", "D", "L", "U")}
        average["id"] = f"pin-average-{t}"
        assert average["U"] == F(3, 16) + lam**(2*t) * F(7, 16)
        rows.extend(conditional)
        rows.append(average)
    return rows


def mutation_rows():
    antithetic = sum(F(1, 2) * (F(1, 2) - g) * (F(1, 2) - (1-g))
                     for g in (0, 1))
    shared = sum(F(1, 2) * (x-x)**2 for x in (0, 1))
    noninvariant = sum(F(1, 4) * F((j-k)**2, 2)
                       for j in (0, 1) for k in (0, 1))
    assert antithetic < 0
    assert shared < F(1, 4)
    assert noninvariant > F(9, 100)
    return [
        dict(id="mutation-antithetic", V=F(0), D=None, L=None, U=antithetic),
        dict(id="mutation-shared", V=F(1, 4), D=None, L=None, U=shared),
        dict(id="mutation-noninvariant", V=F(9, 100), D=None, L=noninvariant, U=None),
    ]


if __name__ == "__main__":
    rows = slow_rows() + cycle_rows() + pin_rows() + mutation_rows()
    rows.sort(key=lambda row: row["id"])
    print(json.dumps(rows, indent=2, sort_keys=True, default=str))
