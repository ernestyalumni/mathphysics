from fractions import Fraction
from math import factorial

N = 10
D = 420 ** 4
FACT = [factorial(n) for n in range(N + 1)]


def make_walk_polynomials():
    # counts[n][j] = m(n, j), computed through n = N + 1 for derivatives.
    counts = [[0] * (N + 2) for _ in range(N + 2)]
    counts[0][0] = 1
    for n in range(1, N + 2):
        for j in range(n + 1):
            total = counts[n - 1][j - 1] if j else 0
            if j + 1 < N + 2:
                total += counts[n - 1][j + 1]
            counts[n][j] = total

    polys = []
    derivatives = []
    for j in range(N + 2):
        polys.append([
            Fraction(counts[n][j], FACT[n])
            for n in range(N + 1)
        ])
        # The x^n coefficient of c_j'(x) is m(n+1,j)/n!.
        derivatives.append([
            Fraction(counts[n + 1][j], FACT[n])
            for n in range(N + 1)
        ])
    return polys, derivatives


C, DC = make_walk_polynomials()


def multiply(p, q):
    result = [Fraction(0)] * (N + 1)
    for i, left in enumerate(p):
        if not left:
            continue
        for j, right in enumerate(q):
            degree = i + j
            if degree > N:
                break
            if right:
                result[degree] += left * right
    return result


def power(p, exponent):
    result = [Fraction(1)] + [Fraction(0)] * N
    for _ in range(exponent):
        result = multiply(result, p)
    return result


def combined_product(d, j, k, which):
    outside = 6 - d
    if which == 0:  # No derivative.
        return multiply(power(C[j], d), power(C[k], outside))
    if which == 1:  # Differentiate one c_j factor.
        left = multiply(power(C[j], d - 1), DC[j])
        return multiply(left, power(C[k], outside))
    # Differentiate one c_k factor.
    right = multiply(power(C[k], outside - 1), DC[k])
    return multiply(power(C[j], d), right)


def empty_subset_series():
    result = [
        [Fraction(0)] * (N + 1),
        [Fraction(0)] * (N + 1),
    ]
    for j in range(N + 2):
        if 6 * j > N + 1:
            break
        weight = Fraction(1, (j + 1) ** 4)
        products = (
            power(C[j], 6),
            multiply(power(C[j], 5), DC[j]),
        )
        for which in (0, 1):
            for n in range(N + 1):
                result[which][n] += weight * products[which][n]
    return result


def nonempty_series(d):
    # Indices: 0 = no derivative, 1 = derivative in A, 2 = outside A.
    result = [[Fraction(0)] * (N + 1) for _ in range(3)]
    for j in range(N + 2):
        for k in (j - 1, j + 1):
            if k < 0 or k >= N + 2:
                continue
            # A derivative can lower the minimum degree by at most one.
            if d * j + (6 - d) * k > N + 1:
                continue
            denominator = (j + 1) ** (d - 1) * (k + 1) ** (5 - d)
            weight = Fraction(1, denominator)
            for which in range(3):
                product = combined_product(d, j, k, which)
                for n in range(N + 1):
                    result[which][n] += weight * product[n]
    return result


def make_subsets():
    groups = ((0, 1), (2, 3), (4, 5))
    subsets = [()]
    subsets.extend((f,) for f in range(6))

    pairs = []
    for g in range(3):
        for h in range(g + 1, 3):
            for f in groups[g]:
                for e in groups[h]:
                    pairs.append(tuple(sorted((f, e))))
    subsets.extend(sorted(pairs))

    triples = sorted(
        (0, f, e) for f in groups[1] for e in groups[2]
    )
    subsets.extend(triples)
    return subsets


def main():
    subsets = make_subsets()
    empty = empty_subset_series()
    # A corner disk has three faces. Include all nonempty sizes used below.
    general = {d: nonempty_series(d) for d in {len(a) for a in subsets if a}}
    scale = [FACT[n] * D ** n for n in range(N + 1)]

    for a, subset in enumerate(subsets):
        for b in range(7):
            if not subset:
                coefficients = empty[0 if b == 0 else 1]
            else:
                if b == 0:
                    which = 0
                elif b - 1 in subset:
                    which = 1
                else:
                    which = 2
                coefficients = general[len(subset)][which]

            for n in range(N + 1):
                value = coefficients[n] * scale[n]
                if value.denominator != 1:
                    raise ArithmeticError("non-integral result")
                print(f"{a} {b} {n} {value.numerator}")


if __name__ == "__main__":
    main()
