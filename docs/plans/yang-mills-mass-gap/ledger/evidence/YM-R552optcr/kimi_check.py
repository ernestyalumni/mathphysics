import json
from fractions import Fraction
from itertools import combinations_with_replacement, product

ZERO = Fraction(0)
ONE = Fraction(1)
D0 = Fraction(381, 500)


def qstr(value):
    return str(value)


def character(e, subset):
    value = 1
    for i in subset:
        value *= e[i]
    return value


def check_case(R, M):
    r = R - 1
    issues = []

    def require(condition, message):
        if not condition:
            issues.append(message)

    delta = Fraction(5, R * R + 1)

    # p[z] is nonzero exactly for 1 <= z <= r.
    p = [ZERO] * (r + 1)
    for z in range(1, r + 1):
        p[z] = Fraction(z * (R - z))

    sum_p = sum(p, ZERO)
    sum_p2 = sum((x * x for x in p), ZERO)

    # a[j] = a_|j|; a[j] = 0 for j >= r.
    a = [ONE]
    for j in range(1, r):
        numerator = sum(
            (p[z] * p[z + j] for z in range(1, r - j + 1)), ZERO
        )
        a.append(numerator / sum_p2)

    c = a[1]
    require(c == ONE - delta, f"c mismatch: {qstr(c)} != {qstr(ONE - delta)}")

    B = M * delta
    Bs = [B] + [
        (ONE - c**s) / (D0**s)
        for s in range(1, 5)
    ]

    # T[n] = T_n(d0), for all indices needed by the finite checks.
    T = [ONE, D0]
    for _ in range(2, r):
        T.append(2 * D0 * T[-1] - T[-2])

    subsets = [
        tuple(i for i in range(4) if mask & (1 << i))
        for mask in range(16)
    ]

    masses = {}
    for e in product((-1, 1), repeat=4):
        mass = sum(
            (Bs[len(S)] * character(e, S) for S in subsets), ZERO
        ) / 16
        masses[e] = mass

    min_mass = min(masses.values())
    for e, mass in masses.items():
        require(mass >= ZERO, f"negative mass at {e}: {qstr(mass)}")

    mass_sum = sum(masses.values(), ZERO)
    require(mass_sum == B, f"mass sum mismatch: {qstr(mass_sum)} != {qstr(B)}")

    for S in subsets:
        moment = sum(
            (masses[e] * character(e, S) for e in masses), ZERO
        )
        expected = Bs[len(S)]
        require(
            moment == expected,
            f"Walsh moment {S} mismatch: {qstr(moment)} != {qstr(expected)}",
        )

    def coefficients(d):
        s = sum(abs(x) % 2 for x in d)
        b = Bs[s]
        C = ONE
        for x in d:
            j = abs(x)
            b *= T[j]
            C *= a[j]
        return b, C

    # Adjacent means nonzero d in {-1,0,1}^4 (the infinity-norm neighborhood).
    for d in product((-1, 0, 1), repeat=4):
        if not any(d):
            continue
        b, C = coefficients(d)
        require(
            b == ONE - C,
            f"adjacent failure at {d}: b={qstr(b)}, 1-C={qstr(ONE - C)}",
        )

    # Signs and coordinate permutations leave both b_d and C_d unchanged.
    # These sorted absolute tuples represent every non-adjacent in-support offset.
    min_far_slack = None
    far_count = 0
    for d in combinations_with_replacement(range(r), 4):
        if d[-1] < 2:
            continue
        far_count += 1
        b, C = coefficients(d)
        slack = ONE - C - b
        if min_far_slack is None or slack < min_far_slack:
            min_far_slack = slack
        require(
            slack >= ZERO,
            f"far failure at {d}: slack={qstr(slack)}",
        )

    # Outside the support, some |d_i| >= r, hence C_d = 0. Nonnegative masses
    # summing to B imply |B_s| <= B for every Walsh moment. Also, since
    # 0 < d0 < 1, the standard Chebyshev bound |T_n(d0)| <= 1 holds for every n
    # (T_n(cos(theta)) = cos(n*theta)). Thus |b_d| <= |B_s| <= B < 1.
    require(ZERO < D0 < ONE, "d0 is not strictly between 0 and 1")
    require(B >= ZERO, f"B is negative: {qstr(B)}")
    for s, bs in enumerate(Bs):
        require(abs(bs) <= B, f"|B_{s}| exceeds B: {qstr(bs)}")
    require(B < ONE, f"B is not below 1: {qstr(B)}")
    for n, tn in enumerate(T):
        require(abs(tn) <= ONE, f"finite Chebyshev bound failed at n={n}")

    kappa_base = sum_p**2 / (r * sum_p2)
    kappa = kappa_base**4
    formula_base = Fraction(5, 6) * R * (R + 1) / (R * R + 1)
    kappa_formula = formula_base**4
    require(
        kappa == kappa_formula,
        f"kappa mismatch: {qstr(kappa)} != {qstr(kappa_formula)}",
    )

    threshold = B / kappa
    require(threshold < ONE, f"threshold is not below 1: {qstr(threshold)}")
    if R == 14:
        require(
            threshold < Fraction(901, 1000),
            f"R=14 threshold is not below 901/1000: {qstr(threshold)}",
        )

    return {
        "R": R,
        "threshold": qstr(threshold),
        "min_mass": qstr(min_mass),
        "min_far_slack": qstr(min_far_slack),
        "far_count": far_count,
        "valid": not issues,
        "issues": issues,
    }


def main():
    cases = [
        (14, Fraction(221, 10)),
        (15, Fraction(223, 10)),
        (16, Fraction(112, 5)),
    ]
    report = [check_case(R, M) for R, M in cases]
    report.sort(key=lambda row: row["R"])
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
