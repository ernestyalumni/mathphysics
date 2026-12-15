from fractions import Fraction
from itertools import permutations
import sys


def permutation_sign(p):
    inversions = sum(
        p[i] > p[j] for i in range(3) for j in range(i + 1, 3)
    )
    return -1 if inversions % 2 else 1


PERMUTATIONS = [(p, permutation_sign(p)) for p in permutations(range(3))]


# Sparse polynomials: exponent tuples -> signed integer coefficients.
def poly_add(p, q, multiplier=1):
    result = dict(p)
    for exponents, coefficient in q.items():
        value = result.get(exponents, 0) + multiplier * coefficient
        if value:
            result[exponents] = value
        else:
            result.pop(exponents, None)
    return result


def poly_multiply(p, q):
    if not p or not q:
        return {}
    result = {}
    for ep, cp in p.items():
        for eq, cq in q.items():
            exponents = tuple(a + b for a, b in zip(ep, eq))
            result[exponents] = result.get(exponents, 0) + cp * cq
    return {e: c for e, c in result.items() if c}


def poly_determinant(a):
    result = {}
    for permutation, sign in PERMUTATIONS:
        term = poly_multiply(
            poly_multiply(a[0][permutation[0]], a[1][permutation[1]]),
            a[2][permutation[2]],
        )
        result = poly_add(result, term, sign)
    return result


def laplacian(p):
    result = {}
    for exponents, coefficient in p.items():
        for variable, power in enumerate(exponents):
            if power >= 2:
                shifted = list(exponents)
                shifted[variable] -= 2
                shifted = tuple(shifted)
                result[shifted] = (
                    result.get(shifted, 0)
                    + coefficient * power * (power - 1)
                )
    return {e: c for e, c in result.items() if c}


def coordinate_monomial(dimension, variable):
    exponents = [0] * dimension
    exponents[variable] = 1
    return {tuple(exponents): 1}


# Group monomials by coordinate parity. Only equal parity groups can have
# nonzero centered Gaussian pair moments.
def prepare_polynomial(p):
    groups = {}
    for exponents, coefficient in p.items():
        parity = 0
        for i, power in enumerate(exponents):
            if power & 1:
                parity |= 1 << i
        groups.setdefault(parity, []).append((exponents, coefficient))
    return groups


# Return the exact Gaussian-moment profile of p*q. A key is the sorted
# multiset of nonzero even coordinate exponents; its value is an integer
# coefficient. No Wishart recurrence is used.
def product_profile(prepared_p, prepared_q):
    profile = {}
    for parity, p_terms in prepared_p.items():
        q_terms = prepared_q.get(parity)
        if not q_terms:
            continue
        for ep, cp in p_terms:
            for eq, cq in q_terms:
                key = []
                for a, b in zip(ep, eq):
                    power = a + b
                    if power:
                        key.append(power)
                key = tuple(sorted(key))
                profile[key] = profile.get(key, 0) + cp * cq
    return {key: value for key, value in profile.items() if value}


def merge_profile(destination, source, multiplier=1):
    for key, value in source.items():
        updated = destination.get(key, 0) + multiplier * value
        if updated:
            destination[key] = updated
        else:
            destination.pop(key, None)


def build_case_profiles(d, odd):
    coordinate_count = 3 * d
    zero_exponents = (0,) * coordinate_count

    # X has d rows and three columns; G = X^T X.
    x = [
        [coordinate_monomial(coordinate_count, 3 * row + column)
         for column in range(3)]
        for row in range(d)
    ]

    g = [[None] * 3 for _ in range(3)]
    for a in range(3):
        for b in range(a, 3):
            value = {}
            for row in range(d):
                value = poly_add(value, poly_multiply(x[row][a], x[row][b]))
            g[a][b] = value
            g[b][a] = value

    one = {zero_exponents: 1}
    trace = poly_add(poly_add(g[0][0], g[1][1]), g[2][2])
    basis = [
        one,
        g[0][0],
        g[1][1],
        g[2][2],
        g[0][1],
        g[0][2],
        g[1][2],
        poly_add(g[0][0], g[1][1], -1),
        poly_multiply(trace, trace),
        poly_determinant(g),
    ]

    if odd:
        # Direct Leibniz determinant of the coordinate matrix X.
        determinant_x = poly_determinant(x)
        q = [poly_multiply(determinant_x, p) for p in basis]
    else:
        q = basis

    minor01 = poly_add(
        poly_multiply(g[0][0], g[1][1]),
        poly_multiply(g[0][1], g[0][1]),
        -1,
    )
    minor02 = poly_add(
        poly_multiply(g[0][0], g[2][2]),
        poly_multiply(g[0][2], g[0][2]),
        -1,
    )
    minor12 = poly_add(
        poly_multiply(g[1][1], g[2][2]),
        poly_multiply(g[1][2], g[1][2]),
        -1,
    )
    potential = poly_add(poly_add(minor01, minor02), minor12)
    potential = {e: 2 * c for e, c in potential.items()}

    degrees = []
    for polynomial in q:
        polynomial_degrees = {sum(e) for e in polynomial}
        if len(polynomial_degrees) != 1:
            raise ArithmeticError("Nonhomogeneous coordinate polynomial")
        degrees.append(polynomial_degrees.pop())

    lap_q = [laplacian(polynomial) for polynomial in q]
    potential_q = [poly_multiply(potential, polynomial) for polynomial in q]

    prepared_q = [prepare_polynomial(polynomial) for polynomial in q]
    prepared_lap = [prepare_polynomial(polynomial) for polynomial in lap_q]
    prepared_potential_q = [
        prepare_polynomial(polynomial) for polynomial in potential_q
    ]

    profiles = {}
    for i in range(10):
        for j in range(i, 10):
            overlap = product_profile(prepared_q[i], prepared_q[j])

            if i == j:
                laplace_part = product_profile(
                    prepared_q[i], prepared_lap[i]
                )
                laplace_part = {
                    key: 2 * value for key, value in laplace_part.items()
                }
            else:
                laplace_part = {}
                merge_profile(
                    laplace_part,
                    product_profile(prepared_q[i], prepared_lap[j]),
                )
                merge_profile(
                    laplace_part,
                    product_profile(prepared_q[j], prepared_lap[i]),
                )

            potential_part = product_profile(
                prepared_potential_q[i], prepared_q[j]
            )
            profiles[i, j] = (overlap, laplace_part, potential_part)

    return coordinate_count, degrees, profiles


# E[x^(2m)] = (2m-1)!! * variance^m, variance = 1/(2 alpha).
# These normalized moments implement division by the plain Gaussian integral.
def scalar_gaussian_moments(alpha):
    maximum_degree = 22
    moments = [Fraction(0) for _ in range(maximum_degree + 1)]
    moments[0] = Fraction(1)
    variance = Fraction(1) / (2 * alpha)
    for power in range(2, maximum_degree + 1, 2):
        moments[power] = moments[power - 2] * (power - 1) * variance
    return moments


def evaluate_profile(profile, scalar_moments, moment_cache):
    result = Fraction(0)
    for key, coefficient in profile.items():
        moment = moment_cache.get(key)
        if moment is None:
            moment = Fraction(1)
            for power in key:
                moment *= scalar_moments[power]
            moment_cache[key] = moment
        result += coefficient * moment
    return result


def compute_matrices(case_profiles, alpha, scalar_moments, moment_cache):
    coordinate_count, degrees, profiles = case_profiles
    zero = Fraction(0)
    matrices = [
        [[zero for _ in range(10)] for _ in range(10)]
        for _ in range(3)
    ]

    for (i, j), (overlap_p, laplace_p, potential_p) in profiles.items():
        overlap = evaluate_profile(overlap_p, scalar_moments, moment_cache)
        laplace_part = evaluate_profile(
            laplace_p, scalar_moments, moment_cache
        )
        potential = evaluate_profile(
            potential_p, scalar_moments, moment_cache
        )

        # For homogeneous Q of degree k and psi=Q*exp(-alpha*r/2),
        # conjugating K=-Delta/2 and averaging the i,j forms gives
        # T = alpha*(n+k_i+k_j)*S/4
        #     - <Q_i Delta Q_j + Q_j Delta Q_i>/4.
        # The r term uses E[rM]=(n+deg M)*E[M]/(2 alpha), obtained
        # directly from even scalar Gaussian moments.
        kinetic = (
            alpha * (coordinate_count + degrees[i] + degrees[j]) * overlap
            - laplace_part
        ) / 4

        for matrix, value in zip(matrices, (overlap, kinetic, potential)):
            matrix[i][j] = value
            matrix[j][i] = value

    return matrices


def canonical_fraction(value):
    return "0" if value == 0 else str(value)


def main():
    alphas = [
        ("2", Fraction(2)),
        ("5/2", Fraction(5, 2)),
    ]
    cases = ("d3e", "d3o", "d5e")

    # Each case is constructed independently from its own coordinates.
    case_profiles = {
        "d3e": build_case_profiles(3, False),
        "d3o": build_case_profiles(3, True),
        "d5e": build_case_profiles(5, False),
    }

    results = {}
    for alpha_label, alpha in alphas:
        scalar_moments = scalar_gaussian_moments(alpha)
        moment_cache = {(): Fraction(1)}
        for case in cases:
            results[alpha_label, case] = compute_matrices(
                case_profiles[case], alpha, scalar_moments, moment_cache
            )

    # Check the dimension shift only after every independent case stream
    # has finished. It is never used to construct an odd entry.
    for alpha_label, alpha in alphas:
        shift = Fraction(3) / (4 * alpha ** 3)
        for i in range(10):
            for j in range(i, 10):
                for form in range(3):
                    odd_value = results[alpha_label, "d3o"][form][i][j]
                    even_value = results[alpha_label, "d5e"][form][i][j]
                    if odd_value != shift * even_value:
                        raise ArithmeticError(
                            "Determinant dimension-shift verification failed"
                        )

    # Scalar/traceless even off-diagonal forms must vanish exactly.
    for alpha_label, _ in alphas:
        for case in ("d3e", "d5e"):
            for form in range(3):
                if results[alpha_label, case][form][0][7] != 0:
                    raise ArithmeticError(
                        "Scalar-to-traceless off-diagonal is nonzero"
                    )

    lines = []
    for alpha_label, _ in alphas:
        for case in cases:
            matrices = results[alpha_label, case]
            for i in range(10):
                for j in range(i, 10):
                    lines.append(
                        "GRAM {} {} {} {} {} {} {}".format(
                            alpha_label,
                            case,
                            i,
                            j,
                            canonical_fraction(matrices[0][i][j]),
                            canonical_fraction(matrices[1][i][j]),
                            canonical_fraction(matrices[2][i][j]),
                        )
                    )

    if len(lines) != 330:
        raise ArithmeticError("Incorrect output row count")
    sys.stdout.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
