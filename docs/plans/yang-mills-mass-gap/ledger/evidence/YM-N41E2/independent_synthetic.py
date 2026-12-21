"""Independent exact E2 synthetic scalar consumer (draft arithmetic core).

All ordinary products are Gaussian rational bilinear products, without
conjugation. Toy uses full double index enumeration; the large case uses
only its declared separable tensor factors and local scalar forms.
"""
from __future__ import annotations

import math
from fractions import Fraction

Q = Fraction
Gaussian = tuple[Fraction, Fraction]
ZERO: Gaussian = (Q(0), Q(0))
ONE: Gaussian = (Q(1), Q(0))
Vector = list[Gaussian]
Map = dict[tuple[int, int], Gaussian]


def z(real: int, imag: int = 0, denominator: int = 1) -> Gaussian:
    return Q(real, denominator), Q(imag, denominator)


def add(a: Gaussian, b: Gaussian) -> Gaussian:
    return a[0] + b[0], a[1] + b[1]


def multiply(a: Gaussian, b: Gaussian) -> Gaussian:
    return a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0]


def product(*factors: Gaussian) -> Gaussian:
    answer = ONE
    for factor in factors:
        answer = multiply(answer, factor)
    return answer


def total(values) -> Gaussian:
    answer = ZERO
    for value in values:
        answer = add(answer, value)
    return answer


def abs1(value: Gaussian) -> Fraction:
    return abs(value[0]) + abs(value[1])


def denominator_lcm(values) -> int:
    result = 1
    for real, imag in values:
        result = math.lcm(result, real.denominator, imag.denominator)
    return result


def l1(values) -> Fraction:
    return sum((abs1(value) for value in values), Q(0))


def direct_toy(H, PH, wy: Map, G: Map, w0: Map, my: Vector, mg: Vector):
    """Enumerate every ordinary and projected pair of full indices."""
    M = total(product(value, my[a], my[b], my[c], mg[d])
              for (a, b, c, d), value in H.items())
    Z = U = V = ZERO
    for (a, b, c, d), value in H.items():
        for (e, f, h, j), other in H.items():
            Z = add(Z, product(value, other, my[a], my[b], my[c],
                               my[e], my[f], my[h], G.get((d, j), ZERO)))
            U = add(U, product(value, other, wy.get((a, e), ZERO),
                               wy.get((b, f), ZERO), wy.get((c, h), ZERO),
                               mg[d], mg[j]))
            V = add(V, product(value, other, wy.get((a, e), ZERO),
                               wy.get((b, f), ZERO), wy.get((c, h), ZERO),
                               G.get((d, j), ZERO)))
    U0 = V0 = ZERO
    for (a, d), value in PH.items():
        for (e, j), other in PH.items():
            U0 = add(U0, product(value, other, w0.get((a, e), ZERO), mg[d], mg[j]))
            V0 = add(V0, product(value, other, w0.get((a, e), ZERO), G.get((d, j), ZERO)))
    return M, Z, U, V, U0, V0


def mean(vector: Vector, weights: Vector) -> Gaussian:
    return total(multiply(x, w) for x, w in zip(vector, weights, strict=True))


def bilinear(left: Vector, right: Vector, matrix: Map) -> Gaussian:
    return total(product(left[row], coefficient, right[col])
                 for (row, col), coefficient in matrix.items())


def separable_moments(H_terms, PH_terms, wy: Map, G: Map, w0: Map,
                      my: Vector, mg: Vector):
    """No full H/PH materialization or axis-application routine."""
    mean_y = [tuple(mean(vector, my) for vector in term[:3]) for term in H_terms]
    mean_g = [mean(term[3], mg) for term in H_terms]
    projected_mean_g = [mean(term[1], mg) for term in PH_terms]

    M = total(product(*y, g) for y, g in zip(mean_y, mean_g, strict=True))
    Z = U = V = ZERO
    for s, left in enumerate(H_terms):
        for t, right in enumerate(H_terms):
            y_bilinear = product(*(bilinear(left[axis], right[axis], wy)
                                   for axis in range(3)))
            g_bilinear = bilinear(left[3], right[3], G)
            Z = add(Z, product(*mean_y[s], *mean_y[t], g_bilinear))
            U = add(U, product(y_bilinear, mean_g[s], mean_g[t]))
            V = add(V, multiply(y_bilinear, g_bilinear))

    U0 = V0 = ZERO
    for s, left in enumerate(PH_terms):
        for t, right in enumerate(PH_terms):
            p_bilinear = bilinear(left[0], right[0], w0)
            g_bilinear = bilinear(left[1], right[1], G)
            U0 = add(U0, product(p_bilinear, projected_mean_g[s], projected_mean_g[t]))
            V0 = add(V0, multiply(p_bilinear, g_bilinear))
    return M, Z, U, V, U0, V0


def separable_denominator_bound(terms) -> int:
    """Any dense tensor denominator divides this a priori integer."""
    return math.lcm(*(math.prod(denominator_lcm(vector) for vector in term)
                      for term in terms))


def separable_l1_bound(terms) -> Fraction:
    return sum((math.prod(l1(vector) for vector in term) for term in terms), Q(0))


def column_norm(matrix: Map) -> Fraction:
    columns: dict[int, Fraction] = {}
    for (_, col), entry in matrix.items():
        columns[col] = columns.get(col, Q(0)) + abs1(entry)
    return max(columns.values(), default=Q(0))


def clearing_requirements(DH: int, DP: int, wy: Map, G: Map, w0: Map,
                          my: Vector, mg: Vector) -> tuple[int, ...]:
    Dy, Dg, D0 = [denominator_lcm(matrix.values()) for matrix in (wy, G, w0)]
    Dmy, Dmg = denominator_lcm(my), denominator_lcm(mg)
    return (DH*Dmy**3*Dmg,
            (DH*Dmy**3)**2*Dg,
            (DH*Dmg)**2*Dy**3,
            DH**2*Dy**3*Dg,
            (DP*Dmg)**2*D0,
            DP**2*D0*Dg)


def absolute_bounds(LH: Fraction, LP: Fraction, wy: Map, G: Map, w0: Map,
                    my: Vector, mg: Vector) -> tuple[Fraction, ...]:
    m = max(map(abs1, my), default=Q(0))
    g_m = max(map(abs1, mg), default=Q(0))
    cy, cg, cp = map(column_norm, (wy, G, w0))
    return (LH*m**3*g_m,
            (LH*m**3)**2*cg,
            (LH*g_m)**2*cy**3,
            LH**2*cy**3*cg,
            (LP*g_m)**2*cp,
            LP**2*cp*cg)


def primality_by_division(p: int) -> bool:
    if p < 2:
        return False
    if p % 2 == 0:
        return p == 2
    return all(p % divisor != 0 for divisor in range(3, math.isqrt(p) + 1, 2))


def rational_mod(value: Fraction, p: int) -> int:
    return (value.numerator * pow(value.denominator, -1, p)) % p


def signed_crt(residues, primes, bound: int) -> int:
    """Independent incremental CRT, unique signed reconstruction."""
    assert math.prod(primes) > 2*bound
    x, modulus = 0, 1
    for residue, prime in zip(residues, primes, strict=True):
        assert 0 <= residue < prime
        x += modulus*((residue-x)*pow(modulus, -1, prime) % prime)
        modulus *= prime
    if 2*x > modulus:
        x -= modulus
    assert abs(x) <= bound
    assert all(x % prime == residue for prime, residue in zip(primes, residues, strict=True))
    return x


PRIMES = (2147483647, 2147483629, 2147483587)
CLEARING = 3**8 * 5**7
BOUND = 10**25
MOMENTS = ("M", "Z", "U", "V", "U0", "V0")


def centered_remainder(x: int, modulus: int) -> int:
    return x % modulus - modulus//2


def square_map(seed: int, n: int, zero: bool = False, empty_middle: bool = False) -> Map:
    entries: Map = {}
    if zero:
        return entries
    for row in range(n):
        for col in range(max(0, row-1), min(n, row+2)):
            if empty_middle and (row == 142 or col == 142):
                continue
            a, b = min(row, col), max(row, col)
            value = z(centered_remainder(2*a+3*b+seed, 5),
                      centered_remainder(3*a+4*b+2*seed+1, 5), 5)
            if value != ZERO:
                entries[row, col] = value
    return entries


def mean_vector(seed: int, n: int) -> Vector:
    return [z(centered_remainder(3*j+seed, 5),
              centered_remainder(4*j+2*seed, 5), 5) for j in range(n)]


def toy_tensors(y: int, g: int, projected: int):
    H = {}
    PH = {}
    for a in range(y):
        for b in range(y):
            for c in range(y):
                for d in range(g):
                    u = ((a*y+b)*y+c)*g+d
                    H[a, b, c, d] = z(centered_remainder(5*u+1, 7),
                                      centered_remainder(3*u+4, 5), 3)
    for nu in range(projected):
        for d in range(g):
            v = nu*g+d
            PH[nu, d] = z(centered_remainder(4*v+3, 5),
                          centered_remainder(3*v+2, 5), 3)
    return H, PH


def cap2_terms(y: int, g: int, projected: int):
    H_terms, PH_terms = [], []
    for t in range(2):
        ordinary = []
        compact = []
        for axis, n in enumerate((y, y, y, g)):
            ordinary.append([
                z(centered_remainder(j*(2*axis+3)+t+2*axis+1, 5),
                  centered_remainder(j*(axis+2)+3*t+axis+1, 5), 3)
                for j in range(n)
            ])
        for axis, n in enumerate((projected, g)):
            compact.append([
                z(centered_remainder(j*(axis+4)+2*t+axis+2, 5),
                  centered_remainder(j*(2*axis+1)+t+3*axis+4, 5), 3)
                for j in range(n)
            ])
        H_terms.append(ordinary)
        PH_terms.append(compact)
    return H_terms, PH_terms


def validate_preflight(fixture: str, DH: int, DP: int,
                       LH: Fraction, LP: Fraction, wy: Map, G: Map, w0: Map,
                       my: Vector, mg: Vector) -> None:
    # The small integer bounds are the registered fixture-wide upper bounds.
    assert 3**4 % DH == 0 and 3**2 % DP == 0
    assert LH < 6_000_000 and LP < 250_000
    local_denominators = [denominator_lcm(matrix.values()) for matrix in (wy, G, w0)]
    local_denominators.extend(denominator_lcm(vector) for vector in (my, mg))
    assert all(5 % d == 0 for d in local_denominators)
    assert all(column_norm(matrix) <= Q(12, 5) for matrix in (wy, G, w0))
    assert max(map(abs1, my)) <= Q(4, 5)
    assert max(map(abs1, mg)) <= Q(4, 5)
    requirements = clearing_requirements(DH, DP, wy, G, w0, my, mg)
    assert all(CLEARING % requirement == 0 for requirement in requirements), requirements
    bounds = absolute_bounds(LH, LP, wy, G, w0, my, mg)
    tighter_bound = math.ceil(max(bounds)*CLEARING)
    assert tighter_bound < BOUND
    for p in PRIMES:
        assert math.gcd(p, CLEARING) == 1
        assert all(math.gcd(p, d) == 1 for d in (DH, DP, *local_denominators))
    print(f"PREFLIGHT {fixture}: DH_bound={DH} DP_bound={DP} "
          f"norm_bound_ceiling={tighter_bound} nnz={len(wy)},{len(G)},{len(w0)} PASS")


def exact_fixture(fixture: str):
    if fixture == "cap2":
        y, g, projected = 14, 285, 216
    else:
        y, g, projected = 2, 3, 2
    wy = square_map(1, y)
    G = square_map(2, g, zero=fixture=="toy-zero-G", empty_middle=fixture=="cap2")
    w0 = square_map(3, projected)
    my, mg = mean_vector(4, y), mean_vector(5, g)
    # The toy's first Wy row contains two distinct legal columns. The specified
    # duplicate/descending negative cases therefore really would be malformed.
    if fixture.startswith("toy"):
        assert (0, 0) in wy and (0, 1) in wy
    if fixture == "toy-zero-G":
        assert not G
    if fixture == "cap2":
        assert all(142 not in key for key in G)
        H_terms, PH_terms = cap2_terms(y, g, projected)
        validate_preflight(fixture, separable_denominator_bound(H_terms),
                           separable_denominator_bound(PH_terms), separable_l1_bound(H_terms),
                           separable_l1_bound(PH_terms), wy, G, w0, my, mg)
        result = separable_moments(H_terms, PH_terms, wy, G, w0, my, mg)
    else:
        H, PH = toy_tensors(y, g, projected)
        validate_preflight(fixture, denominator_lcm(H.values()), denominator_lcm(PH.values()),
                           l1(H.values()), l1(PH.values()), wy, G, w0, my, mg)
        result = direct_toy(H, PH, wy, G, w0, my, mg)
    return result


def invalid_expectations() -> list[tuple[str, int]]:
    """Expected host validation records, not actual calls into the CUDA ABI."""
    return [
        ("bad-prime", 2147483646),
        ("zero-y", PRIMES[0]),
        ("null-map", PRIMES[0]),
        ("short-cap", PRIMES[0]),
        ("bad-shape", PRIMES[0]),
        ("bad-offset", PRIMES[0]),
        ("bad-column", PRIMES[0]),
        ("duplicate-column", PRIMES[0]),
        ("descending-column", PRIMES[0]),
        ("bad-residue", PRIMES[0]),
    ]


def main():
    import argparse
    import csv
    from pathlib import Path

    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    assert len(set(PRIMES)) == len(PRIMES)
    assert math.prod(PRIMES) > 2*BOUND
    for p in PRIMES:
        assert primality_by_division(p) and math.gcd(p, CLEARING) == 1
        print(f"PRIME {p} PASS trial divisors through {math.isqrt(p)}")
    assert not primality_by_division(2147483646)
    assert CLEARING < 600_000_000
    assert (6_000_000**2)*(3**4)*CLEARING < BOUND
    print(f"CRT product={math.prod(PRIMES)} clearing={CLEARING} bound={BOUND} PASS")

    residue_count = crt_count = 0
    toy = None
    with args.output.open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("kind", "fixture", "p", "status", "index", "re", "im"))
        for fixture in ("toy", "toy-zero-G", "cap2"):
            scalars = exact_fixture(fixture)
            if fixture == "toy":
                toy = scalars
                assert any(imag for _, imag in toy)
            elif fixture == "toy-zero-G":
                assert toy is not None
                assert scalars == (toy[0], ZERO, toy[2], ZERO, toy[4], ZERO)

            # Compute the normalized rational residues without using CRT values.
            for p in PRIMES:
                for index, (real, imag) in zip(MOMENTS, scalars, strict=True):
                    writer.writerow(("residue", fixture, p, 0, index,
                                     rational_mod(real, p), rational_mod(imag, p)))
                    residue_count += 1
            # Independently recover the cleared exact signed integer using CRT.
            for index, (real, imag) in zip(MOMENTS, scalars, strict=True):
                signed = []
                for value in (real, imag):
                    cleared = value*CLEARING
                    assert cleared.denominator == 1 and abs(cleared) <= BOUND
                    residues = tuple((rational_mod(value, p)*CLEARING) % p for p in PRIMES)
                    lift = signed_crt(residues, PRIMES, BOUND)
                    assert lift == cleared.numerator
                    signed.append(lift)
                writer.writerow(("crt", fixture, 0, 0, index, *signed))
                print(f"EXACT {fixture} {index} = ({real},{imag})")
                crt_count += 1
        invalid = invalid_expectations()
        for fixture, prime in invalid:
            writer.writerow(("invalid", fixture, prime, 2, "-", "", ""))

    assert residue_count == 54 and crt_count == 18 and len(invalid) == 10
    print("RESULT 54 modular residues, 18 signed CRT records, 10 expected rejections")


if __name__ == "__main__":
    main()
