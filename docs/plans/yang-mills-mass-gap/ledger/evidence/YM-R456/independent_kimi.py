#!/usr/bin/env python3
"""Exact evaluator of formula (2), using only the Python standard library.

The full plane is never given a proper-subset inverse factor.  In particular,
the empty Wilson state supplies the one-part ordered-partition contribution.
All internal dynamic programming uses integers; Fraction is used only for
final reduction and independent small-fixture arithmetic.
"""

import math
import sys
from fractions import Fraction
from itertools import permutations


RS = (Fraction(1, 8), Fraction(1, 2), Fraction(3, 4))
CASES = ("r18", "r12", "r34")


def lcm(a, b):
    return a // math.gcd(a, b) * b


def counted_boundary(mask, edge_faces):
    """Count every indexed bond having exactly one selected incident face."""
    ans = 0
    for f, g in edge_faces:
        if ((mask >> f) & 1) != ((mask >> g) & 1):
            ans += 1
    return ans


def make_geometry(L):
    """Periodic L by L cellulation, with 2*L*L distinct indexed bonds."""
    assert L >= 2
    A = L * L

    def h(x, y):
        return x + L * y

    def v(x, y):
        return A + x + L * y

    face_edges = []
    edge_faces = [[] for _ in range(2 * A)]

    for y in range(L):
        for x in range(L):
            f = x + L * y
            edges = (
                h(x, y),
                v((x + 1) % L, y),
                h(x, (y + 1) % L),
                v(x, y),
            )
            # This remains true at L=2: opposite sides are not identified.
            assert len(set(edges)) == 4
            face_edges.append(edges)
            for e in edges:
                edge_faces[e].append(f)

    edge_faces = [tuple(x) for x in edge_faces]
    for incident in edge_faces:
        assert len(incident) == 2
        assert incident[0] != incident[1]

    if L == 2:
        # Explicitly verify that parallel indexed bonds were not collapsed.
        def endpoints(e):
            if e < A:
                x, y = e % L, e // L
                return (x, y), ((x + 1) % L, y)
            e -= A
            x, y = e % L, e // L
            return (x, y), (x, (y + 1) % L)

        by_vertex_pair = {}
        for e in range(2 * A):
            key = tuple(sorted(endpoints(e)))
            by_vertex_pair.setdefault(key, []).append(e)
        assert any(len(es) > 1 for es in by_vertex_pair.values())

        # Plaquettes 0 and 1 share two distinct periodic bonds.  Their
        # annular union consequently has boundary four, not two or zero.
        shared = sum(set(inc) == {0, 1} for inc in edge_faces)
        assert shared == 2
        assert counted_boundary(0b0011, edge_faces) == 4

    face_bits = [sum(1 << e for e in edges) for edges in face_edges]
    size = 1 << A

    ranks = [0] * size
    by_rank = [[] for _ in range(A + 1)]
    for mask in range(size):
        if mask:
            ranks[mask] = ranks[mask >> 1] + (mask & 1)
        by_rank[ranks[mask]].append(mask)

    bounds = [0] * size
    for mask in range(size):
        # First method: direct xor of selected face-incidence vectors.
        incidence = 0
        rest = mask
        while rest:
            bit = rest & -rest
            f = bit.bit_length() - 1
            incidence ^= face_bits[f]
            rest ^= bit
        by_xor = bin(incidence).count("1")

        # Second method: independent bond-by-bond incidence count.
        by_count = counted_boundary(mask, edge_faces)
        assert by_xor == by_count

        n = ranks[mask]
        assert by_count % 2 == 0
        assert by_count <= 4 * min(n, A - n)
        if 0 < n < A:
            assert by_count > 0
        bounds[mask] = by_count

    return A, bounds, by_rank, edge_faces


def rank_weights(masks, bounds, denominators, numerators):
    """Write every weight at one rank as integer/common_denominator."""
    bs = sorted({bounds[m] for m in masks})
    common = 1
    for b in bs:
        common = lcm(common, denominators[b])
    multipliers = {
        b: numerators[b] * (common // denominators[b]) for b in bs
    }
    return common, multipliers


def rotor_dp(A, bounds, by_rank):
    """Singleton-addition DP with inverse factors only through rank A-1."""
    size = 1 << A
    full = size - 1
    positive_bs = {b for b in bounds if b}

    # kappa_H=3/2 and b is even, hence 1/(kappa_H*b) = 1/(3*(b/2)).
    denominators = {b: 3 * (b // 2) for b in positive_bs}
    numerators = {b: 1 for b in positive_bs}

    # P_n=product_{i<=n} W_i.  At rank n, states[S]=P_n*dp[S].
    states = [0] * size
    states[0] = 1
    scale = 1

    for n in range(1, A):
        common, mult = rank_weights(
            by_rank[n], bounds, denominators, numerators
        )
        for mask in by_rank[n]:
            total = 0
            rest = mask
            while rest:
                bit = rest & -rest
                total += states[mask ^ bit]
                rest ^= bit
            states[mask] = mult[bounds[mask]] * total
        scale *= common

    # No inverse factor associated with the full plane.
    total = 0
    rest = full
    while rest:
        bit = rest & -rest
        total += states[full ^ bit]
        rest ^= bit

    return Fraction(total, (1 << (2 * A)) * scale)


def subset_zeta(values, A):
    """In-place values[S] <- sum_{T subset S} values[T]."""
    size = len(values)
    bit = 1
    while bit < size:
        span = bit << 1
        for start in range(0, size, span):
            for i in range(start + bit, start + span):
                values[i] += values[i - bit]
        bit = span


def wilson_dp(A, bounds, by_rank, r):
    """Rank-wise O(A^2 2^A) strict-subset recurrence in scaled integers."""
    size = 1 << A
    full = size - 1
    p, q = r.numerator, r.denominator
    positive_bs = {b for b in bounds if b}

    numerators = {b: p ** b for b in positive_bs}
    denominators = {b: q ** b - p ** b for b in positive_bs}

    # D[T]=P_|T|*dp[T], P_j=product_{i<=j}W_i.  Immediately before the
    # rank-n transform, a rank-j entry stores D[T]*P_(n-1)/P_j.  Thus the
    # transformed value at a rank-n mask is P_(n-1) times its strict-subset
    # sum.  Multiplying by the integer numerator of W_n*w produces D[S].
    states = [0] * size
    states[0] = 1
    scale = 1

    for n in range(1, A):
        common, mult = rank_weights(
            by_rank[n], bounds, denominators, numerators
        )

        work = states.copy()
        subset_zeta(work, A)

        # Advance all older entries from P_(n-1) scaling to P_n scaling.
        for j in range(n):
            for mask in by_rank[j]:
                states[mask] *= common

        # New rank-n entries already have P_n/P_n=1 as their base factor.
        for mask in by_rank[n]:
            states[mask] = mult[bounds[mask]] * work[mask]

        scale *= common

    # The full mask receives only the strict-subset sum: no r^b/(1-r^b)
    # factor and no other inverse is applied at the full plane.
    work = states.copy()
    subset_zeta(work, A)
    return Fraction(work[full], (1 << (2 * A)) * scale)


def rotor_fixture_l2(edge_faces):
    """Independent permutation enumeration, not the singleton-addition DP."""
    A = 4
    total = Fraction(0)
    for order in permutations(range(A)):
        mask = 0
        term = Fraction(1)
        for j in range(A - 1):
            mask |= 1 << order[j]
            b = counted_boundary(mask, edge_faces)
            term *= Fraction(2, 3 * b)
        total += term
    return total / (1 << (2 * A))


def wilson_fixture_l2(edge_faces, r):
    """Independent enumeration of all 75 ordered partitions of four faces."""
    A = 4
    full = (1 << A) - 1
    p, q = r.numerator, r.denominator
    total = Fraction(0)

    def visit(remaining, prefix, product):
        nonlocal total
        sub = remaining
        while sub:
            new_prefix = prefix | sub
            if sub == remaining:
                # The final group contributes no inverse factor.  At the
                # top level this also records the one-part contribution 1.
                total += product
            else:
                b = counted_boundary(new_prefix, edge_faces)
                pb = p ** b
                weight = Fraction(pb, q ** b - pb)
                visit(remaining ^ sub, new_prefix, product * weight)
            sub = (sub - 1) & remaining

    visit(full, 0, Fraction(1))
    return total / (1 << (2 * A))


def rotor_lower_bound(A):
    """The stated even-area lower bound, with 4*kappa_H=6."""
    assert A % 2 == 0
    a = A // 2
    return Fraction(
        math.factorial(A),
        (1 << (2 * A))
        * 6 ** (A - 1)
        * math.factorial(a)
        * math.factorial(a - 1),
    )


def main():
    if len(sys.argv) == 1:
        levels = (2, 3, 4)
    elif len(sys.argv) == 2 and sys.argv[1] == "--pilot":
        levels = (2,)
    else:
        raise SystemExit(2)

    rows = []

    for L in levels:
        A, bounds, by_rank, edge_faces = make_geometry(L)

        rotor = rotor_dp(A, bounds, by_rank)
        wilsons = [wilson_dp(A, bounds, by_rank, r) for r in RS]

        assert rotor > 0
        if A % 2 == 0:
            assert rotor >= rotor_lower_bound(A)

        base = Fraction(1, 1 << (2 * A))
        assert all(value > base for value in wilsons)
        assert wilsons[0] < wilsons[1] < wilsons[2]

        if L == 2:
            independent_rotor = rotor_fixture_l2(edge_faces)

            # Hand enumeration from the periodic geometry: four unordered
            # two-face prefixes have b=4 and two have b=8.  Each unordered
            # prefix occurs in four permutations, giving
            # 4^-4 * (16/216 + 8/432) = 5/13824.
            assert independent_rotor == Fraction(5, 13824)
            assert rotor == independent_rotor

            for r, value in zip(RS, wilsons):
                assert value == wilson_fixture_l2(edge_faces, r)

        rows.append(("rotor", L, rotor))
        for case, value in zip(CASES, wilsons):
            rows.append((case, L, value))

    for case, L, value in rows:
        print(f"CYL {case} {L} {value.numerator} {value.denominator}")


if __name__ == "__main__":
    main()
