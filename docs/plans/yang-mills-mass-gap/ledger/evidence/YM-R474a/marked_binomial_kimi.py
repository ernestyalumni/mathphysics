import sys
from fractions import Fraction
from functools import lru_cache
from math import comb

PRIMES = (1000000007, 1000000009, 998244353, 1004535809)
M_VALUES = (2, 3, 4, 5)
Q_VALUES = ((1, 1, "1"), (1, 2, "1/2"), (3, 4, "3/4"))
DG_VALUES = ((1, 1), (2, 3))
N_VALUES = (1, 4, 8, 16)
MAX_N = max(N_VALUES)
HEADER = "MARK m q d g n i j residue1 residue2 residue3 residue4"


def popcount(x):
    return bin(x).count("1")


def is_prime(x):
    if x < 2:
        return False
    if x % 2 == 0:
        return x == 2
    f = 3
    while f * f <= x:
        if x % f == 0:
            return False
        f += 2
    return True


def check_schema():
    if PRIMES != (1000000007, 1000000009, 998244353, 1004535809):
        raise ValueError("prime order changed")
    if len(set(PRIMES)) != 4 or any(not is_prime(p) for p in PRIMES):
        raise ValueError("invalid modulus")
    if M_VALUES != (2, 3, 4, 5):
        raise ValueError("m order changed")
    if Q_VALUES != ((1, 1, "1"), (1, 2, "1/2"), (3, 4, "3/4")):
        raise ValueError("q order or representation changed")
    if DG_VALUES != ((1, 1), (2, 3)):
        raise ValueError("heat-placement order changed")
    if N_VALUES != (1, 4, 8, 16):
        raise ValueError("count order changed")
    if HEADER.split() != [
        "MARK", "m", "q", "d", "g", "n", "i", "j",
        "residue1", "residue2", "residue3", "residue4"
    ]:
        raise ValueError("output schema changed")


@lru_cache(maxsize=None)
def exact_matrices(m, qn, qd):
    """Exact dyadic S and W in integer mask order."""
    size = 1 << m
    q = Fraction(qn, qd)
    diagonal = (1 + q) / 2
    off_diagonal = (1 - q) / 2

    # V[s,t] depends only on the number of differing face bits.
    v_by_hamming = tuple(
        diagonal ** (m - h) * off_diagonal ** h
        for h in range(m + 1)
    )

    droot = []
    for s in range(size):
        selected = popcount(s)
        adjacent = sum(
            1 for k in range(m - 1) if ((s >> k) & 3) == 3
        )
        e = 4 * selected - 2 * adjacent
        if e < 0 or e % 2:
            raise ArithmeticError("invalid boundary-edge parity")
        droot.append(Fraction(1, 1 << (e // 2)))

    S = tuple(
        tuple(
            droot[s] * v_by_hamming[popcount(s ^ t)] * droot[t]
            for t in range(size)
        )
        for s in range(size)
    )
    W = tuple(
        tuple(
            (Fraction(1 if s == t else 0) + 2 * S[s][t]) / 4
            for t in range(size)
        )
        for s in range(size)
    )

    for s in range(size):
        for t in range(s):
            if S[s][t] != S[t][s] or W[s][t] != W[t][s]:
                raise ArithmeticError("exact transfer symmetry failure")
    return S, W


def to_modular_matrix(matrix, p):
    result = []
    for row in matrix:
        out_row = []
        for value in row:
            denominator = value.denominator
            if denominator & (denominator - 1):
                raise ArithmeticError("non-dyadic analytic denominator")
            if denominator % p == 0:
                raise ArithmeticError("noninvertible denominator")
            out_row.append(
                value.numerator * pow(denominator, p - 2, p) % p
            )
        result.append(tuple(out_row))
    return tuple(result)


@lru_cache(maxsize=None)
def field_matrices(m, qn, qd, p):
    S_exact, W_exact = exact_matrices(m, qn, qd)
    S = to_modular_matrix(S_exact, p)
    W = to_modular_matrix(W_exact, p)
    inv4 = pow(4, p - 2, p)
    size = 1 << m
    for s in range(size):
        for t in range(size):
            expected = (
                (1 if s == t else 0) + 2 * S[s][t]
            ) * inv4 % p
            if W[s][t] != expected:
                raise ArithmeticError("W construction failure")
    return S, W


def transpose(A):
    return tuple(tuple(column) for column in zip(*A))


def matmul(A, B, p):
    n = len(A)
    if (
        n == 0 or len(B) != n
        or any(len(row) != n for row in A)
        or any(len(row) != n for row in B)
    ):
        raise ArithmeticError("non-square or incompatible matrix product")

    result = []
    for row in A:
        acc = [0] * n
        for k, a in enumerate(row):
            if a:
                brow = B[k]
                for j, b in enumerate(brow):
                    if b:
                        acc[j] += a * b
        result.append(tuple(x % p for x in acc))
    return tuple(result)


def apply_insertion(C, m, p):
    """Return A*C for A=I+X_0+2X_{m-1}, without a dense product."""
    size = 1 << m
    high_bit = 1 << (m - 1)
    if len(C) != size:
        raise ArithmeticError("insertion dimension failure")
    return tuple(
        tuple(
            (C[s][j] + C[s ^ 1][j] + 2 * C[s ^ high_bit][j]) % p
            for j in range(size)
        )
        for s in range(size)
    )


@lru_cache(maxsize=None)
def s_powers(m, qn, qd, p):
    S, _ = field_matrices(m, qn, qd, p)
    S2 = matmul(S, S, p)
    S3 = matmul(S2, S, p)
    return S, S2, S3


@lru_cache(maxsize=None)
def marked_B(m, qn, qd, d, g, p):
    powers = s_powers(m, qn, qd, p)
    return matmul(
        powers[d - 1],
        apply_insertion(powers[g - 1], m, p),
        p,
    )


@lru_cache(maxsize=None)
def b_norm(m, qn, qd, d, g, p):
    B = marked_B(m, qn, qd, d, g, p)
    return sum(x * x for row in B for x in row) % p


def trace_with_transposed_right(E, FT, p):
    """Tr(E*F), supplied F transposed, using only O(size^2) work."""
    total = 0
    for erow, ftrow in zip(E, FT):
        total += sum(x * y for x, y in zip(erow, ftrow))
    return total % p


@lru_cache(maxsize=None)
def mixed_moments(m, qn, qd, d, g, p):
    """
    mu[a][b] = Tr(B^* W^b B W^a), for 0 <= a,b <= MAX_N.
    Only two matrix-power chains are formed; every reading is a trace product.
    """
    _, W = field_matrices(m, qn, qd, p)
    B = marked_B(m, qn, qd, d, g, p)

    right = [B]                    # right[a] = B W^a
    if d == g:
        left = right               # B is symmetric, so B^*=B
        for _ in range(MAX_N):
            right.append(matmul(right[-1], W, p))
    else:
        left = [transpose(B)]      # left[b] = B^* W^b
        for _ in range(MAX_N):
            right.append(matmul(right[-1], W, p))
            left.append(matmul(left[-1], W, p))

    right_transposed = [transpose(F) for F in right]
    mu = [[0] * (MAX_N + 1) for _ in range(MAX_N + 1)]
    for a in range(MAX_N + 1):
        for b in range(MAX_N + 1):
            if d == g and b < a:
                mu[a][b] = mu[b][a]
            else:
                mu[a][b] = trace_with_transposed_right(
                    left[b], right_transposed[a], p
                )
    return tuple(tuple(row) for row in mu)


@lru_cache(maxsize=None)
def binomial_row(n, p):
    return tuple(comb(n, k) % p for k in range(n + 1))


def bernstein_weights(mu, n, p):
    """
    Apply G f[x]=f[x]-f[x+1] successively in both gap variables.
    levels[r][s] is G_a^r G_b^s mu, hence
      w[i][j] = C(n,i) C(n,j) levels[n-i][n-j][i][j].
    """
    levels = [[None] * (n + 1) for _ in range(n + 1)]
    levels[0][0] = [list(row[:n + 1]) for row in mu[:n + 1]]

    for r in range(n + 1):
        for s in range(n + 1):
            if r == 0 and s == 0:
                continue
            if r == 0:
                source = levels[0][s - 1]
                levels[0][s] = [
                    [
                        (row[b] - row[b + 1]) % p
                        for b in range(len(row) - 1)
                    ]
                    for row in source
                ]
            else:
                source = levels[r - 1][s]
                levels[r][s] = [
                    [
                        (source[a][b] - source[a + 1][b]) % p
                        for b in range(len(source[0]))
                    ]
                    for a in range(len(source) - 1)
                ]

    binomials = binomial_row(n, p)
    weights = []
    for i in range(n + 1):
        row = []
        for j in range(n + 1):
            value = levels[n - i][n - j][i][j]
            value = value * binomials[i] % p
            value = value * binomials[j] % p
            row.append(value)
        weights.append(tuple(row))
    return tuple(weights)


def diagonal_q1_control(m, d, g, n, p):
    """
    Separately frozen scalar control.  At q=1, S[s,s]=2^(-e(s)).
    This directly sums the original marked expression over the diagonal
    electric states and the three insertion entries, without moments or
    finite differences.
    """
    size = 1 << m
    inv2 = (p + 1) // 2
    inv4 = pow(4, p - 2, p)
    lam = []
    omega = []
    gap = []

    for s in range(size):
        selected = popcount(s)
        adjacent = sum(
            1 for k in range(m - 1) if ((s >> k) & 3) == 3
        )
        e = 4 * selected - 2 * adjacent
        value = pow(inv2, e, p)
        lam.append(value)
        w = (1 + 2 * value) * inv4 % p
        omega.append(w)
        gap.append((1 - w) % p)

    high_bit = 1 << (m - 1)
    pairs = []
    pair_trace = 0
    for s in range(size):
        for r, coefficient in (
            (s, 1), (s ^ 1, 1), (s ^ high_bit, 2)
        ):
            # B[s,r] = lam[s]^d * A[s,r] * lam[r]^g.
            b_squared = (
                pow(lam[s], 2 * d, p)
                * pow(lam[r], 2 * g, p)
                * coefficient * coefficient
            ) % p
            pairs.append((s, r, b_squared))
            pair_trace = (pair_trace + b_squared) % p

    # h[s][k] = omega[s]^k * (1-omega[s])^(n-k).
    h = [
        [
            pow(omega[s], k, p) * pow(gap[s], n - k, p) % p
            for k in range(n + 1)
        ]
        for s in range(size)
    ]

    result = [[0] * (n + 1) for _ in range(n + 1)]
    for s, r, b_squared in pairs:
        hs = h[s]
        hr = h[r]
        for i in range(n + 1):
            factor = b_squared * hr[i] % p
            out_row = result[i]
            for j in range(n + 1):
                out_row[j] = (out_row[j] + factor * hs[j]) % p

    binomials = binomial_row(n, p)
    for i in range(n + 1):
        for j in range(n + 1):
            result[i][j] = (
                result[i][j] * binomials[i] % p * binomials[j] % p
            )

    if sum(sum(row) for row in result) % p != pair_trace:
        raise ArithmeticError("q=1 control binomial-sum failure")
    return tuple(tuple(row) for row in result)


def checked_weights(m, qn, qd, d, g, n, p):
    mu = mixed_moments(m, qn, qd, d, g, p)
    weights = bernstein_weights(mu, n, p)
    tag = (m, qn, qd, d, g, n, p)

    total = sum(sum(row) for row in weights) % p
    if total != b_norm(m, qn, qd, d, g, p):
        raise ArithmeticError("full binomial-sum failure: %r" % (tag,))

    if d == g:
        for i in range(n + 1):
            for j in range(i + 1, n + 1):
                if weights[i][j] != weights[j][i]:
                    raise ArithmeticError("d=g symmetry failure: %r" % (tag,))
    if (qn, qd) == (1, 1):
        control = diagonal_q1_control(m, d, g, n, p)
        for i in range(n + 1):
            for j in range(n + 1):
                if weights[i][j] != control[i][j]:
                    raise ArithmeticError(
                        "q=1 scalar-control mismatch: %r i=%d j=%d"
                        % (tag, i, j)
                    )

    for row in weights:
        if any(not (0 <= value < p) for value in row):
            raise ArithmeticError("unnormalized residue: %r" % (tag,))
    return weights


def main():
    check_schema()
    lines = []

    # Fixture order is deliberately fixed: m, q, (d,g), n, i, j.
    for m in M_VALUES:
        for qn, qd, qtext in Q_VALUES:
            for d, g in DG_VALUES:
                for n in N_VALUES:
                    tables = [
                        checked_weights(m, qn, qd, d, g, n, p)
                        for p in PRIMES
                    ]
                    if d != g and not any(
                        table[i][j] != table[j][i]
                        for table in tables
                        for i in range(n + 1)
                        for j in range(i + 1, n + 1)
                    ):
                        fixture = (m, qtext, d, g, n)
                        raise ArithmeticError(
                            "predicted d!=g asymmetry absent: %r" % (fixture,)
                        )
                    for i in range(n + 1):
                        for j in range(n + 1):
                            residues = [
                                tables[k][i][j] for k in range(4)
                            ]
                            fields = (
                                "MARK", str(m), qtext, str(d), str(g),
                                str(n), str(i), str(j),
                                *(str(x) for x in residues),
                            )
                            if len(fields) != 12:
                                raise ValueError("row schema failure")
                            lines.append(" ".join(fields))

    expected_rows = (
        len(M_VALUES) * len(Q_VALUES) * len(DG_VALUES)
        * sum((n + 1) ** 2 for n in N_VALUES)
    )
    if len(lines) != expected_rows:
        raise ValueError("fixture row-count failure")
    if any(len(line.split()) != 12 for line in lines):
        raise ValueError("emitted row schema failure")

    # Emit only after every arithmetic and schema check has succeeded.
    sys.stdout.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
