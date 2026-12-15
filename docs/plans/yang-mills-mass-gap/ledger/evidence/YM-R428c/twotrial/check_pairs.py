"""L4c. Independent pair reducer by Kimi K3.1 Pro via Pi."""
import sys
from math import isqrt

N = 33
NI = 27
NM = 6
TRI = 561
H = 10**45
H2 = H * H


def need(condition, message):
    if not condition:
        raise ValueError(message)


def matvec_symmetric(matrix, vector):
    """Direct matvec using only the upper triangle and reflection."""
    n = len(vector)
    result = [0] * n
    for p in range(n):
        vp = vector[p]
        value = matrix[p][p] * vp
        for q in range(p + 1, n):
            entry = matrix[p][q]
            value += entry * vector[q]
            result[q] += entry * vp
        result[p] += value
    return result


def compression_gram(matrix, vectors):
    products = [matvec_symmetric(matrix, v) for v in vectors]
    count = len(vectors)
    gram = [[0] * count for _ in range(count)]
    for p in range(count):
        for q in range(p, count):
            value = sum(vectors[p][t] * products[q][t] for t in range(N))
            gram[p][q] = value
            gram[q][p] = value
    return gram


def main():
    need(len(sys.argv) == 3, "expected two input files")
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)

    tables = [{} for _ in range(NI)]

    with open(sys.argv[1], "r", encoding="utf-8") as source:
        for line_number, line in enumerate(source, 1):
            fields = line.split()
            if not fields:
                continue
            need(len(fields) == 7, f"bad matrix record at line {line_number}")
            i = int(fields[0])
            k, l = fields[1], fields[2]
            need(0 <= i < NI, f"bad i at line {line_number}")
            need(
                len(k) == 6 and len(l) == 6 and k <= l,
                f"bad key at line {line_number}",
            )
            values = tuple(int(x) for x in fields[3:])
            L, U, X, Y = values
            need(L <= U and X <= Y, f"bad interval at line {line_number}")
            key = (k, l)
            need(key not in tables[i], f"duplicate matrix key at line {line_number}")
            tables[i][key] = values

    need(len(tables[0]) == TRI, "incomplete matrix records for i=0")
    labels = sorted({name for key in tables[0] for name in key})
    need(len(labels) == N, "matrix keys do not define 33 labels")

    expected = {
        (labels[p], labels[q])
        for p in range(N)
        for q in range(p, N)
    }
    need(len(expected) == TRI, "internal triangular dimension error")
    for i in range(NI):
        need(
            len(tables[i]) == TRI and set(tables[i]) == expected,
            f"incomplete or nonidentical keys for i={i}",
        )

    keys = sorted(expected)
    position = {name: p for p, name in enumerate(labels)}

    vectors = [[None] * NM for _ in range(NI)]
    with open(sys.argv[2], "r", encoding="utf-8") as source:
        for line_number, line in enumerate(source, 1):
            fields = line.split()
            if not fields:
                continue
            need(len(fields) == N + 2, f"bad vector record at line {line_number}")
            i = int(fields[0])
            m = int(fields[1])
            need(
                0 <= i < NI and 0 <= m < NM,
                f"bad vector index at line {line_number}",
            )
            need(vectors[i][m] is None, f"duplicate vector at line {line_number}")
            vectors[i][m] = [int(x) for x in fields[2:]]

    for i in range(NI):
        for m in range(NM):
            need(vectors[i][m] is not None, f"missing vector i={i} m={m}")

    matrices_a = []
    matrices_b = []

    for i in range(NI):
        lower = [[0] * N for _ in range(N)]
        upper = [[0] * N for _ in range(N)]
        xmat = [[0] * N for _ in range(N)]
        ymat = [[0] * N for _ in range(N)]

        for key in keys:
            p = position[key[0]]
            q = position[key[1]]
            for matrix, value in zip(
                (lower, upper, xmat, ymat), tables[i][key]
            ):
                matrix[p][q] = value
                matrix[q][p] = value

        for matrix in (lower, upper, xmat, ymat):
            for p in range(N):
                for q in range(p + 1, N):
                    need(
                        matrix[p][q] == matrix[q][p],
                        f"reflection failure for i={i}",
                    )

        amat = [
            [lower[p][q] + upper[p][q] for q in range(N)]
            for p in range(N)
        ]
        bmat = [
            [xmat[p][q] + ymat[p][q] for q in range(N)]
            for p in range(N)
        ]

        for p in range(N):
            # Full row sums, including the diagonal contribution.
            amat[p][p] -= sum(
                upper[p][q] - lower[p][q] for q in range(N)
            )
            bmat[p][p] += sum(
                ymat[p][q] - xmat[p][q] for q in range(N)
            )

        matrices_a.append(amat)
        matrices_b.append(bmat)

    output = []

    for i in range(NI):
        basis = vectors[i]
        bgram = compression_gram(matrices_b[i], basis)

        bpairs = []
        for m in range(NM):
            for n in range(m + 1, NM):
                b00 = bgram[m][m]
                b01 = bgram[m][n]
                b11 = bgram[n][n]
                need(
                    b00 > 0 and b11 > 0,
                    f"nonpositive b diagonal for i={i} m={m} n={n}",
                )
                d = b00 * b11 - b01 * b01
                need(d >= 0, f"negative b determinant for i={i} m={m} n={n}")
                bpairs.append((m, n, b00, b01, b11, d))

        js = (i,) if i == NI - 1 else (i, i + 1)
        for j in js:
            agram = compression_gram(matrices_a[j], basis)

            denominator = bgram[4][4]
            need(denominator > 0, f"nonpositive r denominator for i={i} j={j}")
            r = max(0, H * agram[4][4] // denominator)

            need(
                any(pair[-1] > 0 for pair in bpairs),
                f"no positive determinant pair for i={i} j={j}",
            )

            for m, n, b00, b01, b11, d in bpairs:
                a00 = agram[m][m]
                a01 = agram[m][n]
                a11 = agram[n][n]

                det_a = a00 * a11 - a01 * a01
                c = a00 * b11 + a11 * b00 - 2 * a01 * b01
                D = H2 * (c * c - 4 * d * det_a)
                need(D >= 0, f"negative discriminant for i={i} j={j} m={m} n={n}")

                if d > 0:
                    floor_root = isqrt(D)
                    ceil_root = (
                        floor_root
                        if floor_root * floor_root == D
                        else floor_root + 1
                    )
                    twice_d = 2 * d
                    u = max(0, (H * c + floor_root) // twice_d)
                    w = max(0, (H * c - ceil_root) // twice_d)
                    need(u >= w, f"u < w for i={i} j={j} m={m} n={n}")
                else:
                    u = 0
                    w = 0

                output.append(f"{i} {j} {m} {n} {d} {u} {w} {r}")

    sys.stdout.write("\n".join(output) + "\n")


if __name__ == "__main__":
    main()
