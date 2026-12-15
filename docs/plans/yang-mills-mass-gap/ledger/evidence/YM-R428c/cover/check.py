"""L4d. Independent interval decisions by Kimi K3.1 Pro via Pi."""
import sys

H = 10**30
W = 10**45
S = W // H


def check(condition):
    if not condition:
        raise ValueError("inconsistent input")


def ceil_div(a, b):
    return -((-a) // b)


def read_table(path, width):
    with open(path, "r", encoding="utf-8") as f:
        lines = f.read().splitlines()
    rows = []
    for line in lines:
        fields = line.split()
        check(len(fields) == width)
        rows.append([int(field) for field in fields])
    return rows


def main():
    check(len(sys.argv) == 4)
    rows1 = read_table(sys.argv[1], 20)
    rows2 = read_table(sys.argv[2], 12)
    rows3 = read_table(sys.argv[3], 9)

    keys1 = [
        (i, j)
        for i in range(27)
        for j in range(min(26, i + 1) + 1)
    ]
    keys2 = [
        (x, y)
        for x in range(27)
        for y in (x, x + 1)
        if y < 27
    ]
    keys3 = [(z, k) for z in range(6) for k in range(5)]

    check(len(rows1) == len(keys1))
    check(len(rows2) == len(keys2))
    check(len(rows3) == len(keys3))

    table1 = {}
    for key, row in zip(keys1, rows1):
        i, j = key
        check(row[:5] == [i, j, 16, 4, 1922])
        numerical, elementary, path, alternate = row[5:9]
        r0, r1, u0, u1 = row[9:13]
        check(numerical > 0 and elementary > 0 and path > 0)
        check(alternate >= path)
        check(u0 >= u1 >= 0)
        check(r0 >= r1 >= 0)
        check(u0 >= r0 and u1 >= r1)
        table1[key] = row

    table2 = {}
    valid2 = set(keys2)
    for row in rows2:
        key = (row[0], row[1])
        check(key in valid2 and key not in table2)
        check(row[2] > 0)
        check(row[5] >= row[8] > 0)
        table2[key] = row
    check(set(table2) == valid2)

    table3 = {}
    valid3 = set(keys3)
    for row in rows3:
        z, k = row[0], row[3]
        key = (z, k)
        check(key in valid3 and key not in table3)
        check(row[1] == 16 and row[2] == 4 and row[4] == 97862)
        check(row[8] == row[6] + row[7])
        table3[key] = row[8]
    check(set(table3) == valid3)

    p = {key: row[5] + row[7] for key, row in table1.items()}
    ranges = [(0, 11), (9, 16), (11, 26), (16, 26), (19, 26), (26, 26)]
    output = []

    for x, y in keys2:
        candidates = [(table1[(y, y)][6], -1)]
        for z, (left, right) in enumerate(ranges):
            if left <= x <= y <= right:
                for k in range(5):
                    candidates.append((table3[(z, k)], 5 * z + k))
        E, eid = min(candidates)

        row_xy = table1[(x, y)]
        row2 = table2[(x, y)]
        A = (row2[5], row2[8])
        D, L, J, B = [], [], [], []

        for t in range(2):
            d = max(0, S * (row_xy[9 + t] - p[(x, y)]))
            D.append(d)
            L.append(max(A[t], d))

            _, j_t = min(
                (table1[(y, j)][11 + t] + p[(y, j)], j)
                for j in range(x + 1)
            )
            J.append(j_t)
            B.append(S * (E + table1[(y, j_t)][11 + t] + p[(y, j_t)]))

        check(all(0 < L[t] <= B[t] for t in range(2)))
        check(L[0] >= L[1] and B[0] >= B[1])

        lo = H * L[1] // B[0]
        hi = min(H, ceil_div(H * B[1], L[0]))
        check(0 <= lo <= hi <= H)

        row_yx = table1[(y, x)]
        fixed = min(
            H,
            ceil_div(H * S * (E + row_yx[12] + p[(y, x)]), L[0]),
        )
        plain = H if D[0] == 0 else min(H, ceil_div(H * B[1], D[0]))
        check(hi <= fixed and hi <= plain)

        values = (
            x, y, E, eid,
            D[0], D[1], L[0], L[1],
            J[0], J[1], B[0], B[1],
            lo, hi, fixed, plain,
            H * D[1] // B[0],
        )
        output.append(" ".join(map(str, values)))

    check(len(output) == 53)
    sys.stdout.write("\n".join(output) + "\n")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        raise SystemExit(1)
