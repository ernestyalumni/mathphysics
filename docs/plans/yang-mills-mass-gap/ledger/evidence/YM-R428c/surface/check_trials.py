"""L3b. Independent trial and ratio arithmetic by Kimi K3.1 Pro via Pi."""
import sys

H = 10**45
OLD_SCALE = 10**15


def r(x, y):
    if y == 0:
        return H
    numerator = H * x
    return min(H, -((-numerator) // y))


def main():
    assert len(sys.argv) == 6

    raw_matrices = {b: {} for b in range(10)}
    with open(sys.argv[1], "r", encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            parts = line.split()
            assert len(parts) == 7
            b = int(parts[0])
            k, l = parts[1], parts[2]
            L, U, X, Y = map(int, parts[3:])
            assert 0 <= b <= 9
            assert len(k) == 6 and len(l) == 6
            assert k.isdigit() and l.isdigit() and k <= l
            assert L <= U and X <= Y
            assert (k, l) not in raw_matrices[b]
            raw_matrices[b][(k, l)] = (L, U, X, Y)

    # tables[b] contains a full symmetric table and, for each h, the
    # indices of keys in sorted order whose digit sum is at most h.
    tables = {}
    for b in range(10):
        records = raw_matrices[b]
        keys = sorted({key for pair in records for key in pair})
        m = len(keys)
        assert m > 0
        assert len(records) == m * (m + 1) // 2

        positions = {key: i for i, key in enumerate(keys)}
        table = [[None] * m for _ in range(m)]
        for (k, l), entry in records.items():
            i, j = positions[k], positions[l]
            table[i][j] = entry
            table[j][i] = entry

        digit_sums = [sum(int(ch) for ch in key) for key in keys]
        selections = tuple(
            tuple(i for i, digit_sum in enumerate(digit_sums) if digit_sum <= h)
            for h in range(7)
        )
        tables[b] = (table, selections)

    output = []
    best = {b: None for b in range(10)}
    seen = set()
    candidate_order = []

    with open(sys.argv[2], "r", encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            parts = line.split()
            assert len(parts) >= 3
            b, h, step = map(int, parts[:3])
            vec = list(map(int, parts[3:]))
            assert 0 <= b <= 9 and 0 <= h <= 6 and 0 <= step <= 4

            candidate = (b, h, step)
            assert candidate not in seen
            seen.add(candidate)
            candidate_order.append(candidate)

            table, selections = tables[b]
            indices = selections[h]
            n = len(indices)
            assert len(vec) == n
            assert vec and vec[0] == 10**20

            pl = ph = ql = qh = 0

            # Diagonal terms occur once; off-diagonal terms occur twice
            # in the required sum over all ordered pairs.
            for a, i in enumerate(indices):
                vi = vec[a]
                row = table[i]

                L, U, X, Y = row[i]
                c = vi * vi

                x, y = c * L, c * U
                pl += min(x, y)
                ph += max(x, y)
                x, y = c * X, c * Y
                ql += min(x, y)
                qh += max(x, y)

                for z in range(a + 1, n):
                    j = indices[z]
                    L, U, X, Y = row[j]
                    c = 2 * vi * vec[z]

                    x, y = c * L, c * U
                    pl += min(x, y)
                    ph += max(x, y)
                    x, y = c * X, c * Y
                    ql += min(x, y)
                    qh += max(x, y)

            assert 0 < pl <= ph
            assert 0 < ql <= qh
            value = (H * pl) // qh

            output.append(
                f"V {b} {h} {step} {n} {pl} {ph} {ql} {qh} {value}"
            )

            current = best[b]
            if (
                current is None
                or value > current[0]
                or (
                    value == current[0]
                    and (h, step) < (current[1], current[2])
                )
            ):
                best[b] = (value, h, step)

    expected = {
        (b, h, step)
        for b in range(10)
        for h in range(7)
        for step in range(5)
    }
    assert len(candidate_order) == 350
    assert len(seen) == 350 and seen == expected
    assert candidate_order == sorted(candidate_order)

    lows = {b: [] for b in range(10)}
    ups = {b: [] for b in range(10)}
    references = {}

    for table_index, path in enumerate(sys.argv[3:6]):
        with open(path, "r", encoding="utf-8") as f:
            for line in f:
                if not line.strip():
                    continue
                v = list(map(int, line.split()))
                assert len(v) == 19
                b, d, J = v[0], v[1], v[2]
                assert 0 <= b <= 9

                low = max(0, v[8] - v[4] - v[6]) * OLD_SCALE
                up = (v[11] + v[4] + v[6] + v[5]) * OLD_SCALE
                vacuum_ceiling = (
                    v[10] + v[4] + v[6] + v[5]
                ) * OLD_SCALE

                assert best[b] is not None
                assert best[b][0] <= vacuum_ceiling
                lows[b].append(low)
                ups[b].append(up)

                if table_index == 2 and d == 20 and J == 4:
                    assert b not in references
                    references[b] = (
                        low,
                        up,
                        up - v[5] * OLD_SCALE,
                    )

    assert set(references) == set(range(10))

    for b in range(10):
        assert lows[b] and ups[b]
        bestvalue, h, step = best[b]
        oldlow = max(lows[b])
        oldupper = min(ups[b])
        refLow, refUp, refNoD = references[b]

        output.append(
            f"B {b} {h} {step} {bestvalue} {oldlow} {oldupper} "
            f"{r(oldupper, max(bestvalue, oldlow))} "
            f"{refLow} {refUp} "
            f"{r(refUp, max(bestvalue, refLow))} "
            f"{r(refNoD, max(bestvalue, refLow))}"
        )

    sys.stdout.write("\n".join(output) + "\n")


if __name__ == "__main__":
    main()
