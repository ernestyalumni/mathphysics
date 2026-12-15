"""L4b. Kimi K3.1 Pro via Pi full connector contractions, adapted to two arguments."""
import struct
import sys
from fractions import Fraction
from math import factorial, isqrt

W = 10**30
W2 = W * W
WPOW = [W**i for i in range(12)]


def ceil_fraction(x):
    return (x.numerator + x.denominator - 1) // x.denominator


def s_sums(z, imax):
    half = z / 2
    q = half * half
    lo_all = []
    hi_all = []

    for i in range(imax + 1):
        term = half**i / factorial(i + 1)
        lo = Fraction(0)
        for m in range(81):
            lo += term
            term = term * q / ((m + 1) * (m + i + 2))
        lo_all.append(lo)
        hi_all.append(lo + 2 * term)

    return lo_all, hi_all


def exponential_lo(z):
    total = Fraction(1)
    term = Fraction(1)
    for m in range(1, 161):
        term = term * z / m
        total += term
    return total


def make_weights(beta, spatial):
    slo, shi = s_sums(beta, 7)
    b = [W]
    for i in range(1, 8):
        b.append(ceil_fraction(W * shi[i] / slo[0]))

    z3 = 3 * spatial
    _, shi3 = s_sums(z3, 14)
    elo = exponential_lo(z3)
    c = [
        ceil_fraction(W * (s + 1) * shi3[s] / elo)
        for s in range(15)
    ]
    return b, c


def make_d_values(labels, b):
    result = []
    for js in labels:
        product = 1
        nonzero = 0
        for j in js:
            if j:
                product *= b[j]
                nonzero += 1

        if nonzero == 0:
            result.append(W)
        else:
            denominator = WPOW[nonzero - 1]
            result.append((product + denominator - 1) // denominator)
    return result


def byte_tokens(stream):
    for line in stream:
        for token in line.split():
            yield token


def build_chart(square_data, c):
    charts = {}

    for (r, x, y), terms in square_data.items():
        total = 0
        for s, root_weight in terms:
            total += c[s] * root_weight

        if not total:
            continue

        value = (total + W - 1) // W
        if not value:
            continue

        chart = charts.setdefault(r, {})
        row = chart.get(x)
        if row is None:
            chart[x] = {y: value}
        else:
            row[y] = value

        if x != y:
            row = chart.get(y)
            if row is None:
                chart[y] = {x: value}
            else:
                row[x] = value

    return charts


def contract(selected_groups, chart, d_values, values, size):
    ys = [0] * size

    for r, entries in selected_groups:
        adjacency = chart.get(r)
        if not adjacency:
            continue

        # H = f Z, retaining only its nonzero sparse entries.
        h_rows = {}
        adjacency_get = adjacency.get

        for idx, near, far in entries:
            near_row = adjacency_get(near)
            if not near_row:
                continue

            z = d_values[idx] * values[idx]
            for x, f_value in near_row.items():
                contribution = f_value * z
                h_row = h_rows.get(x)
                if h_row is None:
                    h_rows[x] = {far: contribution}
                else:
                    h_row[far] = h_row.get(far, 0) + contribution

        # Extract only the requested entries of H f^T.
        for idx, near, far in entries:
            h_row = h_rows.get(near)
            far_row = adjacency_get(far)
            if not h_row or not far_row:
                continue

            total = 0
            if len(h_row) <= len(far_row):
                for v, h_value in h_row.items():
                    f_value = far_row.get(v)
                    if f_value is not None:
                        total += h_value * f_value
            else:
                for v, f_value in far_row.items():
                    h_value = h_row.get(v)
                    if h_value is not None:
                        total += h_value * f_value

            ys[idx] += total

    return ys


def main():
    labels = []
    sums = []
    maxima = []
    groups = [{}, {}, {}]

    with open(sys.argv[1], "rb") as stream:
        n_words = struct.unpack("<Q", stream.read(8))[0]
        raw = stream.read(8 * n_words)

    for (word,) in struct.iter_unpack("<Q", raw):
        js = tuple((word >> (4 * e)) & 15 for e in range(12))
        n = sum(js)
        maximum = max(js)
        if n > 28 or maximum > 7:
            continue

        idx = len(labels)
        labels.append(js)
        sums.append(n)
        maxima.append(maximum)

        for a in range(3):
            b_axis = (a + 1) % 3
            c_axis = (a + 2) % 3
            oa = 4 * a
            ob = 4 * b_axis
            oc = 4 * c_axis

            r = (
                (js[oa] << 12)
                | (js[oa + 1] << 8)
                | (js[oa + 2] << 4)
                | js[oa + 3]
            )
            near = (
                (js[ob] << 12)
                | (js[ob + 1] << 8)
                | (js[oc] << 4)
                | js[oc + 2]
            )
            far = (
                (js[ob + 2] << 12)
                | (js[ob + 3] << 8)
                | (js[oc + 1] << 4)
                | js[oc + 3]
            )
            groups[a].setdefault(r, []).append((idx, near, far))

    del raw

    square_data = {}
    with open(sys.argv[2], "rb") as stream:
        tokens = iter(byte_tokens(stream))
        while True:
            try:
                r_token = next(tokens)
            except StopIteration:
                break

            x_token = next(tokens)
            y_token = next(tokens)
            s_token = next(tokens)
            p_token = next(tokens)
            q_token = next(tokens)

            r = int(r_token, 16)
            x = int(x_token, 16)
            y = int(y_token, 16)
            if x > y:
                x, y = y, x
            s = int(s_token)
            p = int(p_token)
            q = int(q_token)

            if p == 0:
                continue

            scaled = W2 * p
            root_weight = isqrt(scaled // q)
            if root_weight * root_weight * q < scaled:
                root_weight += 1

            key = (r, x, y)
            terms = square_data.get(key)
            if terms is None:
                square_data[key] = [(s, root_weight)]
            else:
                terms.append((s, root_weight))

    betas = [(Fraction(a, 2), Fraction(b, 4))
             for a, b in [(6, 2), (7, 10), (8, 12), (8, 14), (8, 15), (8, 16)]]
    d_sets = []
    tails = []
    charts = []

    for beta in betas:
        b, c = make_weights(*beta)
        d_sets.append(make_d_values(labels, b))
        numerator = b[2]**6 * b[3]**6
        tails.append((numerator + WPOW[11] - 1) // WPOW[11])
        charts.append(build_chart(square_data, c))

    del square_data
    del labels

    tests = [((16, 4),)] * len(betas)

    size = len(sums)
    selection_cache = {}

    for t in range(len(betas)):
        d_values = d_sets[t]
        chart = charts[t]
        tail = tails[t]

        for d, j_bound in tests[t]:
            selection_key = (d, j_bound)
            cached = selection_cache.get(selection_key)

            if cached is None:
                selected = [
                    i for i in range(size)
                    if sums[i] > d or maxima[i] > j_bound
                ]
                mark = bytearray(size)
                for i in selected:
                    mark[i] = 1

                selected_groups = []
                for axis_groups in groups:
                    for r, entries in axis_groups.items():
                        chosen_entries = [
                            entry for entry in entries if mark[entry[0]]
                        ]
                        if chosen_entries:
                            selected_groups.append((r, chosen_entries))

                cached = (selected, selected_groups)
                selection_cache[selection_key] = cached

            selected, selected_groups = cached
            count = len(selected)
            max_d = max(d_values[i] for i in selected)

            values = [0] * size
            for i in selected:
                values[i] = 1

            for k in range(5):
                ys = contract(
                    selected_groups, chart, d_values, values, size
                )

                max_y = 0
                bound = 0
                for i in selected:
                    y = ys[i]
                    if y > max_y:
                        max_y = y
                    denominator = 3 * W2 * values[i]
                    current_bound = (y + denominator - 1) // denominator
                    if current_bound > bound:
                        bound = current_bound

                assert max_y > 0

                sys.stdout.write(
                    f"{t} {d} {j_bound} {k} {count} {max_d} "
                    f"{bound} {tail} {bound + tail}\n"
                )

                for i in selected:
                    values[i] = 1 + (W * ys[i] // max_y)


if __name__ == "__main__":
    main()
