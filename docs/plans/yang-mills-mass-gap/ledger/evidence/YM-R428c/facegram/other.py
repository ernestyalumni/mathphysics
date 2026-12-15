"""L3a. Independent monomial and inclusion-exclusion reader by Kimi K3.1 Pro via Pi."""
import math
import struct
import sys
from array import array
from itertools import combinations, product


RECORD = struct.Struct("<IIiI")


def iter_records(path, offset):
    with open(path, "rb") as handle:
        handle.seek(offset)
        leftover = b""
        while True:
            block = handle.read(1 << 20)
            if not block:
                if leftover:
                    raise ValueError("truncated record")
                return
            data = leftover + block
            used = (len(data) // RECORD.size) * RECORD.size
            for record in RECORD.iter_unpack(data[:used]):
                yield record
            leftover = data[used:]


def main():
    if len(sys.argv) != 2:
        raise SystemExit(2)
    path = sys.argv[1]

    with open(path, "rb") as handle:
        header = handle.read(8)
        if len(header) != 8:
            raise ValueError("missing header")
        (n,) = struct.unpack("<Q", header)
        raw_words = handle.read(8 * n)
        if len(raw_words) != 8 * n:
            raise ValueError("truncated words")
    record_offset = 8 + 8 * n
    words = list(struct.unpack("<%dQ" % n, raw_words))
    del raw_words

    def edge(v, a):
        return (
            4 * a
            + ((v >> ((a + 1) % 3)) & 1)
            + 2 * ((v >> ((a + 2) % 3)) & 1)
        )

    vertex_edges = [
        tuple(edge(v, a) for a in range(3)) for v in range(8)
    ]

    # Edges surrounding the face whose fixed coordinate is bit a = b.
    face_ids = {}
    for a in range(3):
        for b in range(2):
            edges = set()
            for v in range(8):
                if ((v >> a) & 1) == b:
                    for c in range(3):
                        if c != a:
                            edges.add(edge(v, c))
            if len(edges) != 4:
                raise AssertionError("bad face construction")
            mask = sum(1 << e for e in edges)
            face_ids[mask] = 2 * a + b

    factorials = [math.factorial(i) for i in range(11)]
    groups = {}
    group_numerators = {}
    metric_denominators = []

    for wi, word in enumerate(words):
        labels = bytes((word >> (4 * e)) & 15 for e in range(12))
        if any(x > 6 for x in labels) or sum(labels) > 24:
            raise ValueError("invalid cube labeling")

        numerator = 1
        for x in labels:
            numerator *= x + 1

        denominator = 1
        for ve in vertex_edges:
            a = labels[ve[0]]
            b = labels[ve[1]]
            c = labels[ve[2]]
            total = a + b + c
            if total & 1:
                raise ValueError("nonintegral vertex h")
            h = total // 2
            x = h - a
            y = h - b
            z = h - c
            if x < 0 or y < 0 or z < 0:
                raise ValueError("negative factorial argument")
            denominator *= (
                factorials[h + 1]
                * factorials[x]
                * factorials[y]
                * factorials[z]
            )

        u = 0
        for x in sorted(labels):
            u = 10 * u + x
        if u not in groups:
            groups[u] = []
            group_numerators[u] = numerator
        groups[u].append(wi)
        metric_denominators.append(denominator)

    del labels

    def record_face(source, target):
        difference = words[source] ^ words[target]
        mask = 0
        e = 0
        while difference:
            if difference & 15:
                mask |= 1 << e
            difference >>= 4
            e += 1
        try:
            return face_ids[mask]
        except KeyError:
            raise ValueError("record does not change a face")

    # First record pass: determine sparse column sizes and a common
    # denominator for each face operator.
    counts = [[0] * n for _ in range(6)]
    face_denominators = [1] * 6
    for source, target, p, q in iter_records(path, record_offset):
        if p == 0:
            continue
        if q <= 0:
            raise ValueError("nonpositive record denominator")
        f = record_face(source, target)
        reduced_q = q // math.gcd(p, q)
        d = face_denominators[f]
        face_denominators[f] = d // math.gcd(d, reduced_q) * reduced_q
        counts[f][source] += 1

    # Compact column-oriented sparse matrices.  Entry weights are integers;
    # their common matrix denominator is face_denominators[f].
    matrices = []
    for f in range(6):
        offsets = array("I", [0]) * (n + 1)
        total = 0
        cf = counts[f]
        for i in range(n):
            offsets[i] = total
            total += cf[i]
        offsets[n] = total
        matrices.append(
            (
                offsets,
                array("I", [0]) * total,
                array("i", [0]) * total,
                array("Q", [0]) * total,
            )
        )

    cursors = [array("I", m[0][:-1]) for m in matrices]
    for source, target, p, q in iter_records(path, record_offset):
        if p == 0:
            continue
        f = record_face(source, target)
        divisor = math.gcd(p, q)
        reduced_p = p // divisor
        reduced_q = q // divisor
        scale = face_denominators[f] // reduced_q
        matrix = matrices[f]
        position = cursors[f][source]
        matrix[1][position] = target
        matrix[2][position] = reduced_p
        matrix[3][position] = scale
        cursors[f][source] = position + 1

    del counts, cursors, words

    def canonical(s):
        pairs = [
            tuple(sorted((s[0], s[1]))),
            tuple(sorted((s[2], s[3]))),
            tuple(sorted((s[4], s[5]))),
        ]
        pairs.sort()
        return pairs[0] + pairs[1] + pairs[2]

    domain = [
        r
        for r in product(range(3), repeat=6)
        if sum(r) <= 6
    ]
    keys = sorted({canonical(s) for s in domain})
    key_index = {key: i for i, key in enumerate(keys)}
    key_strings = ["".join(str(x) for x in key) for key in keys]

    by_degree = [[] for _ in range(7)]
    denominators = {}
    common_denominator = 1
    for r in domain:
        by_degree[sum(r)].append(r)
        d = 1
        for f in range(6):
            if r[f]:
                d *= face_denominators[f] ** r[f]
        denominators[r] = d
        common_denominator = (
            common_denominator
            // math.gcd(common_denominator, d)
            * d
        )
    scales = {
        r: common_denominator // denominators[r] for r in domain
    }

    # Expand every product of U0, U1, U2 into vectors
    # W_r = product_f S_f**r_f applied to e_0.  For fixed r, each zero
    # component can either remain zero or become 2, the latter contributing
    # a minus sign from U2 = z**2 - 1.
    contributions = {}
    for r in domain:
        zeros = [f for f in range(6) if r[f] == 0]
        combined = {}
        max_m = (6 - sum(r)) // 2
        for m in range(max_m + 1):
            sign = -1 if (m & 1) else 1
            for chosen in combinations(zeros, m):
                s = list(r)
                for f in chosen:
                    s[f] = 2
                ki = key_index[canonical(s)]
                combined[ki] = combined.get(ki, 0) + sign
        contributions[r] = tuple(
            (ki, coefficient)
            for ki, coefficient in sorted(combined.items())
            if coefficient
        )

    # Any action order is valid through six factors.  Prefer sparse faces.
    face_sizes = [len(m[1]) for m in matrices]
    predecessors = {}
    for degree in range(1, 7):
        for r in by_degree[degree]:
            f = min(
                (f for f in range(6) if r[f]),
                key=lambda f: face_sizes[f],
            )
            previous = list(r)
            previous[f] -= 1
            predecessors[r] = (f, tuple(previous))

    dense_limit = max(1, n // 8)

    def apply_face(f, vector):
        offsets, targets, ps, ss = matrices[f]
        if isinstance(vector, dict):
            result = {}
            for source, value in vector.items():
                if value:
                    j = offsets[source]
                    end = offsets[source + 1]
                    while j < end:
                        target = targets[j]
                        result[target] = (
                            result.get(target, 0)
                            + value * (ps[j] * ss[j])
                        )
                        j += 1
            zero_targets = [t for t, value in result.items() if value == 0]
            for target in zero_targets:
                del result[target]
            if len(result) > dense_limit:
                dense = [0] * n
                for target, value in result.items():
                    dense[target] = value
                return dense
            return result

        result = [0] * n
        for source, value in enumerate(vector):
            if value:
                j = offsets[source]
                end = offsets[source + 1]
                while j < end:
                    target = targets[j]
                    result[target] += value * (ps[j] * ss[j])
                    j += 1
        if not any(result):
            return {}
        return result

    # vector_sums[k] is common_denominator * a_k, with integer entries.
    vector_sums = [[0] * n for _ in keys]

    def accumulate(r, vector):
        cs = contributions[r]
        if not cs:
            return
        scale = scales[r]
        items = vector.items() if isinstance(vector, dict) else enumerate(vector)
        for wi, value in items:
            if value:
                scaled = value * scale
                for ki, coefficient in cs:
                    if coefficient == 1:
                        vector_sums[ki][wi] += scaled
                    elif coefficient == -1:
                        vector_sums[ki][wi] -= scaled
                    else:
                        vector_sums[ki][wi] += coefficient * scaled

    zero = (0,) * 6
    previous_layer = {zero: {0: 1}}
    accumulate(zero, previous_layer[zero])

    # Only the preceding layer is needed.  Degree six vectors are consumed
    # immediately rather than stored.
    for degree in range(1, 7):
        current_layer = {}
        for r in by_degree[degree]:
            f, previous_r = predecessors[r]
            vector = apply_face(f, previous_layer[previous_r])
            accumulate(r, vector)
            if degree < 6:
                current_layer[r] = vector
        previous_layer = current_layer

    del previous_layer, current_layer, vector, matrices

    active = [any(vector) for vector in vector_sums]
    ordered_us = sorted(groups)
    common_squared = common_denominator * common_denominator
    write = sys.stdout.write
    gcd = math.gcd

    # Process one (k,l) pair at a time, so rational accumulators require
    # memory proportional only to the current pair's output.
    for k in range(len(keys)):
        if not active[k]:
            continue
        ak = vector_sums[k]
        for l in range(k, len(keys)):
            if not active[l]:
                continue
            al = vector_sums[l]
            for u in ordered_us:
                total_numerator = 0
                total_denominator = 1
                metric_numerator = group_numerators[u]

                for wi in groups[u]:
                    x = ak[wi]
                    if not x:
                        continue
                    y = al[wi]
                    if not y:
                        continue
                    term = metric_numerator * x * y
                    d = metric_denominators[wi]

                    if d == total_denominator:
                        total_numerator += term
                    elif total_denominator % d == 0:
                        total_numerator += term * (total_denominator // d)
                    elif d % total_denominator == 0:
                        total_numerator = (
                            total_numerator * (d // total_denominator) + term
                        )
                        total_denominator = d
                    else:
                        g = gcd(total_denominator, d)
                        new_denominator = total_denominator // g * d
                        total_numerator = (
                            total_numerator
                            * (new_denominator // total_denominator)
                            + term * (new_denominator // d)
                        )
                        total_denominator = new_denominator

                if total_numerator:
                    denominator = total_denominator * common_squared
                    g = gcd(total_numerator, denominator)
                    numerator = total_numerator // g
                    denominator //= g
                    write(
                        "%s %s %012d %d %d\n"
                        % (
                            key_strings[k],
                            key_strings[l],
                            u,
                            numerator,
                            denominator,
                        )
                    )


if __name__ == "__main__":
    main()
