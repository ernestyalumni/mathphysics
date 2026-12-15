"""L4d. Kimi via Pi reader from L2c, mixed spatial and temporal indices."""
import math
import mmap
import os
import struct
import sys
from fractions import Fraction

N_WORDS = 30388
G_EXPECTED = 89
ROWS = 1922
DEGREES = (16,)
CAPS = (4,)

H = 10 ** 30
Q = 2 ** 60
C = Q * H ** 2
B = H ** 3
H2 = H ** 2
B12 = B ** 12

FO_BYTES = 81 * 2 * 16
Z_ARRAY_BYTES = ROWS * 8
BLOCK_BYTES = 32 + FO_BYTES + 27 * Z_ARRAY_BYTES


class Group:
    __slots__ = ("degree", "cap", "ids", "sig", "low")

    def __init__(self, degree, cap, ids, sig):
        self.degree = degree
        self.cap = cap
        self.ids = ids
        self.sig = sig
        self.low = -1


def load_words(path):
    with open(path, "rb") as f:
        header = f.read(8)
        if len(header) != 8:
            raise ValueError("missing word count")
        n = struct.unpack("<Q", header)[0]
        if n != N_WORDS:
            raise ValueError("unexpected word count")
        data = f.read(8 * n)
        if len(data) != 8 * n:
            raise ValueError("truncated word array")
        words = list(struct.unpack("<%dQ" % n, data))

    degrees = []
    caps = []
    keys = []
    for w in words:
        labels = [(w >> (4 * e)) & 15 for e in range(12)]
        if any(j > 6 for j in labels):
            raise ValueError("label outside 0..6")
        degrees.append(sum(labels))
        caps.append(max(labels))
        keys.append(tuple(sorted(labels)))
    return words, degrees, caps, keys


def add_signature(counts, signatures, signature_map):
    counts = tuple(counts)
    sig = signature_map.get(counts)
    if sig is None:
        sig = len(signatures)
        signature_map[counts] = sig
        signatures.append(counts)
    return sig


def load_groups(path, words, degrees, caps, keys, signatures, signature_map):
    n = len(words)
    groups = []
    group_of = [-1] * n

    with open(path, "r", encoding="utf-8") as f:
        for line_number, line in enumerate(f, 1):
            if not line.strip():
                continue
            try:
                fields = [int(x) for x in line.split()]
            except ValueError as exc:
                raise ValueError("invalid partition line %d" % line_number) from exc
            if len(fields) < 3:
                raise ValueError("short partition line %d" % line_number)
            degree, size = fields[0], fields[1]
            ids = fields[2:]
            if size <= 0 or len(ids) != size:
                raise ValueError("bad group size on line %d" % line_number)
            if any(i < 0 or i >= n for i in ids):
                raise ValueError("index out of range on line %d" % line_number)
            if any(ids[i] >= ids[i + 1] for i in range(size - 1)):
                raise ValueError("unsorted or repeated ids on line %d" % line_number)

            key = keys[ids[0]]
            gi = len(groups)
            for i in ids:
                if group_of[i] != -1:
                    raise ValueError("id appears in multiple groups")
                if keys[i] != key or degrees[i] != degree:
                    raise ValueError("inconsistent group on line %d" % line_number)
                group_of[i] = gi

            counts = tuple(key.count(j) for j in range(7))
            sig = add_signature(counts, signatures, signature_map)
            groups.append(Group(degree, caps[ids[0]], ids, sig))

    if any(g < 0 for g in group_of):
        raise ValueError("partition does not cover every id")
    return groups, group_of


def make_bounds():
    betas = [Fraction(p, 10000) for p in (
        5000, 7500, 10000, 12500, 15000, 17500, 20000, 22500, 23898,
        25000, 27500, 30000, 31000, 32000, 33000, 34000, 35000, 36000,
        37000, 37500, 38000, 38500, 39000, 39250, 39500, 39750, 40000)]
    result = []
    for beta in betas:
        q = beta / 2
        q2 = q * q
        p = [None] * 8
        x = [None] * 8

        for a in range(1, 8):
            term = q ** a / math.factorial(a)
            total = Fraction(0)
            for k in range(65):
                total += term
                term = term * q2 / ((k + 1) * (k + a + 1))
            p[a] = total
            x[a] = total + 2 * term

        lower = [B] * 7
        upper = [B] * 7
        for j in range(1, 7):
            value = B * p[j + 1] / x[1]
            lower[j] = value.numerator // value.denominator
            value = B * x[j + 1] / p[1]
            upper[j] = -((-value.numerator) // value.denominator)
        result.append((lower, upper))
    return result


def signature_b_values(bounds, signatures):
    lower, upper = bounds
    values = []
    for counts in signatures:
        if sum(counts) != 12:
            raise ValueError("invalid label signature")
        product_lower = 1
        product_upper = 1
        for j, count in enumerate(counts):
            if count:
                product_lower *= lower[j] ** count
                product_upper *= upper[j] ** count
        b = math.isqrt((H2 * product_lower) // B12)
        if H2 * product_upper > (b + 2) ** 2 * B12:
            raise ValueError("upper-bound requirement failed")
        values.append(b)
    return values


def compute_matrices(mm, block_bases, t, b, lengths, row_group):
    g_count = len(b)
    w_matrix = [[0] * g_count for _ in range(g_count)]
    z2_matrix = [[0] * g_count for _ in range(g_count)]
    z_struct = struct.Struct("<%dq" % ROWS)

    for h in range(g_count):
        offset = block_bases[h] + FO_BYTES + t * Z_ARRAY_BYTES
        z_values = z_struct.unpack_from(mm, offset)
        sums = [0] * g_count
        square_sums = [0] * g_count

        for row in range(ROWS):
            value = z_values[row]
            g = row_group[row]
            sums[g] += value
            square_sums[g] += value * value

        bh = b[h]
        bh2 = bh * bh
        lh = lengths[h]
        for g in range(g_count):
            bg = b[g]
            w_matrix[g][h] = bg * bh * sums[g]
            z2_matrix[g][h] = lh * bg * bg * bh2 * square_sums[g]

    return w_matrix, z2_matrix


def compute_r_values(w_matrix, kept, lengths, vacuum):
    g_count = len(lengths)
    u = [0] * g_count
    u[vacuum] = 1
    output = []

    for _ in range(5):
        u_next = [0] * g_count
        for g in kept:
            ug = u[g]
            if ug:
                row = w_matrix[g]
                for h in kept:
                    u_next[h] += row[h] * ug

        numerator = 0
        denominator = 0
        for h in kept:
            lh = lengths[h]
            uh = u[h]
            numerator += lh * uh * u_next[h]
            denominator += lh * uh * uh
        if denominator <= 0:
            raise ValueError("degenerate R iteration")
        output.append((H * numerator) // (C * denominator))
        u = u_next

    return output


def main():
    if len(sys.argv) != 4:
        raise SystemExit(2)

    words, degrees, caps, keys = load_words(sys.argv[1])
    signatures = []
    signature_map = {}
    groups, group_of = load_groups(
        sys.argv[2], words, degrees, caps, keys, signatures, signature_map
    )
    del keys, caps

    low_groups = []
    high_signatures = set()
    low_of_id = [-1] * len(words)

    for group in groups:
        if group.degree <= 16:
            group.low = len(low_groups)
            for i in group.ids:
                low_of_id[i] = group.low
            low_groups.append(group)
        else:
            high_signatures.add(group.sig)

    if len(low_groups) != G_EXPECTED:
        raise ValueError("unexpected low-group count")

    low_ids = sorted(i for i in range(len(words)) if low_of_id[i] >= 0)
    if len(low_ids) != ROWS:
        raise ValueError("unexpected external row count")

    row_position = [-1] * len(words)
    row_group = [0] * ROWS
    for row, i in enumerate(low_ids):
        row_position[i] = row
        row_group[row] = low_of_id[i]

    zero_ids = [i for i, w in enumerate(words) if w == 0]
    if len(zero_ids) != 1 or low_of_id[zero_ids[0]] < 0:
        raise ValueError("invalid vacuum state")
    zero_id = zero_ids[0]
    vacuum = low_of_id[zero_id]

    degree_four_groups = [g.low for g in low_groups if g.degree == 4]
    if len(degree_four_groups) != 1:
        raise ValueError("degree-four group is not unique")
    f_group = degree_four_groups[0]
    degree_four_ids = [i for i in range(len(words)) if degrees[i] == 4]
    if len(degree_four_ids) != 6:
        raise ValueError("unexpected degree-four id count")
    if set(degree_four_ids) != set(low_groups[f_group].ids):
        raise ValueError("degree-four ids do not form one group")

    f_id = low_groups[f_group].ids[0]
    disjoint = [
        i for i in degree_four_ids
        if i != f_id and (words[i] & words[f_id]) == 0
    ]
    if len(disjoint) != 1:
        raise ValueError("cannot identify the disjoint degree-four id")
    o_id = disjoint[0]
    r_ids = [i for i in degree_four_ids if i != f_id and i != o_id]
    if len(r_ids) != 4:
        raise ValueError("unexpected remaining degree-four ids")

    virtual_counts = [0] * 7
    virtual_counts[2] = 10
    virtual_counts[3] = 2
    virtual_sig = add_signature(virtual_counts, signatures, signature_map)

    lengths = [len(g.ids) for g in low_groups]
    selections = []
    for d in DEGREES:
        for cap_limit in CAPS:
            kept = tuple(
                g for g, group in enumerate(low_groups)
                if group.degree <= d and group.cap <= cap_limit
            )
            kept_set = set(kept)
            excluded = tuple(g for g in range(G_EXPECTED) if g not in kept_set)
            if vacuum not in kept_set:
                raise ValueError("vacuum unexpectedly excluded")
            n_value = sum(lengths[g] for g in kept)
            selections.append((d, cap_limit, kept, excluded, n_value))

    all_bounds = make_bounds()
    block_bases = [32 + h * BLOCK_BYTES for h in range(G_EXPECTED)]
    expected_size = G_EXPECTED * BLOCK_BYTES

    with open(sys.argv[3], "rb") as block_file:
        if os.fstat(block_file.fileno()).st_size != expected_size:
            raise ValueError("unexpected block-file size")
        mm = mmap.mmap(block_file.fileno(), 0, access=mmap.ACCESS_READ)
        try:
            f_data = []
            o_data = []
            for h in range(G_EXPECTED):
                fh = []
                oh = []
                offset = block_bases[h]
                if mm[offset - 32:offset] != bytes(32):
                    raise ValueError("nonzero step zero")
                for _ in range(81):
                    fh.append(int.from_bytes(mm[offset:offset + 16], "little"))
                    oh.append(int.from_bytes(mm[offset + 16:offset + 32], "little"))
                    offset += 32
                f_data.append(fh)
                o_data.append(oh)

            def z_at(t, h, row):
                offset = (
                    block_bases[h] + FO_BYTES + t * Z_ARRAY_BYTES + 8 * row
                )
                return struct.unpack_from("<q", mm, offset)[0]

            out = sys.stdout
            for electric, spatial in ((i, j) for i in range(27) for j in range(27) if j <= i+1):
                bsig = signature_b_values(all_bounds[electric], signatures)
                b = [bsig[group.sig] for group in low_groups]

                y_high = (bsig[virtual_sig] + 2) ** 2
                for sig in high_signatures:
                    value = (bsig[sig] + 2) ** 2
                    if value > y_high:
                        y_high = value

                def m_value(i, h):
                    return (
                        b[low_of_id[i]] * b[h]
                        * z_at(spatial, h, row_position[i])
                    )

                scalars = [
                    m_value(zero_id, vacuum),
                    m_value(f_id, vacuum),
                    m_value(zero_id, f_group),
                    m_value(f_id, f_group),
                    m_value(o_id, f_group),
                ]
                r_scalars = [m_value(i, f_group) for i in r_ids]
                if any(value != r_scalars[0] for value in r_scalars[1:]):
                    raise ValueError("degree-four scalar symmetry failed")
                scalars.append(r_scalars[0])

                w_matrix, z2_matrix = compute_matrices(
                    mm, block_bases, spatial, b, lengths, row_group
                )
                weights = [lengths[h] * b[h] * b[h] for h in range(G_EXPECTED)]
                weighted_f = [
                    [weights[h] * value for value in f_data[h]]
                    for h in range(G_EXPECTED)
                ]
                weighted_o = [
                    [weights[h] * value for value in o_data[h]]
                    for h in range(G_EXPECTED)
                ]

                for d, cap_limit, kept, excluded, n_value in selections:
                    b2_value = sum(weights[g] for g in kept)

                    y_value = y_high
                    for g in excluded:
                        value = (b[g] + 2) ** 2
                        if value > y_value:
                            y_value = value

                    p_value = 0
                    for g in kept:
                        row = z2_matrix[g]
                        for h in kept:
                            p_value += row[h]

                    r_values = compute_r_values(
                        w_matrix, kept, lengths, vacuum
                    )

                    fstar = [0] * 81
                    ostar = [0] * 81
                    for h in kept:
                        fh = weighted_f[h]
                        oh = weighted_o[h]
                        for k in range(81):
                            fstar[k] += fh[k]
                            ostar[k] += oh[k]

                    fields = [
                        electric, spatial, d, cap_limit, n_value, b2_value, y_value, p_value
                    ]
                    fields.extend(r_values)
                    fields.extend(scalars)
                    fields.extend(fstar)
                    fields.extend(ostar)
                    out.write(" ".join(map(str, fields)) + "\n")

                del w_matrix, z2_matrix, weighted_f, weighted_o
        finally:
            mm.close()


if __name__ == "__main__":
    main()
