import math
import struct
import sys
from array import array

D = 420 ** 4
R0 = (math.factorial(10) * math.factorial(6) ** 3) ** 8

INC = []
for v in range(8):
    inc = []
    for a in range(3):
        e = (
            4 * a
            + ((v >> ((a + 1) % 3)) & 1)
            + 2 * ((v >> ((a + 2) % 3)) & 1)
        )
        inc.append(e)
    INC.append(tuple(inc))


def face_word(f):
    a = f // 2
    b = f % 2
    edges = set()
    for v in range(8):
        if ((v >> a) & 1) != b:
            continue
        for e in INC[v]:
            if e // 4 != a:
                edges.add(e)
    word = 0
    for e in edges:
        word |= 1 << (4 * e)
    return word


def main():
    if len(sys.argv) < 3:
        raise SystemExit(2)

    with open(sys.argv[1], "rb") as fh:
        data = fh.read()

    N = struct.unpack_from("<Q", data, 0)[0]
    words = list(struct.unpack_from("<%dQ" % N, data, 8))
    edge_offset = 8 + 8 * N
    row_bytes = len(data) - edge_offset
    if row_bytes % 16:
        raise ValueError("truncated transition table")
    M = row_bytes // 16
    rows = memoryview(data)[edge_offset:]

    word_index = {w: i for i, w in enumerate(words)}
    degrees = [0] * N
    kvals = [0] * N
    maxlabels = [0] * N
    weights = [0] * N
    cyc1 = [0] * N
    low_states = []

    fact = [math.factorial(i) for i in range(32)]
    nv_cache = {}

    for idx, word in enumerate(words):
        labels = [(word >> (4 * e)) & 15 for e in range(12)]
        degree = sum(labels)
        ksum = 0
        edge_product = 1
        maxlabel = 0
        for x in labels:
            ksum += x * (x + 2)
            edge_product *= x + 1
            if x > maxlabel:
                maxlabel = x
        kval = ksum // 2

        degrees[idx] = degree
        kvals[idx] = kval
        maxlabels[idx] = maxlabel

        cword = 0
        for k in range(3):
            source_base = 4 * k
            dest_base = 4 * ((k + 1) % 3)
            for j in range(4):
                cword |= labels[source_base + j] << (4 * (dest_base + j))
        cyc1[idx] = word_index[cword]

        if kval >= 9:
            if degree <= 20:
                low_states.append(idx)

            rden = 1
            for inc in INC:
                A = labels[inc[0]]
                B = labels[inc[1]]
                C = labels[inc[2]]
                key = (A, B, C)
                nv = nv_cache.get(key)
                if nv is None:
                    h = (A + B + C) // 2
                    nv = (
                        fact[h + 1]
                        * fact[h - A]
                        * fact[h - B]
                        * fact[h - C]
                    )
                    nv_cache[key] = nv
                rden *= nv
            weights[idx] = (R0 * edge_product) // rden

    cyc2 = [0] * N
    for s in range(N):
        cyc2[s] = cyc1[cyc1[s]]

    high_ks = sorted({kvals[s] for s in range(N) if degrees[s] > 20})
    high_groups = {k: [] for k in high_ks}
    for s in range(N):
        if degrees[s] > 20 and kvals[s] >= 9:
            high_groups[kvals[s]].append(s)

    starts = [0] * (N + 1)
    for src, dst, sn, den in struct.iter_unpack("<IIiI", rows):
        starts[src + 1] += 1
    for s in range(N):
        starts[s + 1] += starts[s]

    csr_dst = array("I", [0]) * M
    csr_coef = [0] * M
    cursor = starts.copy()
    for src, dst, sn, den in struct.iter_unpack("<IIiI", rows):
        p = cursor[src]
        cursor[src] = p + 1
        csr_dst[p] = dst
        csr_coef[p] = sn * (D // den)

    del rows
    del data

    def multiply(sources, vecs, outs=None):
        if outs is None:
            outs = [[0] * N for _ in vecs]
        for s in sources:
            active = []
            for p, vec in enumerate(vecs):
                x = vec[s]
                if x:
                    active.append((outs[p], x))
            if not active:
                continue
            for r in range(starts[s], starts[s + 1]):
                a = csr_coef[r]
                if not a:
                    continue
                d = csr_dst[r]
                for out, x in active:
                    out[d] += a * x
        return outs

    patterns = (
        (1, 1, 1, 1, 1, 1),
        (1, 1, -1, -1, 0, 0),
        (1, -1, 0, 0, 0, 0),
    )
    face_ids = [word_index[face_word(f)] for f in range(6)]
    wvecs = [[0] * N for _ in range(3)]
    for f, s in enumerate(face_ids):
        for b in range(3):
            wvecs[b][s] += patterns[b][f]
    wouts = multiply(sorted(set(face_ids)), wvecs)
    del wvecs

    text_arg = sys.argv[2]
    if "\n" in text_arg or "\r" in text_arg:
        text = text_arg
    else:
        try:
            with open(text_arg, "r") as fh:
                text = fh.read()
        except OSError:
            text = text_arg

    selected = {}
    for line in text.splitlines():
        parts = line.split()
        if not parts:
            continue
        a = int(parts[0])
        b = int(parts[1])
        d = int(parts[2])
        tag = parts[3]
        if d != 20 or tag not in ("G", "A", "E", "T"):
            continue

        if 2 * a == b:
            ci = 0
        elif a == b:
            ci = 1
        elif 2 * a == 3 * b:
            ci = 2
        elif 4 * a == 7 * b:
            ci = 3
        else:
            continue

        count = int(parts[7])
        ys = [int(x) for x in parts[8:]]
        if len(ys) != count:
            raise ValueError("incorrect input row length")
        selected[(tag, ci)] = ys

    def get_y(tag, ci):
        ys = selected[(tag, ci)]
        if len(ys) != len(low_states):
            raise ValueError("input vector does not match the d=20 index set")
        return ys

    def plain_vector(ys):
        vec = [0] * N
        for p, s in enumerate(low_states):
            vec[s] = -ys[p]
        return vec

    def cyclic_vector(ys):
        vec = [0] * N
        for p, s in enumerate(low_states):
            x = ys[p]
            vec[s] -= 2 * x
            vec[cyc1[s]] += x
            vec[cyc2[s]] += x
        return vec

    bases_a = []
    for ci in range(4):
        bases_a.append(plain_vector(get_y("G", ci)))
        bases_a.append(plain_vector(get_y("A", ci)))
    bases_e = [cyclic_vector(get_y("E", ci)) for ci in range(4)]
    bases_t = [plain_vector(get_y("T", ci)) for ci in range(4)]
    base_all = bases_a + bases_e + bases_t

    le3 = []
    gt3 = []
    eq4 = []
    eq5 = []
    for s in low_states:
        ml = maxlabels[s]
        if ml <= 3:
            le3.append(s)
        else:
            gt3.append(s)
        if ml == 4:
            eq4.append(s)
        elif ml == 5:
            eq5.append(s)

    def gram(states, cols):
        size = len(cols)
        result = [[0] * size for _ in range(size)]
        for s in states:
            wt = weights[s]
            if not wt:
                continue
            vals = [col[s] for col in cols]
            active = [i for i, x in enumerate(vals) if x]
            na = len(active)
            for aa in range(na):
                i = active[aa]
                wi = wt * vals[i]
                row = result[i]
                for bb in range(aa, na):
                    j = active[bb]
                    row[j] += wi * vals[j]
        return result

    block_names = ("A", "E", "T")
    block_sizes = (8, 4, 4)
    block_offsets = (0, 8, 12)
    output_lines = []
    us_all = None
    souts_all = None

    for J in (3, 4, 5):
        if J == 3:
            us_all = []
            for base in base_all:
                u = base.copy()
                for s in gt3:
                    u[s] = 0
                us_all.append(u)
            souts_all = multiply(le3, base_all)
        else:
            sources = eq4 if J == 4 else eq5
            for base, u in zip(base_all, us_all):
                for s in sources:
                    u[s] = base[s]
            multiply(sources, base_all, souts_all)

        for bi, block in enumerate(block_names):
            m = block_sizes[bi]
            off = block_offsets[bi]
            us = us_all[off:off + m]
            souts = souts_all[off:off + m]

            kus = []
            for u in us:
                ku = [0] * N
                for s in low_states:
                    x = u[s]
                    if x:
                        ku[s] = kvals[s] * x
                kus.append(ku)

            cols = [wouts[bi]] + us + kus + souts
            size = len(cols)

            g = gram(low_states, cols)
            for i in range(size):
                row = g[i]
                for j in range(i, size):
                    output_lines.append(
                        f"{J} {block} 0 {i} {j} {row[j]}"
                    )

            first = 2 * m + 1
            for bucket in high_ks:
                gh = gram(high_groups[bucket], souts)
                for p in range(m):
                    i = first + p
                    row = gh[p]
                    for q in range(p, m):
                        j = first + q
                        output_lines.append(
                            f"{J} {block} {bucket} {i} {j} {row[q]}"
                        )

    sys.stdout.write("\n".join(output_lines))
    if output_lines:
        sys.stdout.write("\n")


if __name__ == "__main__":
    main()
