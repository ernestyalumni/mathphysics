"""Reproduce the N27Sr G0 audit from the fifteen supplement streams only.

Pass the directory holding the new streams and the public N27 supplement
evidence directory. Emits summary comparisons, no fields or file paths.
"""
from decimal import Decimal as D, getcontext
from hashlib import sha256
from math import comb
from pathlib import Path
from sys import argv

getcontext().prec = 70
I = range(4)
T = range(7)
OPS = ("decimal", "divide", "reciprocal")
MAX_RESIDUAL = D(0)


def groups(root, name, digest, count, seed):
    size, beta = (18, "2.4108") if name.startswith("n27d") else (20, "2.4752")
    m = size // 2 + 1
    keys = [(b"G", i) for i in range(comb(m + 2, 3))]
    keys.extend((b"P", i) for i in range(comb(m + 1, 2)))
    keys.extend([(b"E", 0), (b"GB", 0)])
    h = sha256()
    blocks = []
    offset = 0
    header_keys = []
    with (root / name).open("rb") as f:
        first = next(f)
        h.update(first)
        meta = dict(s.split("=") for s in first.decode().split()[2:])
        expected = dict(L=size, T=2*size, tmax=size, beta=beta, levels="0,4,8,16",
                        bin=100, therm=2000, every=5, seed=seed)
        assert all(meta[k] == str(v) for k, v in expected.items()), seed
        for raw in f:
            h.update(raw)
            if raw.startswith(b"#"):
                row = raw.split()
                header_keys.append((row[1], int(row[2])))
                if row[1:3] == [b"G", b"0"]:
                    assert row[3:] == b"0 0 0 1".split()
                if row[1] == b"E":
                    assert row[3:] == [b"2"]
                continue
            kind, block, index, n, numbers = raw.split(b"\t", 4)
            assert (kind, int(index)) == keys[offset] and int(n) == 100
            assert int(block) == len(blocks)
            width = 4 if kind == b"GB" else 10*(size+1)
            assert numbers.count(b"\t") + 1 == width
            if offset == 0:
                all_g = numbers.split()
                payload = [all_g[p*(size+1)+t] for p in range(10) for t in T]
            if kind == b"GB":
                blocks.append([D(v.decode()) for v in payload + numbers.split()])
            offset = (offset + 1) % len(keys)
    assert h.hexdigest() == digest and header_keys == keys[:-1]
    assert len(blocks) == count and not offset, (seed, len(blocks), offset)
    span = count // 8
    return [blocks[i*span:(i+1)*span] for i in range(8)]


def left_sum(rows):
    # Deliberately avoid Python's compensated float sum.
    total = list(rows[0])
    for row in rows[1:]:
        for j, x in enumerate(row):
            total[j] += x
    return total


def centered(sums, n, op):
    if op == "reciprocal":
        means = [x * (1.0 / n) for x in sums]
    else:
        means = [x / n for x in sums]
    matrices = [[[None]*4 for _ in I] for _ in T]
    p = 0
    for i in I:
        for j in range(i, 4):
            for t in T:
                x = D(means[p] - means[-4+i] * means[-4+j])
                matrices[t][i][j] = matrices[t][j][i] = x
                p += 1
    return matrices


def positive(matrix):
    a = [row[:] for row in matrix]
    for k in I:
        if a[k][k] <= 0:
            return False
        for i in range(k+1, 4):
            ratio = a[i][k] / a[k][k]
            for j in range(k+1, 4):
                a[i][j] -= ratio * a[k][j]
    return True


def minor(a, i, j):
    (b, c, d), (e, f, g), (h, k, l) = [
        row[:j] + row[j+1:] for r, row in enumerate(a) if r != i]
    return (-1)**(i+j) * (b*(f*l-g*k) + c*(g*h-e*l) + d*(e*k-f*h))


def top(c0, c1):
    """Bisect the upper positive-definite ray and use a cofactor vector."""
    global MAX_RESIDUAL
    def pencil(x):
        return [[x*c0[i][j]-c1[i][j] for j in I] for i in I]
    lo, hi = D(-2), D(2)
    assert positive(c0) and not positive(pencil(lo)) and positive(pencil(hi))
    for _ in range(145):
        mid = (lo+hi)/2
        if positive(pencil(mid)):
            hi = mid
        else:
            lo = mid
    a = pencil(hi)
    k = max(I, key=lambda j: abs(minor(a, j, j)))
    col = [minor(a, k, j) for j in I]
    v = [x / max(map(abs, col)) for x in col]
    residual = max(abs(sum(row[j]*v[j] for j in I)) for row in a)
    relative = residual / max(abs(x) for row in c0 for x in row)
    assert relative < D("1e-32")
    MAX_RESIDUAL = max(MAX_RESIDUAL, relative)
    return v


def energies(c, v):
    q = [sum(v[i]*m[i][j]*v[j] for i in I for j in I) for m in c]
    return [(x/y).ln() if min(x,y) > 0 else None for x,y in zip(q, q[1:])]


def estimate(bins, op):
    conv = D if op == "decimal" else float
    rows = [left_sum([[conv(x) for x in b] for b in group]) for group in bins]
    n = sum(len(g) for g in bins)*100
    total = left_sum(rows)
    c = [centered(total, n, op)]
    for group, row in zip(bins, rows):
        c.append(centered([x-y for x,y in zip(total,row)], n-len(group)*100, op))
    fallback = any(not positive(m[0]) for m in c)
    vec = [[D(0)]*3+[D(1)] if fallback else top(m[0],m[1]) for m in c]
    values = [energies(m,v) for m,v in zip(c, vec)]
    usable = {}
    for t, (x,*jack) in enumerate(zip(*values)):
        if x is None or None in jack:
            continue
        b = len(jack)
        mean = sum(jack)/b
        sigma = (sum((v-mean)**2 for v in jack)*(b-1)/b).sqrt()
        if not t or sigma <= D("0.1"):
            usable[t] = (x, sigma)
    return usable, c[0], vec[0], fallback


def compare(evidence, key, sample):
    first = (evidence / (key+".txt")).read_text().splitlines()[2].split("|")
    second = (evidence / (key.replace("-", "-second-", 1)+".txt")).read_text()
    assert first[0].split()[:2] == ["G", "0"]
    results = {op:estimate(sample, op) for op in OPS}
    assert not any(r[3] for r in results.values())
    hybrid = energies(results["reciprocal"][1], results["divide"][2])
    for line in second.splitlines():
        row = line.split()
        if row[0] != "CLASS" or row[2:4] != ["G","0"]:
            continue
        star, t = int(row[1]), int(row[4])
        assert int(first[2].split()[star-2]) == t
        chosen = [max(i for i in r[0] if i <= star) for r in results.values()]
        print(key, star, t, *chosen, end=" ")
        items = [r[0][s] for r,s in zip(results.values(), chosen)]
        (ref, se), (d, ds), (m, ms) = items
        print(f"{ref:.16f}", f"{se:.16f}", end=" ")
        a, b = D(row[5]), D(row[6])
        if t < len(first[1].split()):
            p, q = map(D, first[1].split()[t].rstrip(")").split("("))
            print(f"{abs(d-p):.6e}",f"{abs(ds-q):.6e}",f"{abs(p-ref)/abs(ref):.6e}",end=" ")
        else:
            print("NA NA NA", end=" ")
        print(f"{abs(m-a):.6e}", f"{abs(ms-b):.6e}", f"{abs(a-ref)/abs(ref):.6e}",
              f"{abs(m-d):.6e}", f"{abs(m-hybrid[t]):.6e}",f"{abs(d-ref)/abs(ref):.6e}")


def main(root, evidence):
    assert __debug__
    digests = {s.split()[1]: s.split()[0] for s in
               (evidence/"streams.sha256").read_text().splitlines()}
    counts = {}
    for point in "de":
        for line in (evidence/f"S1-{point}.bins.txt").read_text().splitlines():
            counts[line.split(":")[0]] = int(line.split()[1])
    streams = {}
    for point, ids in (("d",[5,14,15,21,22,23,24]), ("e",[6,7,16,17,25,26,27,28])):
        for suffix in ids:
            seed = 9270000000 + suffix
            name = f"n27{point}-{seed}-disp.tsv"
            streams[point,suffix] = groups(root, name, digests[name], counts[name], seed)
    assert len(streams) == len(digests) == len(counts)
    print("key star t ref_t div_t mul_t ref ref_se div_prod div_se_prod prod_rel mul_second mul_se_second second_rel spread pencil div_rel")
    for p in "de":
        for label, start, stop in (("",0,30), ("desktop",0,10), ("laptop",10,20), ("macmini",20,30)):
            sample = [g for (k,s),stream in streams.items() if p==k and start <= s < stop for g in stream]
            key = f"S3-{p}-{label}" if label else ("S1-d" if p=="d" else "S1-e-t2345")
            compare(evidence, key, sample)
    print("max_relative_residual", f"{MAX_RESIDUAL:.5e}")


if __name__ == "__main__":
    main(*map(Path, argv[1:]))
