#!/usr/bin/env python3
"""Manufactured complex center rows and direct exact pair oracle for N41F9."""
import argparse
import ctypes as ct
import itertools as it
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import cap2_center_pair_preflight as pf
from cap2_center_pair_gpu_pilot import HostMap, Residue, csr, load_kernel, pair_sector

PRIME = 2147483647
CAP = 512 * 1024**2
GROUPS = {0: (0, 1), 2: (2, 3)}
MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
AXES = {"Z": ("G",), "U": ("Wy",) * 3, "V": ("Wy",) * 3 + ("G",),
        "U0": ("W0",), "V0": ("W0", "G")}
CLEAR = {"M": 3*5**4, "Z": 3**2*5**7, "U": 3**2*5**5,
         "V": 3**2*5**4, "U0": 3**2*5**3, "V0": 3**2*5**2}
ZERO = (0, 0)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def multiply(a, b):
    return a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0]


def product(values):
    result = (1, 0)
    for value in values:
        result = multiply(result, value)
    return result


def r(x, m):
    return x % m - m//2


def weight(i):
    return i - 1


def fixture(zero_g, activate_mean=False):
    h, ph = [], []
    for center in range(4):
        hrow, phrow = {}, {}
        for flat, indices in enumerate(it.product(range(3), repeat=4)):
            if sum(map(weight, indices)) != 0 or (center >= 2 and indices == (1,)*4):
                continue
            hrow[indices] = (r(5*flat + 1 + 2*center, 7), r(3*flat + 4 + center, 5))
        for flat, indices in enumerate(it.product(range(2), range(3))):
            if indices[1] == 1:
                phrow[indices] = (r(4*flat + 3 + center, 5), r(3*flat + 2 + 2*center, 5))
        h.append(hrow)
        ph.append(phrow)
    maps = {}
    for name, n, seed in (("Wy", 3, 1), ("G", 3, 2), ("W0", 2, 3)):
        table = {}
        for i, j in it.product(range(n), repeat=2):
            if (name != "W0" and weight(i) + weight(j) != 0) or (name == "G" and zero_g):
                continue
            a, b = min(i, j), max(i, j)
            value = (r(2*a + 3*b + seed, 5), r(3*a + 4*b + 2*seed + 1, 5))
            if value != ZERO:
                table[i, j] = value
        maps[name] = table
    for name, seed in (("my", 4), ("mg", 5)):
        maps[name] = {1: (r(3 + seed, 5), r(4 + 2*seed, 5))}
    if activate_mean:
        maps["my"][1] = (1, -2)
        if not zero_g:
            maps["G"][1, 1] = (-2, 1)
    return h, ph, maps


def direct_oracle(zero_g, activate_mean=False):
    # Evaluate each term in the original H/PH coordinates, with exact
    # Gaussian integer numerators and fixed rational denominators.
    h, ph, maps = fixture(zero_g, activate_mean)
    my, mg = maps["my"], maps["mg"]

    def lookup(name, key):
        return maps[name].get(key, ZERO)

    def h_pair(moment, x, y):
        yw = [lookup("Wy", (a, b)) for a, b in zip(x[:3], y[:3])]
        if moment == "Z":
            mean = [lookup("my", a) for a in (*x[:3], *y[:3])]
            return product((*mean, lookup("G", (x[3], y[3]))))
        if moment == "U":
            return product((*yw, mg.get(x[3], ZERO), mg.get(y[3], ZERO)))
        return product((*yw, lookup("G", (x[3], y[3]))))

    def ph_pair(moment, x, y):
        w = lookup("W0", (x[0], y[0]))
        if moment == "U0":
            return product((w, mg.get(x[1], ZERO), mg.get(y[1], ZERO)))
        return multiply(w, lookup("G", (x[1], y[1])))

    def result(moment, color, i, j, value):
        return [moment, color, i, j, str(Fraction(value[0], CLEAR[moment])),
                str(Fraction(value[1], CLEAR[moment]))]

    values = []
    for color, group in GROUPS.items():
        for i in group:
            total = ZERO
            for x, value in h[i].items():
                total = add(total, product((value, my.get(x[0], ZERO), my.get(x[1], ZERO),
                                            my.get(x[2], ZERO), mg.get(x[3], ZERO))))
            if color:
                pf.require(total == ZERO, "toy R2 mean")
            values.append(result("M", color, i, -1, total))
    for moment in MOMENTS[1:]:
        tensors = ph if moment.endswith("0") else h
        weight_product = ph_pair if moment.endswith("0") else h_pair
        for color, group in GROUPS.items():
            for i, j in it.product(group, repeat=2):
                total = ZERO
                for x, a in tensors[i].items():
                    for y, b in tensors[j].items():
                        total = add(total, product((a, b, weight_product(moment, x, y))))
                if zero_g and moment in ("Z", "V", "V0"):
                    pf.require(total == ZERO, "zero G oracle")
                values.append(result(moment, color, i, j, total))
    return values


def flat_index(indices, names):
    result = 0
    for i, name in zip(indices, names):
        result = result * (2 if name == "W0" else 3) + i
    return result


def toy_rows(h, ph, maps):
    rows = defaultdict(lambda: defaultdict(dict))

    def insert(moment, charge, center, indices, value):
        row = rows[moment, charge][center]
        flat = flat_index(indices, AXES[moment])
        row[flat] = tuple(v % PRIME for v in add(row.get(flat, ZERO), value))

    my, mg = maps["my"], maps["mg"]
    for center in range(4):
        for indices, value in h[center].items():
            if value == ZERO:
                continue
            a, b, c, d = indices
            charge = tuple(map(weight, indices))
            insert("V", charge, center, indices, value)
            if d in mg:
                insert("U", charge[:3], center, indices[:3], multiply(value, mg[d]))
            if a in my and b in my and c in my:
                insert("Z", (), center, (d,), product((value, my[a], my[b], my[c])))
        for indices, value in ph[center].items():
            if value == ZERO:
                continue
            nu, d = indices
            insert("V0", (), center, indices, value)
            if d in mg:
                insert("U0", (), center, (nu,), multiply(value, mg[d]))
    return rows


def toy_axes(moment, charge, wrong):
    if moment in ("U", "V"):
        qlist = charge
    elif moment == "V0":
        qlist = (0, 0)
    else:
        qlist = (0,)
    axes = []
    for name, q in zip(AXES[moment], qlist):
        if name == "W0":
            axes.append((name, 2, (0, 1), (0, 1)))
        else:
            axes.append((name, 3, (q+1,), (q+1 if wrong else 1-q,)))
    return axes


def toy_gpu(kernel, zero_g, wrong=False, activate_mean=False):
    h, ph, raw_maps = fixture(zero_g, activate_mean)
    rows = toy_rows(h, ph, raw_maps)
    maps = {name: {key: tuple(v % PRIME for v in value) for key, value in table.items()}
            for name, table in raw_maps.items()}
    values = {}
    skipped = 0
    for color, group in GROUPS.items():
        for center in group:
            total = ZERO
            for flat, value in rows["Z", ()].get(center, {}).items():
                total = add(total, multiply(value, maps["mg"][flat]))
            values["M", color, center, -1] = tuple(v % PRIME for v in total)
    for moment in MOMENTS[1:]:
        if moment in ("V", "U"):
            charges = [q for q in it.product((-1, 0, 1), repeat=len(AXES[moment])) if sum(q) == 0]
        else:
            charges = [()]
        for color, group in GROUPS.items():
            for i, j in it.product(group, repeat=2):
                values[moment, color, i, j] = ZERO
            for charge in charges:
                opposite = tuple(-q for q in charge)
                right = rows[moment, charge]
                left = right if wrong else rows[moment, opposite]
                left_rows = [i for i in group if i in left]
                right_rows = [i for i in group if i in right]
                support = sorted({flat for i in left_rows for flat in left[i]})
                axes = toy_axes(moment, charge, wrong)
                nnz = [sum((i, j) in maps[name] for i in target for j in source)
                       for name, _, source, target in axes]
                if not left_rows or not right_rows or not support:
                    skipped += 1
                    continue
                sector = {"moment": moment, "R": color, "right_charge": list(charge),
                          "left_rows": left_rows, "right_rows": right_rows,
                          "left_flat_support": support, "axis_nnz": nnz,
                          "sector_dimension": math.prod(len(source) for _, _, source, _ in axes)}
                # In the deliberately incorrect mode use same-charge left rows
                # and target coordinates. The opposite-charge Gram entries are
                # then suppressed. Invoke even its zero-nnz CSR maps.
                supplied = {(moment, charge): right, (moment, opposite): left}
                result, _ = pair_sector(kernel, PRIME, sector, supplied, maps, axes, CAP)
                for i, a in enumerate(left_rows):
                    for j, b in enumerate(right_rows):
                        z = result[i*len(right_rows)+j]
                        key = moment, color, a, b
                        values[key] = tuple(v % PRIME for v in add(values[key], (z.re, z.im)))
    pf.require(skipped > 0, "toy empty sectors were not encountered")
    return values, skipped


def expected_mod(rows):
    result = {}
    for moment, r, i, j, re, im in rows:
        # Convert the exact rational oracle back to cleared numerators.
        scaled = [Fraction(value) * CLEAR[moment] for value in (re, im)]
        pf.require(all(value.denominator == 1 for value in scaled), "oracle clearing")
        result[moment, r, i, j] = tuple(int(value) % PRIME for value in scaled)
    return result


def abi_controls(kernel):
    descriptor, backing = csr({(0, 0): (2, 3)}, (0,), (0,))
    maps = (HostMap * 1)(descriptor)
    shape = (ct.c_size_t * 1)(1)
    selected = (ct.c_uint32 * 1)(0)
    left = (Residue * 1)(Residue(1, 2))
    right = (Residue * 1)(Residue(3, 4))
    out = (Residue * 1)()

    def call(p=PRIME, dims=shape, gather=selected, cap=CAP, gram=maps):
        return kernel(p, 1, 1, 1, dims, gram, 1, gather, left, right, out, cap)

    pf.require(call() == 0, "one-dimensional complex bilinear control")
    pf.require((out[0].re, out[0].im) == tuple(v % PRIME for v in product(((1, 2), (2, 3), (3, 4)))),
               "plain transpose (bilinear) check")
    for name, status in (("bad-prime", call(p=9)),
                         ("bad-shape", call(dims=(ct.c_size_t * 1)(0))),
                         ("bad-gather", call(gather=(ct.c_uint32 * 1)(1))),
                         ("short-cap", call(cap=1)),
                         ("null-map", call(gram=None))):
        pf.require(status == 2, "invalid ABI control: " + name)
    return ["bilinear", "bad-prime", "bad-shape", "bad-gather", "short-cap", "null-map"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(required=True, dest="mode")
    oracle = sub.add_parser("oracle")
    oracle.add_argument("output", type=Path)
    gpu = sub.add_parser("gpu")
    gpu.add_argument("oracle", type=Path)
    gpu.add_argument("oracle_sha256")
    gpu.add_argument("library", type=Path)
    gpu.add_argument("library_sha256")
    gpu.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.mode == "oracle":
        pf.write(args.output, {"toy": direct_oracle(False), "toy-zero-G": direct_oracle(True),
                               "toy-nonzero-mean": direct_oracle(False, True)})
        return

    expected = pf.sealed_json(args.oracle, args.oracle_sha256)
    pf.require(pf.digest(args.library) == args.library_sha256, "synthetic library seal")
    kernel = load_kernel(args.library)
    receipt = {}
    for fixture_name, zero_g, activate_mean in (("toy", False, False), ("toy-zero-G", True, False),
                                                 ("toy-nonzero-mean", False, True)):
        values, skipped = toy_gpu(kernel, zero_g, activate_mean=activate_mean)
        target = expected_mod(expected[fixture_name])
        pf.require(len(values) == len(target) == 44 and values == target, "toy direct oracle mismatch")
        if activate_mean:
            for moment in ("M", "Z"):
                pf.require(any(key[0] == moment and key[1] == 0 and value != ZERO
                               for key, value in values.items()), "inactive nonzero-mean control")
        receipt[fixture_name] = {"entries": len(values), "skipped_empty_sectors": skipped}
    wrong, _ = toy_gpu(kernel, False, wrong=True)
    correct = expected_mod(expected["toy"])
    differing = [key for key, value in wrong.items() if value != correct[key]]
    pf.require(any(key[0] == "V" for key in differing), "toy fails to distinguish same-charge pairing")
    receipt["same_charge_pairing_detected"] = len(differing)
    receipt["abi_controls"] = abi_controls(kernel)
    receipt["prime"] = PRIME
    receipt["oracle_sha256"] = args.oracle_sha256
    receipt["library_sha256"] = args.library_sha256
    pf.write(args.output, receipt)


if __name__ == "__main__":
    main()
