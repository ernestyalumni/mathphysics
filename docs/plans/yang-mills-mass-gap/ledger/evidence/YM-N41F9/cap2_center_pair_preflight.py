#!/usr/bin/env python3
"""Host-only exact generic cap2 center-pair preflight, no moment evaluations."""
import argparse
import csv
import hashlib
import itertools as it
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

F6_SEAL = "c4edd5f2268f5440b949300bf4e30dc10720c27903fc6770344327acec157e29"
E2C_SEAL = "eeb877b1b84c086f0a327867d2577d8e0d27bbd5920328189e97d879ed8e93f4"
BASIS = "N41-E0-averaged-sym-forward"
MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
SHAPES = {"Wy": (14, 14), "G": (285, 285), "W0": (99, 99),
          "my": (14, 1), "mg": (285, 1)}
ARRAYS = ("H", "PH", *SHAPES)
PARTS = ("re_num", "re_den", "im_num", "im_den")
COLORS = tuple(range(0, 13, 2))
MULTIPLICITIES = dict(zip(COLORS, (99, 204, 183, 99, 36, 8, 1)))
BLOCKS = [(a, b, c) for a, c, b in it.product(range(3), repeat=3)]
EXPECTED_SUPPORT = {"raw-H.csv": 80884, "raw-PH.csv": 9596,
                    "center-H.csv": 371459, "center-PH.csv": 23700}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for part in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(part)
    return h.hexdigest()


def unique_dict(pairs):
    result = {}
    for k, v in pairs:
        require(k not in result, f"duplicate JSON key: {k}")
        result[k] = v
    return result


def json_read(path):
    return json.loads(path.read_text(), object_pairs_hook=unique_dict)


def sealed_json(path, expected):
    require(digest(path) == expected, f"manifest digest mismatch: {path.name}")
    return json_read(path)


def integer(text):
    x = int(text)
    require(str(x) == text, "noncanonical integer")
    return x


def rational(n, d):
    n, d = integer(n), integer(d)
    require(d > 0 and math.gcd(n, d) == 1, "noncanonical rational")
    return Fraction(n, d)


def real_nonzero(parts):
    re, im = rational(*parts[:2]), rational(*parts[2:])
    require(re != 0 and im == 0, "unexpected zero or nonreal physical entry")
    return re


def basis(cap):
    return [(n, a, b) for n in range(cap + 1)
            for a, b in it.product(range(n + 1), repeat=2)]


def weight(key):
    return key[1] - key[2]


def channels(a, b):
    return range(abs(a - b), a + b + 1, 2)


def center_basis():
    result = []
    for ns in it.product(range(3), repeat=3):
        for rs in it.product(*(range(0, 2*n + 1, 2) for n in ns)):
            for ell in channels(rs[0], rs[1]):
                for r in channels(ell, rs[2]):
                    result.append(ns + rs + (ell, r, r//2))
    return sorted(result)


def projected_basis():
    result = []
    for ns in it.product(range(3), repeat=3):
        for rs in it.product(*(range(0, 2*n + 1, 2) for n in ns)):
            if rs[2] in channels(rs[0], rs[1]):
                result.append(ns + rs)
    return result


Y, G, P = basis(2), basis(8), projected_basis()
YI = {label: i for i, label in enumerate(Y)}
YC = {w: sum(weight(key) == w for key in Y) for w in range(-2, 3)}
GC = {w: sum(weight(key) == w for key in G) for w in range(-8, 9)}
CENTERS = center_basis()
GROUPS = {r: [i for i, key in enumerate(CENTERS) if key[-2] == r] for r in COLORS}


def decode(kind, flat):
    if kind == "H":
        require(0 <= flat < 14**3*285, "H index out of range")
        t, d = divmod(flat, 285)
        a_b, c = divmod(t, 14)
        a, b = divmod(a_b, 14)
        ys = (Y[a], Y[b], Y[c])
        charge = tuple(weight(key) for key in (*ys, G[d]))
        require(sum(charge) == 0, "nonzero total output H charge")
        return (a, b, c, d), tuple(key[0] for key in ys), charge
    require(0 <= flat < 99*285, "PH index out of range")
    a, d = divmod(flat, 285)
    require(weight(G[d]) == 0, "nonzero compact shared charge")
    return (a, d), P[a][:3], ()


def check_manifests(f6, e2):
    mf = sealed_json(f6/"manifest.json", F6_SEAL)
    me = sealed_json(e2/"manifest.json", E2C_SEAL)
    fields = {"basis": BASIS, "pairing": "bilinear", "cap": 2, "shared_cap": 8,
              "y": 14, "g": 285, "projected": 99, "regime": "physical-grid20",
              "projected_labels": list(map(list, P))}
    for field, expected in fields.items():
        require(mf.get(field) == me.get(field) == expected, f"manifest field: {field}")
    require(mf["center_labels"] == list(map(list, CENTERS)), "F6 center order")
    require(mf["multiplicities"] == {str(r): m for r, m in MULTIPLICITIES.items()},
            "F6 center multiplicity")
    require(len(CENTERS) == 630 and sum(len(g)**2 for g in GROUPS.values()) == 96068,
            "expected center pair dimensions")
    require(me["coefficients"] == mf["coefficients"], "grid coefficient mismatch")
    coeffs = [Fraction(item) for item in mf["coefficients"]]
    require(len(coeffs) == 17 and coeffs[0] == 1 and
            all(c >= 0 and 10**20 % c.denominator == 0 for c in coeffs),
            "grid20 convention")
    require(mf["block_order"] == ["".join(map(str, b)) for b in BLOCKS], "F6 block order")
    require(mf["rows"]["raw-row-stats.csv"] == mf["rows"]["center-row-stats.csv"] == 630,
            "F6 raw/center row counts")
    require(me["fixture"] == "rational" and me["subset"] == "12-13-23", "E2c map context")
    for name in ("center-forward.csv", "center-inverse.csv"):
        require(mf["map_rows"][name] == 19045 and digest(f6/name) == mf["map_sha256"][name],
                "F6 center map seal")
    return mf, me


def read_maps(e2, manifest):
    maps, den, norm = {}, {}, {}
    for name, (height, width) in SHAPES.items():
        filename = name + ".csv"
        path = e2/filename
        require(digest(path) == manifest["sha256"][filename], f"local map hash {name}")
        table = {}
        prev = (-1, -1)
        columns = defaultdict(Fraction)
        d = 1
        with path.open(newline="") as stream:
            reader = csv.reader(stream)
            require(tuple(next(reader)) == ("row", "col", *PARTS), f"map header {name}")
            for record in reader:
                require(len(record) == 6, "map field count")
                i, j = map(integer, record[:2])
                require(0 <= i < height and 0 <= j < width and prev < (i, j), "map order/index")
                x = real_nonzero(record[2:])
                if name in ("Wy", "G"):
                    labels = Y if name == "Wy" else G
                    require(weight(labels[i]) + weight(labels[j]) == 0, "Gram charge")
                elif name in ("my", "mg"):
                    labels = Y if name == "my" else G
                    require(j == 0 and weight(labels[i]) == 0, "mean charge/index")
                table[i, j] = x
                prev = i, j
                d = math.lcm(d, x.denominator)
                columns[j] += abs(x)
        require(len(table) == manifest["nonzero_rows"][filename], f"map count {name}")
        if name in ("Wy", "G", "W0"):
            require(all(table.get((j, i)) == x for (i, j), x in table.items()), "Gram symmetry")
            norm[name] = max(columns.values(), default=Fraction(0))
        else:
            norm[name] = max(map(abs, table.values()), default=Fraction(0))
        den[name], maps[name] = d, table
    return maps, den, norm


def expected_raw(ns):
    a, b, c = ns
    pa = list(it.product(range(a+1), repeat=2))
    pb = list(it.product(range(b+1), repeat=2))
    pc = list(it.product(range(c+1), repeat=2))
    for aa, cc, bb in it.product(pa, pc, pb):
        if sum(i-j for i, j in (aa, bb, cc)) == 0:
            ia, ib, ic = (YI[(n, *pair)] for n, pair in zip(ns, (aa, bb, cc)))
            yield (*aa, *cc, *bb, (ia*14+ib)*14+ic)


def read_stats(block_dir, ns):
    raw_expected = list(expected_raw(ns))
    raw_counts, center_counts = {}, {}
    with (block_dir/"raw-row-stats.csv").open(newline="") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == ("a_p","a_q","c_p","c_q","b_p","b_q",
                "ancestor_flat","partial_nonzeros","H_nonzeros","PH_nonzeros"), "raw stats header")
        for expected, record in zip(raw_expected, reader, strict=True):
            ints = tuple(map(integer, record))
            require(len(ints) == 10 and ints[:7] == expected and min(ints[7:]) >= 0,
                    "raw stats row")
            raw_counts[ints[6]] = ints[-2:]
    center_expected = [i for i, key in enumerate(CENTERS) if key[:3] == ns]
    with (block_dir/"center-row-stats.csv").open(newline="") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == ("center_flat", "H_nonzeros", "PH_nonzeros"),
                "center stats header")
        for expected, record in zip(center_expected, reader, strict=True):
            ints = tuple(map(integer, record))
            require(len(ints) == 3 and ints[0] == expected and min(ints[1:]) >= 0,
                    "center stats row")
            center_counts[ints[0]] = ints[1:]
    require(len(raw_counts) == len(center_counts), "zero/center row count")
    return raw_counts, center_counts


class Support:
    def __init__(self, maps):
        self.entries = defaultdict(lambda: [set(), set()])
        self.my = {i for i, j in maps["my"]}
        self.mg = {i for i, j in maps["mg"]}

    def add(self, moment, r, charge, row, feature):
        rows, columns = self.entries[moment, r, charge]
        rows.add(row)
        columns.add(feature)

    def from_center(self, kind, row, flat, indices, charge):
        r = CENTERS[row][-2]
        if kind == "H":
            a, b, c, d = indices
            self.add("V", r, charge, row, flat)
            if d in self.mg:
                self.add("U", r, charge[:3], row, flat//285)
            if a in self.my and b in self.my and c in self.my:
                self.add("Z", r, (), row, d)
        else:
            nu, d = indices
            self.add("V0", r, (), row, flat)
            if d in self.mg:
                self.add("U0", r, (), row, nu)


def scan_tensor(path, kind, source, counts, ns, row_norms, denominators, support):
    expected_header = (("ancestor_flat" if source == "raw" else "center_flat"), *("flat", *PARTS))
    rank = {key: i for i, key in enumerate(counts)}
    seen = defaultdict(int)
    preceding = (-1, -1)
    size_index = 0 if kind == "H" else 1
    with path.open(newline="") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == expected_header, f"tensor header {path.name}")
        for record in reader:
            require(len(record) == 6, f"tensor field count {path.name}")
            row, flat = map(integer, record[:2])
            require(row in rank and preceding < (rank[row], flat), "tensor key/order")
            preceding = rank[row], flat
            x = real_nonzero(record[2:])
            coord, labels, charge = decode(kind, flat)
            require(labels == ns, "output original rim labels")
            seen[row] += 1
            if source == "center":
                row_norms[kind][row] += abs(x)
                denominators[kind] = math.lcm(denominators[kind], x.denominator)
                support.from_center(kind, row, flat, coord, charge)
    require(all(seen[row] == pair[size_index] for row, pair in counts.items()), "tensor row stats")
    return sum(seen.values())


def scan_blocks(f6, mf, maps):
    row_norms = {kind: [Fraction(0)]*630 for kind in ("H", "PH")}
    den = {"H": 1, "PH": 1}
    support = Support(maps)
    totals = defaultdict(int)
    for ns in BLOCKS:
        block = "".join(map(str, ns))
        directory = f6/block
        local = sealed_json(directory/"manifest.json", mf["block_manifests"][block])
        require(local["rim_labels"] == list(ns), "block labels")
        names = (*EXPECTED_SUPPORT, "raw-row-stats.csv", "center-row-stats.csv")
        require(set(local["sha256"]) == set(names) == set(local["rows"]), "block file inventory")
        for name in names:
            require(digest(directory/name) == local["sha256"][name], "F6 file seal")
        raw_counts, center_counts = read_stats(directory, ns)
        require(len(raw_counts) == local["rows"]["raw-row-stats.csv"]
                and len(center_counts) == local["rows"]["center-row-stats.csv"], "block stats counts")
        for source, counts in (("raw", raw_counts), ("center", center_counts)):
            for kind in ("H", "PH"):
                name = f"{source}-{kind}.csv"
                actual = scan_tensor(directory/name, kind, source, counts, ns, row_norms, den, support)
                require(actual == local["rows"][name], "block tensor count")
                totals[name] += actual
    require(dict(totals) == EXPECTED_SUPPORT, "F6 aggregate support")
    require(all(mf["rows"][k] == v for k, v in totals.items()), "global support")
    return den, {kind: max(rows) for kind, rows in row_norms.items()}, dict(totals), support


def moment_products(values):
    h, ph, w, g, w0, my, mg = (values[name] for name in ARRAYS)
    return {
        "M": h*my**3*mg,
        "Z": h**2*my**6*g,
        "U": h**2*mg**2*w**3,
        "V": h**2*w**3*g,
        "U0": ph**2*mg**2*w0,
        "V0": ph**2*w0*g,
    }


def prime_31(p):
    if p < 3 or p % 2 == 0:
        return False
    for divisor in range(3, math.isqrt(p)+1, 2):
        if p % divisor == 0:
            return False
    return True


def budget(den, norm):
    input_lcm = math.lcm(*den.values())
    clears = moment_products(den)
    clearing = math.lcm(*clears.values())
    bounds = moment_products(norm)
    b = math.ceil(clearing*max(bounds.values()))
    modulus, primes = 1, []
    for p in range(2**31-1, 2**30, -2):
        if math.gcd(p, input_lcm) != 1 or math.gcd(p, clearing) != 1 or not prime_31(p):
            continue
        primes.append(p)
        modulus *= p
        if modulus > 2*b:
            break
    require(primes and modulus > 2*b, "insufficient exact CRT product")
    def strings(data):
        return {name: str(value) for name, value in data.items()}
    return {"input_denominators": strings(den), "input_denominator_lcm": str(input_lcm),
            "scalar_clearings": strings(clears), "scalar_lcm_clearing": str(clearing),
            "raw_component_bounds": strings(bounds), "row_component_norms": strings(norm),
            "scaled_component_bound": str(b), "primes": primes, "prime_product": str(modulus),
            "strict_crt_margin": str(modulus-2*b)}


def sample_keys():
    result = {}
    for r, group in GROUPS.items():
        first, last = group[0], group[-1]
        selected = {(first, first), (last, last), (first, last)}
        for same in (False, True):
            pair = next(((i, j) for i, j in it.combinations(group, 2)
                         if (CENTERS[i][:3] == CENTERS[j][:3]) == same), None)
            if pair is not None:
                selected.add(pair)
        result[str(r)] = sorted(selected)
    require(sum(map(len, result.values())) == 31, "independent sample count")
    return result


def plan(support, maps, preflight, sample):
    # Sparse supports are structural, never determined by a modular residue.
    local_nnz = {}
    for name, labels, charges in (("Wy", Y, YC), ("G", G, GC)):
        for q in charges:
            local_nnz[name, q] = sum(weight(labels[j]) == q for i, j in maps[name])
    def steps(moment, charge):
        if moment == "V":
            dims = [YC[q] for q in charge[:3]] + [GC[charge[-1]]]
            counts = [local_nnz["Wy", q] for q in charge[:3]] + [local_nnz["G", charge[-1]]]
        elif moment == "U":
            dims = [YC[q] for q in charge]
            counts = [local_nnz["Wy", q] for q in charge]
        elif moment == "Z":
            dims, counts = [GC[0]], [local_nnz["G", 0]]
        elif moment == "U0":
            dims, counts = [len(P)], [len(maps["W0"])]
        else:
            dims, counts = [len(P), GC[0]], [len(maps["W0"]), local_nnz["G", 0]]
        return dims, counts
    entries = []
    for moment in MOMENTS[1:]:
        if moment == "V":
            charges = [(*q, -sum(q)) for q in it.product(range(-2, 3), repeat=3)]
        elif moment == "U":
            charges = [q for q in it.product(range(-2, 3), repeat=3) if sum(q) == 0]
        else:
            charges = [()]
        for r in COLORS:
            for charge in charges:
                right_rows, _ = support.entries[moment, r, charge]
                left_rows, left_support = support.entries[moment, r, tuple(-q for q in charge)]
                nr, nl, k = len(right_rows), len(left_rows), len(left_support)
                dims, counts = steps(moment, charge)
                sector_dim = math.prod(dims)
                require(k <= sector_dim, "left support exceeds charge dimension")
                skip = not (nr and nl and k and all(counts))
                padded = lambda n: 16*((n+15)//16)
                axis_ops = 0 if skip else sum(nr*sector_dim//d*c for d, c in zip(dims, counts))
                entries.append({"moment": moment, "R": r, "right_charge": list(charge),
                                "right_rows": sorted(right_rows), "left_rows": sorted(left_rows),
                                "left_flat_support": sorted(left_support), "sector_dimension": sector_dim,
                                "axis_nnz": counts, "axis_complex_products": axis_ops,
                                "gemm_complex_products": 0 if skip else nr*nl*k,
                                "padded_gemm_complex_products": 0 if skip else padded(nr)*padded(nl)*padded(k),
                                "skip_structurally_zero": skip})
    slots = 99 + 5*96068
    return {"first_prime": preflight["primes"][0], "logical_entries": slots,
            "raw_bytes_per_prime": 8*slots, "raw_bytes_all_primes": 8*slots*len(preflight["primes"]),
            "sample_upper_keys": sample, "explicit_device_cap": 512*1024**2,
            "conservative_explicit_device_bytes": 65921120,
            "axis_complex_products_upper": sum(row["axis_complex_products"] for row in entries),
            "gemm_complex_products": sum(row["gemm_complex_products"] for row in entries),
            "padded_gemm_complex_products": sum(row["padded_gemm_complex_products"] for row in entries),
            "sectors": entries}


def write(path, value):
    with path.open("x") as stream:
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("f6", type=Path)
    parser.add_argument("e2c", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    mf, me = check_manifests(args.f6, args.e2c)
    maps, md, mn = read_maps(args.e2c, me)
    den, norm, counts, support = scan_blocks(args.f6, mf, maps)
    den.update(md)
    norm.update(mn)
    sample = sample_keys()
    result = budget(den, norm)
    result.update({"F6_manifest_sha256": F6_SEAL, "E2c_manifest_sha256": E2C_SEAL,
                   "charge_support_counts": counts,
                   "sample_pairs_per_R": {r: len(rows) for r, rows in sample.items()},
                   "mean_rows": 99, "sample_pair_rows": 155})
    pilot = plan(support, maps, result, sample)
    args.output.mkdir(exist_ok=False)
    write(args.output/"preflight.json", result)
    write(args.output/"pilot-plan.json", pilot)
    print(f"verified sealed input and generic CRT bound, {len(result['primes'])} primes; no moment evaluation")


if __name__ == "__main__":
    main()
