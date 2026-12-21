"""Source-only registration for the complete F9 unscaled real pair inventory."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import re
from contextlib import ExitStack
from fractions import Fraction
from pathlib import Path

import numpy as np

BUDGET = "0758f91571626f986d140284283c01a149a9c5eb5e5875773cc5f4f9aa59b9c2"
MAP = "848b7c729a86d126f9aa0f5010ded7e4928a12c87d856f0d72f36b77a00d7d89"
MEANS = "bf620534b3c0e09a0138feff2f0cee96a55d411c273f7b0d370ff9a9f4972846"
SAMPLES = "78b430c76532e03060207629de77b230a7f879ad5f35f2a4b414f2f4f47cb58e"
NAMES = ("M", "Z", "U", "V", "U0", "V0")
CENTER = ("n1", "n2", "n3", "r1", "r2", "r3", "ell", "R", "A")
KEY = ("j1", "j2", "j3", "R1", "R2", "R3")
PAIR = tuple(side + k for side in ("l_", "r_") for k in CENTER)
PARTS = ("re_num", "re_den", "im_num", "im_den")
COUNTS = (99, 204, 183, 99, 36, 8, 1)
WIDTH = 96068
SLOTS = 99 + 5 * WIDTH
STRIPE = 1024


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(1024 * 1024):
            checksum.update(chunk)
    return checksum.hexdigest()


def sealed(path, expected):
    require(re.fullmatch(r"[0-9a-f]{64}", expected) and digest(path) == expected,
            f"SHA-256 mismatch: {path.name}")


def rows(path, header):
    with path.open(newline="") as stream:
        reader = csv.reader(stream, strict=True)
        require(tuple(next(reader)) == header, f"header mismatch: {path.name}")
        for row in reader:
            require(len(row) == len(header), "CSV row width")
            yield row


def channels(a, b):
    return range(abs(a-b), a+b+1, 2)


def labels(cap):
    for ns in itertools.product(range(cap+1), repeat=3):
        for rs in itertools.product(*(range(0, 2*n+1, 2) for n in ns)):
            yield ns + rs


class Layout:
    def __init__(self):
        centers = [k + (ell, r, r//2) for k in labels(2)
                   for ell in channels(k[3], k[4]) for r in channels(ell, k[5])]
        self.groups = [[k for k in centers if k[-2] == r] for r in range(0, 13, 2)]
        require(tuple(map(len, self.groups)) == COUNTS, "center multiplicities")
        self.targets = [k for k in labels(4) if k[5] in channels(k[3], k[4])]
        self.target_id = {k: i for i, k in enumerate(self.targets)}
        self.mean_targets = [self.target_id[k[:6]] for k in self.groups[0]]
        self.pairs = [pair for group in self.groups for pair in itertools.product(group, repeat=2)]
        self.pair_id = {k: i for i, k in enumerate(self.pairs)}
        require(len(self.target_id) == 1359 and len(self.pair_id) == WIDTH
                and len(set(self.mean_targets)) == 99, "layout dimensions")


def rational(num, den):
    a, b = int(num), int(den)
    require(b > 0 and math.gcd(a, b) == 1, "noncanonical rational")
    return Fraction(a, b)


def component(fields):
    require(fields[-2:] == ["0", "1"], "nonreal sample")
    return rational(*fields[:2])


def sample_table(directory, layout):
    mean_path, pair_path = directory/"reduced-mean.csv", directory/"sample-pairs.csv"
    sealed(mean_path, MEANS)
    sealed(pair_path, SAMPLES)
    table = {}
    for i, row in enumerate(rows(mean_path, CENTER + PARTS)):
        require(tuple(map(int, row[:9])) == layout.groups[0][i], "mean key mismatch")
        table[i] = component(row[9:])
    require(len(table) == 99, "missing mean")
    for row in rows(pair_path, ("moment",) + PAIR + PARTS):
        moment = NAMES[1:].index(row[0])
        left, right = tuple(map(int, row[1:10])), tuple(map(int, row[10:19]))
        value = component(row[19:])
        for pair in {(left, right), (right, left)}:
            index = 99 + moment * WIDTH + layout.pair_id[pair]
            require(index not in table, "duplicate sample")
            table[index] = value
    require(len(table) == 344, "sample plus reversal coverage")
    return table


class SparseMap:
    def __init__(self, source, target, coefficient_id, coefficients, nout):
        order = np.argsort(target, kind="stable")
        self.source = source[order]
        self.coefficient_id = coefficient_id[order]
        sorted_target = target[order]
        self.start = np.flatnonzero(np.r_[True, sorted_target[1:] != sorted_target[:-1]])
        self.target = sorted_target[self.start]
        self.coefficients = coefficients
        self.nout = nout

    def apply(self, raw, prime):
        # Each product fits in int64. Reduce BEFORE each target's grouped sum.
        residues = np.array([mod_fraction(x, prime) for x in self.coefficients], dtype=np.int64)
        factors = residues[self.coefficient_id]
        result = np.zeros((len(raw), self.nout), dtype=np.int64)
        for i, vector in enumerate(raw):
            products = (factors * vector[self.source]) % prime
            result[i, self.target] = np.add.reduceat(products, self.start) % prime
        return result


def load_map(path, layout, budget):
    sealed(path, MAP)
    size = 678690
    source, target, coef = (np.empty(size, dtype=np.int32) for _ in range(3))
    cache = {}
    count, nonempty, prev = 0, 0, (-1, -1)
    for row in rows(path, PAIR + KEY + ("num", "den")):
        left, right = tuple(map(int, row[:9])), tuple(map(int, row[9:18]))
        pair = layout.pair_id[left, right]
        output = layout.target_id[tuple(map(int, row[18:24]))]
        require(count < size and (pair, output) > prev, "sparse map order or extent")
        nonempty += pair != prev[0]
        prev = (pair, output)
        key = (int(row[24]), int(row[25]))
        if key not in cache:
            require(key[0] and key[1] > 0 and math.gcd(*key) == 1, "invalid weight")
            cache[key] = len(cache)
        source[count], target[count], coef[count] = pair, output, cache[key]
        count += 1
    require((count, nonempty) == (size, 84312), "sparse support mismatch")
    coefficients = [Fraction(*key) for key in cache]
    require(math.lcm(*(x.denominator for x in coefficients)) == int(budget["map_denominator_lcm"]),
            "map clearing mismatch")
    return SparseMap(source, target, coef, coefficients, len(layout.targets))


def mod_fraction(value, prime):
    return value.numerator * pow(value.denominator, -1, prime) % prime


def inspect_raw(words, prime, groups, samples, mean_count=99):
    expected = mean_count + 5 * sum(n*n for n in groups)
    require(words.shape == (expected, 2), "residue table extent")
    require(np.all(words[:, 1] == 0) and np.all(words[:, 0] < prime), "imaginary or out-of-field residue")
    real = words[:, 0]
    offset = mean_count
    for _ in NAMES[1:]:
        for n in groups:
            square = real[offset:offset+n*n].reshape(n, n)
            require(np.array_equal(square, square.T), "asymmetric ordered pair block")
            offset += n*n
    for index, value in samples.items():
        require(real[index] == mod_fraction(value, prime), f"exact sample mismatch at slot {index}")
    return real


def fourier_residues(raw, layout, table, prime):
    # The R=0 center maps to its identical six-label invariant, all other M outputs vanish.
    pairs = raw[99:].reshape(5, WIDTH)
    image = np.zeros((len(layout.targets), 6), dtype=np.int64)
    image[layout.mean_targets, 0] = raw[:99]
    image[:, 1:] = table.apply(pairs, prime).T
    return image.ravel()


class SignedCRT:
    def __init__(self, primes, clearing, bound):
        self.primes = tuple(primes)
        self.modulus = math.prod(primes)
        self.clearing = clearing
        self.bound = bound
        require(clearing > 0 and bound >= 0 and self.modulus > 2*bound
                and len(set(primes)) == len(primes), "insufficient or duplicate CRT inventory")
        self.weights = []
        for p in primes:
            other = self.modulus // p
            require(math.gcd(clearing, p) == 1, "clearing not invertible")
            self.weights.append(other * (pow(other, -1, p) * clearing % p))

    def value(self, residues):
        require(len(residues) == len(self.primes), "incomplete CRT column")
        x = sum(w*r for w, r in zip(self.weights, residues)) % self.modulus
        if 2*x > self.modulus:
            x -= self.modulus
        require(abs(x) <= self.bound, "centered CRT outside registered bound")
        return Fraction(x, self.clearing)


def read_budget(path):
    sealed(path, BUDGET)
    b = json.loads(path.read_text())
    primes = b["combined_inventory"]["primes"]
    bound_r, bound_f = int(b["reduced_scaled_bound"]), int(b["fourier_scaled_bound"])
    require(len(primes) == 54 and primes[0] == 2147483647 and primes[-1] == 2147482481
            and primes == sorted(set(primes), reverse=True) and all(2**30 < p < 2**31 for p in primes)
            and b["reduced_inventory"]["primes"] == primes[:52]
            and b["fourier_inventory"]["primes"] == primes, "incorrect F7c inventory")
    product = math.prod(primes)
    require(product == int(b["combined_inventory"]["prime_product"]) and
            product - 2*max(bound_r, bound_f) == int(b["combined_inventory"]["strict_margin"]),
            "combined inventory margin")
    return b, primes, SignedCRT(primes, int(b["reduced_clearing"]), bound_r), SignedCRT(
        primes, int(b["fourier_clearing"]), bound_f)


def relative_file(directory, relative):
    name = Path(relative)
    require(not name.is_absolute() and ".." not in name.parts, "relative path required")
    path = (directory/name).resolve(strict=True)
    require(path.is_relative_to(directory.resolve()) and path.is_file(), "file outside sealed inventory")
    return path


def read_index(path, seal, batch_seal, primes, budget):
    sealed(path, seal)
    inv = json.loads(path.read_text())
    schema = "N41F9-combined-unscaled-pairs-v1"
    fields = {"schema": schema, "combined_receipt_sha256": BUDGET, "primes": primes,
              "prime_count": 54, "batch_size": 4, "entries_per_prime": SLOTS,
              "raw_bytes_per_prime": 8*SLOTS, "total_raw_bytes": 8*SLOTS*54,
              "pilot_prime": primes[0], "pilot_prime_in_combined": True,
              "projection_map_manifest_sha256": budget["map_manifest_sha256"],
              "F6_manifest_sha256": budget["center_manifest_sha256"],
              "E2c_manifest_sha256": budget["gram_manifest_sha256"],
              "slot_order": "M,R0,center;Z,U,V,U0,V0,R,left_center_flat,right_center_flat",
              "binary_encoding": "little-endian uint32 re,im; unscaled residues"}
    for key in ("reduced_clearing", "fourier_clearing", "reduced_scalar_clearings",
                "reduced_raw_component_bounds", "reduced_scaled_bound", "fourier_scaled_bound"):
        fields[key] = budget[key]
    require(all(inv.get(k) == v for k, v in fields.items()), "production inventory metadata")
    files = []
    batch_hashes = hashlib.sha256()
    for batch, start in enumerate(range(0, len(primes), 4)):
        stop = min(start+4, len(primes))
        bp = relative_file(path.parent, f"batches/{batch:06d}.json")
        content = bp.read_bytes()
        batch_hashes.update(content)
        receipt = json.loads(content)
        require(receipt["schema"] == schema and receipt["inventory_sha256"] == seal
                and (receipt["batch_index"], receipt["start"], receipt["stop"]) == (batch, start, stop)
                and set(receipt["prime_manifest_sha256"]) == {str(i) for i in range(start, stop)},
                "batch manifest scope or coverage")
        for i in range(start, stop):
            prime = primes[i]
            directory = f"primes/{i:06d}-{prime}/"
            manifest = relative_file(path.parent, directory+"manifest.json")
            sealed(manifest, receipt["prime_manifest_sha256"][str(i)])
            meta = json.loads(manifest.read_text())
            fields = {"schema": schema, "inventory_sha256": seal, "index": i, "prime": prime,
                      "entries": SLOTS, "binary_bytes": 8*SLOTS, "means": 99,
                      "zero_means_checked": 531, "pair_entries_per_moment": WIDTH,
                      "transpose_check": True, "imaginary_zero_check": True}
            require(all(meta.get(k) == v for k, v in fields.items()), "prime manifest metadata")
            binary = relative_file(path.parent, directory+"residues.bin")
            require(binary.stat().st_size == 8*SLOTS and binary not in files, "binary extent or reuse")
            sealed(binary, meta["binary_sha256"])
            if i == 0:
                require(meta["binary_sha256"] == inv["pilot_binary_sha256"], "pilot binary mismatch")
            files.append(binary)
    require(batch_hashes.hexdigest() == batch_seal, "fourteen-batch source seal mismatch")
    return files


def reconstruct_reduced(files, crt, layout, sample, budget, output):
    clearings = [int(budget["reduced_scalar_clearings"][n]) for n in NAMES]
    bounds = [Fraction(budget["reduced_raw_component_bounds"][n]) for n in NAMES]
    with ExitStack() as stack:
        streams = [stack.enter_context(path.open("rb")) for path in files]
        mean = csv.writer(stack.enter_context((output/"reduced-mean.csv").open("x", newline="")),
                          lineterminator="\n")
        pair = csv.writer(stack.enter_context((output/"reduced-pairs.csv").open("x", newline="")),
                          lineterminator="\n")
        mean.writerow(CENTER + PARTS)
        pair.writerow(("moment",) + PAIR + PARTS)
        checked = 0
        for first in range(0, SLOTS, STRIPE):
            count = min(STRIPE, SLOTS-first)
            columns = []
            for stream in streams:
                data = stream.read(8*count)
                require(len(data) == 8*count, "short CRT stripe")
                columns.append(np.frombuffer(data, dtype="<u4").reshape(count, 2)[:, 0].tolist())
            for offset, residues in enumerate(zip(*columns)):
                slot = first + offset
                value = crt.value(residues)
                moment = 0 if slot < 99 else 1 + (slot-99)//WIDTH
                require(clearings[moment] % value.denominator == 0 and abs(value) <= bounds[moment],
                        f"moment-specific denominator or range at {slot}")
                if slot in sample:
                    require(value == sample[slot], f"rational sample mismatch at {slot}")
                    checked += 1
                fields = (value.numerator, value.denominator, 0, 1)
                if moment == 0:
                    mean.writerow((*layout.groups[0][slot], *fields))
                else:
                    left, right = layout.pairs[(slot-99) % WIDTH]
                    pair.writerow((NAMES[moment], *left, *right, *fields))
        require(checked == 344 and all(not stream.read(1) for stream in streams),
                "final rational sample or file coverage")


def reconstruct_fourier(per_prime, crt, layout, sample, output):
    nonzero = dict.fromkeys(NAMES, 0)
    means = {target: sample[i] for i, target in enumerate(layout.mean_targets)}
    with output.open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(KEY + ("moment",) + PARTS)
        for first in range(0, len(layout.targets)*6, STRIPE):
            columns = [v[first:first+STRIPE].tolist() for v in per_prime]
            for offset, residues in enumerate(zip(*columns)):
                target, moment = divmod(first+offset, 6)
                value = crt.value(residues)
                if not moment:
                    require(value == means.get(target, 0), "linear Fourier identity or zero padding")
                nonzero[NAMES[moment]] += bool(value)
                writer.writerow((*layout.targets[target], NAMES[moment], value.numerator,
                                 value.denominator, 0, 1))
    return nonzero


def decode(args):
    b, primes, red, four = read_budget(args.budget)
    files = read_index(args.index, args.index_sha256, args.batches_sha256, primes, b)
    layout = Layout()
    samples = sample_table(args.samples, layout)
    table = load_map(args.map, layout, b)
    args.output.mkdir(exist_ok=False)
    images = []
    for prime, path in zip(primes, files):
        words = np.fromfile(path, dtype="<u4").reshape(-1, 2)
        raw = inspect_raw(words, prime, COUNTS, samples)
        images.append(fourier_residues(raw, layout, table, prime))
    reconstruct_reduced(files, red, layout, samples, b, args.output)
    nonzero = reconstruct_fourier(images, four, layout, samples, args.output/"fourier.csv")
    # Confirm the immutable source bytes after both passes and before issuing any receipt.
    read_index(args.index, args.index_sha256, args.batches_sha256, primes, b)
    outputs = {name: digest(args.output/name) for name in
               ("reduced-mean.csv", "reduced-pairs.csv", "fourier.csv")}
    require(outputs["reduced-mean.csv"] == MEANS, "full canonical mean file differs")
    receipt = {"schema": "N41F9-modular-fourier-result-v1", "index_sha256": args.index_sha256,
               "batches_sha256": args.batches_sha256, "budget_sha256": BUDGET, "map_sha256": MAP, "sample_pairs_sha256": SAMPLES,
               "source_sha256": digest(Path(__file__)), "reduced_slots": SLOTS,
               "fourier_slots": 8154, "prime_count": len(primes), "symmetry_blocks_per_prime": 35,
               "exact_sample_slots": len(samples), "fourier_nonzeros": nonzero, "sha256": outputs}
    with (args.output/"receipt.json").open("x") as stream:
        json.dump(receipt, stream, indent=2, sort_keys=True)
        stream.write("\n")


def rejected(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError("registered invalid input was accepted")


def controls():
    # Independent rational oracle. Repeated targets and distinct signed denominators;
    # the third Fourier component cancels and the fourth is structurally absent.
    a, b = Fraction(-7, 6), Fraction(5, 3)
    expected = [3*a/5 - 2*b/7, b/2, Fraction(0), Fraction(0)]
    coefficients = [Fraction(3, 5), Fraction(-2, 7), Fraction(1, 2), Fraction(1), Fraction(-1)]
    toy = SparseMap(np.array([0, 1, 1, 0, 0]), np.array([0, 0, 1, 2, 2]),
                    np.arange(5), coefficients, 4)
    primes = [101, 103, 107]
    crt = SignedCRT(primes, 420, 1000)
    images = []
    for p in primes:
        raw = np.array([[mod_fraction(a, p), mod_fraction(b, p)]], dtype=np.int64)
        result = toy.apply(raw, p)[0].tolist()
        require(result == [mod_fraction(v, p) for v in expected], "toy modular-before-CRT map")
        images.append(result)
    require([crt.value(column) for column in zip(*images)] == expected, "toy exact signed Fourier map")
    require(crt.value([mod_fraction(a, p) for p in primes]) == a, "toy reduced clearing")
    rejected(crt.value, [1, 2])
    rejected(SignedCRT, [101, 103], 420, 6000)
    rejected(SignedCRT, [101, 101], 420, 100)
    rejected(SignedCRT, [101, 103], 101, 100)
    rejected(crt.value, [mod_fraction(Fraction(1001, 420), p) for p in primes])
    # Each product is near 2^62; summing before field reduction would overflow int64.
    p = 2147483647
    heavy = SparseMap(np.zeros(8, dtype=int), np.zeros(8, dtype=int),
                      np.zeros(8, dtype=int), [Fraction(-1)], 1)
    require(heavy.apply(np.array([[p-1]], dtype=np.uint32), p)[0, 0] == 8,
            "reduction before grouped accumulation")
    # Five symmetric 2x2 blocks after one mean, serialized in the actual <II format.
    words = np.zeros((21, 2), dtype="<u4")
    words[0, 0] = mod_fraction(a, 101)
    words[1:, 0] = [2, 3, 3, 5]*5
    require(np.array_equal(inspect_raw(words, 101, [2], {0: a}, 1), words[:, 0]),
            "toy binary controls")
    for pos, value in [((2, 0), 4), ((0, 1), 1), ((1, 0), 101), ((0, 0), 0)]:
        bad = words.copy()
        bad[pos] = value
        rejected(inspect_raw, bad, 101, [2], {0: a}, 1)
    rejected(inspect_raw, words[:-1], 101, [2], {}, 1)
    layout = Layout()
    require(sorted(layout.mean_targets) == layout.mean_targets and len(layout.targets) == 1359,
            "linear identity order")
    print("PASS synthetic exact CRT, signed sparse map, overflow, symmetry, sample and extent controls")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    modes.add_parser("controls")
    run = modes.add_parser("decode")
    for arg in ("index", "budget", "map", "samples", "output"):
        run.add_argument("--"+arg, type=Path, required=True)
    run.add_argument("--index-sha256", required=True)
    run.add_argument("--batches-sha256", required=True)
    args = parser.parse_args()
    if args.mode == "controls":
        controls()
    else:
        decode(args)


if __name__ == "__main__":
    main()
