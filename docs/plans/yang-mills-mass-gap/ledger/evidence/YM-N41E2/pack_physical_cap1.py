"""Exact cap-one/two physical E1 interchange and frozen-prime GPU consumer.

Preflight uses host integers/rationals only. The run stage checks the sealed
preflight again before loading CUDA. No D0c scalar outputs are read here.
"""
import argparse
import csv
import itertools
import json
import math
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from validate_axis_moments import (C, DEVICE_CAP, MOMENTS, Residue,
                                  SparseMap, load_function, prime)


BASIS = "N41-E0-averaged-sym-forward"
NAMES = ("H", "PH", "Wy", "G", "W0", "my", "mg")
FILES = tuple(name + ".csv" for name in NAMES)
H_HEADER = ["flat", "re_num", "re_den", "im_num", "im_den"]
MAP_HEADER = ["row", "col", "re_num", "re_den", "im_num", "im_den"]
INPUT_KEY = ((1, 2, 2, 4), (2, 1, -4, 2), (2, -4, 2, 1))


@dataclass(frozen=True)
class Fixture:
    cap: int
    y: int
    g: int
    projected: int

    @property
    def source_shapes(self):
        # The exact exporter stores the means as columns.
        return {"Wy": (self.y, self.y), "G": (self.g, self.g),
                "W0": (self.projected, self.projected),
                "my": (self.y, 1), "mg": (self.g, 1)}

    @property
    def full_size(self):
        return self.y**3 * self.g

    @property
    def projected_size(self):
        return self.projected * self.g

    @property
    def version(self):
        return f"E2{'b' if self.cap == 1 else 'd'}-cap{self.cap}-physical-grid20"


FIXTURES = {1: Fixture(1, 5, 55, 15), 2: Fixture(2, 14, 285, 99)}


def digest(path):
    result = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"repeated manifest key: {key}")
        result[key] = value
    return result


def read_json(path):
    return json.loads(path.read_text(), object_pairs_hook=unique_object)


def canonical_int(value):
    number = int(value)
    if str(number) != value:
        raise ValueError("noncanonical integer in exact interchange")
    return number


def reduced_rational(numerator, denominator):
    n, d = canonical_int(numerator), canonical_int(denominator)
    if d <= 0 or math.gcd(n, d) != 1:
        raise ValueError("noncanonical rational in exact interchange")
    return Fraction(n, d)


def cap1_coefficients(path):
    expected_header = ["n", "lower_num", "lower_den", "upper_num", "upper_den",
                       "rounded_num", "rounded_den"]
    coefficients = []
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != expected_header:
            raise ValueError("unrecognized fixed coefficient reference")
        for row in reader:
            if canonical_int(row["n"]) != len(coefficients):
                raise ValueError("noncanonical coefficient order")
            low = reduced_rational(row["lower_num"], row["lower_den"])
            high = reduced_rational(row["upper_num"], row["upper_den"])
            a = reduced_rational(row["rounded_num"], row["rounded_den"])
            if not 0 <= a <= low <= high <= a + Fraction(2, 10**20):
                raise ValueError("physical coefficient interval check failed")
            if high - low >= Fraction(1, 10**20) or 10**20 % a.denominator:
                raise ValueError("incorrect physical twenty-digit coefficient grid")
            coefficients.append(a)
    if len(coefficients) != 9 or coefficients[0] != 1:
        raise ValueError("wrong coefficient reference extent")
    return coefficients


def canonical_fraction_text(value):
    result = Fraction(value)
    if str(result) != value:
        raise ValueError("noncanonical exact rational reference string")
    return result


def cap2_coefficients(path):
    # A sealed higher-grid source includes four precision levels through n=80.
    # Select only the locked 20-digit n=0..16 values for this fixture.
    expected_header = ["n", "digits", "direct_lo", "direct_hi",
                       "factored_lo", "factored_hi", "rounded"]
    coefficients = []
    delta = Fraction(2, 10**20)
    width = Fraction(1, 10**20)
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != expected_header:
            raise ValueError("unrecognized sealed higher-grid reference")
        for row in reader:
            n = canonical_int(row["n"])
            digits = canonical_int(row["digits"])
            if digits != 20 or n > 16:
                continue
            if n != len(coefficients):
                raise ValueError("missing, repeated or unordered degree in higher grid")
            lo, hi, flo, fhi, a = (
                canonical_fraction_text(row[key])
                for key in expected_header[2:]
            )
            if not (0 <= a <= lo <= hi <= a + delta and
                    a <= flo <= fhi <= a + delta and lo <= fhi and flo <= hi):
                raise ValueError("higher-grid independent interval mismatch")
            if hi - lo >= width or fhi - flo >= width or 10**20 % a.denominator:
                raise ValueError("incorrect physical twenty-digit higher grid")
            for lower in (lo, flo):
                scaled = lower * 10**20
                if Fraction(scaled.numerator // scaled.denominator, 10**20) != a:
                    raise ValueError("higher-grid lower rounding mismatch")
            coefficients.append(a)
    if len(coefficients) != 17 or coefficients[0] != 1:
        raise ValueError("wrong physical higher-grid degree extent")
    return coefficients


def coefficients_from_reference(path, fixture):
    reader = cap1_coefficients if fixture.cap == 1 else cap2_coefficients
    return reader(path)


def projected_labels(fixture):
    labels = []
    for ns in itertools.product(range(fixture.cap + 1), repeat=3):
        for rs in itertools.product(*(range(0, 2*n + 1, 2) for n in ns)):
            r1, r2, r3 = rs
            if abs(r1 - r2) <= r3 <= r1 + r2:
                labels.append(list(ns + rs))
    return labels


def check_manifest(directory, coefficient_reference, fixture):
    manifest = read_json(directory / "manifest.json")
    expected = {"basis": BASIS, "pairing": "bilinear", "cap": fixture.cap,
                "shared_cap": 4 * fixture.cap, "y": fixture.y, "g": fixture.g,
                "projected": fixture.projected,
                "projected_labels": projected_labels(fixture),
                "fixture": "rational", "subset": "12-13-23",
                "regime": "physical-grid20",
                "input_key": [[str(Fraction(i, 5)) for i in q] for q in INPUT_KEY]}
    for key, value in expected.items():
        if manifest.get(key) != value:
            raise ValueError(f"unexpected physical fixture field: {key}")
    coefficients = coefficients_from_reference(coefficient_reference, fixture)
    if manifest.get("coefficients") != [str(a) for a in coefficients]:
        raise ValueError("exported coefficients disagree with frozen exact coefficient reference")
    if set(manifest.get("sha256", {})) != set(FILES):
        raise ValueError("unexpected file seal inventory")
    if set(manifest.get("nonzero_rows", {})) != set(FILES):
        raise ValueError("unexpected support count inventory")
    for filename in FILES:
        if digest(directory / filename) != manifest["sha256"][filename]:
            raise ValueError(f"file seal mismatch: {filename}")
    return manifest


def read_array(directory, name, manifest, fixture):
    tensor = name in ("H", "PH")
    expected_header = H_HEADER if tensor else MAP_HEADER
    max_flat = fixture.full_size if name == "H" else fixture.projected_size
    values = {}
    previous = None
    filename = name + ".csv"
    with (directory / filename).open(newline="") as stream:
        reader = csv.reader(stream)
        if next(reader) != expected_header:
            raise ValueError(f"incorrect array header: {name}")
        for row in reader:
            if len(row) != len(expected_header):
                raise ValueError(f"incorrect entry length: {name}")
            if tensor:
                key = canonical_int(row[0])
                if not 0 <= key < max_flat:
                    raise ValueError(f"flat tensor index out of bounds: {name}")
            else:
                i, j = canonical_int(row[0]), canonical_int(row[1])
                height, width = fixture.source_shapes[name]
                if not 0 <= i < height or not 0 <= j < width:
                    raise ValueError(f"map index out of bounds: {name}")
                key = (i, j)
            if previous is not None and key <= previous:
                raise ValueError(f"repeated or unordered index: {name}")
            previous = key
            real = reduced_rational(row[-4], row[-3])
            imag = reduced_rational(row[-2], row[-1])
            if real == imag == 0:
                raise ValueError(f"stored zero entry: {name}")
            if not tensor and imag:
                raise ValueError(f"physical Gram or mean map not real: {name}")
            values[key] = real, imag
    if len(values) != manifest["nonzero_rows"][filename]:
        raise ValueError(f"nonzero count mismatch: {name}")
    if name in ("Wy", "G", "W0"):
        for (i, j), value in values.items():
            if values.get((j, i)) != value:
                raise ValueError(f"bilinear Gram not symmetric: {name}")
    if name in ("my", "mg"):
        # E1 exports mean columns (i,0); the resident C ABI consumes rows.
        values = {(0, i): value for (i, j), value in values.items()}
    return values


def component_sum(z):
    return abs(z[0]) + abs(z[1])


def denominator(values):
    result = 1
    for re, im in values.values():
        result = math.lcm(result, re.denominator, im.denominator)
    return result


def sum_norm(values):
    return sum((component_sum(entry) for entry in values.values()), Fraction(0))


def max_norm(values):
    return max((component_sum(entry) for entry in values.values()), default=Fraction(0))


def column_sum_norm(values):
    totals = defaultdict(Fraction)
    for (row, col), entry in values.items():
        totals[col] += component_sum(entry)
    return max(totals.values(), default=Fraction(0))


def choose_primes(input_lcm, clearing, bound):
    p = 2147483647
    selected = []
    modulus = 1
    while not selected or modulus <= 2 * bound:
        if p <= 2**30:
            raise ValueError("insufficient admissible 31-bit primes")
        if math.gcd(input_lcm, p) == math.gcd(clearing, p) == 1 and prime(p):
            selected.append(p)
            modulus *= p
        p -= 2
    return selected, modulus


def preflight(directory, coefficient_reference, fixture):
    manifest = check_manifest(directory, coefficient_reference, fixture)
    arrays = {name: read_array(directory, name, manifest, fixture) for name in NAMES}
    d = {name: denominator(values) for name, values in arrays.items()}
    input_lcm = math.lcm(*d.values())
    dh, dph, dw, dg, d0, dm, df = (d[name] for name in NAMES)
    scalar_clear = [dh * dm**3 * df, (dh * dm**3)**2 * dg,
                    (dh * df)**2 * dw**3, dh**2 * dw**3 * dg,
                    (dph * df)**2 * d0, dph**2 * d0 * dg]
    clearing = math.lcm(*scalar_clear)
    h, ph = sum_norm(arrays["H"]), sum_norm(arrays["PH"])
    w, g, w0 = (column_sum_norm(arrays[name]) for name in ("Wy", "G", "W0"))
    my, mg = (max_norm(arrays[name]) for name in ("my", "mg"))
    raw_bounds = [h * my**3 * mg, (h * my**3)**2 * g,
                  (h * mg)**2 * w**3, h**2 * w**3 * g,
                  (ph * mg)**2 * w0, ph**2 * w0 * g]
    bound = math.ceil(clearing * max(raw_bounds))
    selected, modulus = choose_primes(input_lcm, clearing, bound)
    full, proj = fixture.full_size, fixture.projected_size
    work = max(full, proj)
    saved = max(fixture.y**3, fixture.g, fixture.projected)
    partials = (work + 4095) // 4096
    map_bytes = sum(8 * (target + 1) + 12 * len(arrays[name])
                    for name, target in (("Wy", fixture.y), ("G", fixture.g),
                                         ("W0", fixture.projected),
                                         ("my", 1), ("mg", 1)))
    explicit_bytes = 8 * (full + proj + 2 * work + saved + partials) + map_bytes
    if explicit_bytes > min(DEVICE_CAP, 20_119_652):
        raise ValueError("device allocation exceeds registered cap")
    receipt = {"version": fixture.version,
               "manifest_sha256": digest(directory / "manifest.json"),
               "coefficient_reference_sha256": digest(coefficient_reference),
               "source_hashes": manifest["sha256"],
               "support_counts": manifest["nonzero_rows"],
               "input_denominators": {name: str(value) for name, value in d.items()},
               "input_denominator_lcm": str(input_lcm),
               "scalar_clearings": {name: str(value)
                                    for name, value in zip(MOMENTS, scalar_clear)},
               "scalar_lcm_clearing": str(clearing),
               "raw_component_bounds": {name: str(value)
                                        for name, value in zip(MOMENTS, raw_bounds)},
               "scaled_component_bound": str(bound),
               "primes": selected, "prime_product": str(modulus),
               "strict_crt_margin": str(modulus - 2 * bound),
               "explicit_device_bytes": explicit_bytes}
    return receipt, arrays


def modular_component(value, p, cache):
    denominator = value.denominator
    if denominator not in cache:
        cache[denominator] = pow(denominator, -1, p)
    return value.numerator * cache[denominator] % p


def modular_pair(value, p, cache):
    return tuple(modular_component(x, p, cache) for x in value)


def packed_tensor(values, length, p, cache):
    result = (Residue * length)()
    for key, value in values.items():
        result[key] = Residue(*modular_pair(value, p, cache))
    return result


def packed_map(values, source, target, p, cache):
    rows = [[] for _ in range(target)]
    for (row, col), value in sorted(values.items()):
        rows[row].append((col, modular_pair(value, p, cache)))
    return SparseMap(source, rows)


def consume(function, arrays, p, fixture):
    inverse_cache = {}
    h = packed_tensor(arrays["H"], fixture.full_size, p, inverse_cache)
    ph = packed_tensor(arrays["PH"], fixture.projected_size, p, inverse_cache)
    y, g, projected = fixture.y, fixture.g, fixture.projected
    sizes = ((y, y), (g, g), (projected, projected), (y, 1), (g, 1))
    maps = [packed_map(arrays[name], source, target, p, inverse_cache)
            for name, (source, target) in zip(NAMES[2:], sizes)]
    out = (Residue * 6)()
    status = function(p, y, g, projected, h, ph,
                      *(C.byref(m.descriptor) for m in maps), out, DEVICE_CAP)
    return status, [(entry.re, entry.im) for entry in out]


def crt_scaled(values, primes, clearing, bound):
    x, modulus = 0, 1
    for value, p in zip(values, primes):
        a = value * clearing % p
        x += modulus * ((a - x) * pow(modulus, -1, p) % p)
        modulus *= p
    if x > modulus // 2:
        x -= modulus
    if abs(x) > bound:
        raise ValueError("CRT result exceeds the frozen component bound")
    return Fraction(x, clearing)


def run(directory, coefficient_reference, receipt_path, library, output, fixture):
    frozen = read_json(receipt_path)
    fresh, arrays = preflight(directory, coefficient_reference, fixture)
    if fresh != frozen:
        raise ValueError("input or frozen CRT inventory changed before acquisition")
    primes = frozen["primes"]
    clearing = int(frozen["scalar_lcm_clearing"])
    bound = int(frozen["scaled_component_bound"])
    output.mkdir(parents=False, exist_ok=False)
    function = load_function(library)
    all_rows = []
    with (output / "residues.csv").open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("p", "status", "moment", "re", "im"))
        for p in primes:
            status, rows = consume(function, arrays, p, fixture)
            for moment, value in zip(MOMENTS, rows):
                writer.writerow((p, status, moment, *value))
            stream.flush()
            if status:
                raise RuntimeError(f"device consumer failed at {p}: {status}")
            all_rows.append(rows)
    with (output / "moments.csv").open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("moment", "re_num", "re_den", "im_num", "im_den"))
        for j, moment in enumerate(MOMENTS):
            real, imag = (crt_scaled([row[j][c] for row in all_rows], primes,
                                     clearing, bound) for c in range(2))
            writer.writerow((moment, real.numerator, real.denominator,
                             imag.numerator, imag.denominator))
            if imag:
                raise ValueError("nonreal reconstructed physical scalar")


def main():
    parser = argparse.ArgumentParser(__doc__)
    subparsers = parser.add_subparsers(dest="stage", required=True)
    pre = subparsers.add_parser("preflight")
    acquire = subparsers.add_parser("run")
    for p in (pre, acquire):
        p.add_argument("--cap", type=int, choices=sorted(FIXTURES), default=1)
        p.add_argument("directory", type=Path)
        p.add_argument("coefficient_reference", type=Path)
        p.add_argument("receipt", type=Path)
    acquire.add_argument("library", type=Path)
    acquire.add_argument("output", type=Path)
    args = parser.parse_args()
    fixture = FIXTURES[args.cap]
    if args.stage == "preflight":
        receipt, _ = preflight(args.directory, args.coefficient_reference, fixture)
        with args.receipt.open("x") as stream:
            json.dump(receipt, stream, indent=2, sort_keys=True)
            stream.write("\n")
    else:
        run(args.directory, args.coefficient_reference, args.receipt,
            args.library, args.output, fixture)


if __name__ == "__main__":
    main()
