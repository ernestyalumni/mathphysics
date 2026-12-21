#!/usr/bin/env python3
"""Independent cap-two Haar norm and reduced/Fourier CRT arithmetic."""

import argparse
import csv
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

from f4_independent_total_color import local_transforms
from invariant_direct_check import column, singlet_dual
from f7b_independent_cap2_map import center_groups, FOURIER_KEYS, PAIR_HEADER

sys.set_int_max_str_digits(0)
MAP_SHA = "848b7c729a86d126f9aa0f5010ded7e4928a12c87d856f0d72f36b77a00d7d89"
MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
ARRAYS = ("H", "PH", "Wy", "G", "W0", "my", "mg")
UPPER = 2**31-1
LOWER = 2**30
WINDOW = 32768


def require(condition, description):
    if not condition:
        raise ValueError(description)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def exact_int(value):
    require(isinstance(value, str), "exact integer string required")
    number = int(value)
    require(str(number) == value, "noncanonical integer")
    return number


def exact_fraction(value):
    require(isinstance(value, str), "exact fraction string required")
    number = F(value)
    require(str(number) == value, "noncanonical fraction")
    return number


def keyed(table, keys, convert):
    require(set(table) == set(keys), "receipt key set")
    return {key: convert(table[key]) for key in keys}


def encode(table):
    return {key: str(value) for key, value in table.items()}


def stream_map(path):
    require(digest(path) == MAP_SHA, "cap-two map seal")
    centers = {R: set(group) for R, group in center_groups().items()}
    denominators = set()
    count = 0
    nonempty = 0
    prior = None
    prior_column = None
    with path.open(newline="", encoding="ascii") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == PAIR_HEADER, "map header")
        for row in reader:
            require(len(row) == len(PAIR_HEADER), "map row width")
            labels = tuple(map(int, row[:24]))
            left, right, target = labels[:9], labels[9:18], labels[18:]
            R = left[-2]
            require(R in centers and left in centers[R] and right in centers[R],
                    "same-color center map key")
            require(target in FOURIER_KEYS, "Fourier map key")
            order = (R, left, right, target)
            require(prior is None or prior < order, "map canonical order")
            prior = order
            key = R, left, right
            if key != prior_column:
                nonempty += 1
                prior_column = key
            num, den = map(exact_int, row[-2:])
            require(num != 0 and den > 0 and math.gcd(num, den) == 1,
                    "map nonzero reduced rational")
            denominators.add(den)
            count += 1
    require(count == 678690 and nonempty == 84312, "sealed complete map support")
    return math.lcm(*denominators), len(denominators), count, nonempty


def local_haar():
    """Direct local value-vector Gram via raw spin entry orthogonality."""
    norms = {}
    composition_count = 0
    for j in range(5):
        original = tuple((j, a, b) for a, b in itertools.product(range(j+1), repeat=2))
        inverse = defaultdict(dict)
        entries = {}
        for raw in original:
            _, a, b = raw
            # In the averaged basis: g_b / (g_a (j+1)).
            entries[raw] = F(math.comb(j, a), math.comb(j, b)*(j+1))
            for R, A, _, coefficient in local_transforms(raw):
                inverse[R, A][raw] = coefficient
        expected = {(R, A) for R in range(0, 2*j+1, 2) for A in range(R+1)}
        require(set(inverse) == expected, "local Haar value keys")
        for key1, key2 in itertools.product(sorted(inverse), repeat=2):
            value = sum((x*inverse[key2].get(raw, F(0))*entries[raw]
                         for raw, x in inverse[key1].items()), F(0))
            if key1 == key2:
                require(value > 0, "nonpositive local Haar norm")
                norms[(j, *key1)] = value
            else:
                require(value == 0, "nonorthogonal local color values")
            composition_count += 1
    require(len(norms) == 55 and composition_count == 979, "local Gram dimension")
    require(all(value == norms[j, R, 0]*math.comb(R, A)
                for (j, R, A), value in norms.items()), "local Schur metric control")
    return norms, composition_count


def direct_haar_norms(path):
    local, gram_count = local_haar()
    norms = {}
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("j1", "j2", "j3", "R1", "R2", "R3", "num", "den"))
        for key in sorted(FOURIER_KEYS):
            js, rs = key[:3], key[3:]
            dual_values = singlet_dual(*rs)
            # Direct full magnetic sum. Each local diagonal Haar norm
            # was computed independently from its complete raw expansion.
            norm = sum((coefficient**2 * math.prod(
                local[j, r, A] for j, r, A in zip(js, rs, weights))
                        for weights, coefficient in dual_values), F(0))
            require(norm > 0, "nonpositive invariant Haar norm")

            # Secondary check against the norm identity, formed from
            # the explicit singlet embedding column (never the primary code).
            R, S, T = rs
            singlet_norm = F(0)
            for p in range(T+1):
                for (A, B), value in column(R, S, T, p).items():
                    coefficient = value*(-1)**p*math.comb(T, p)
                    inverse_metric = math.comb(R, A)*math.comb(S, B)*math.comb(T, T-p)
                    singlet_norm += coefficient**2/inverse_metric
            require(singlet_norm > 0, "singlet embedding norm")
            shortcut = math.prod(local[j, r, 0] for j, r in zip(js, rs))/singlet_norm
            require(norm == shortcut, "direct Haar magnetic sum disagrees with identity")
            norms[key] = norm
            writer.writerow((*key, norm.numerator, norm.denominator))
    require(len(norms) == 1359, "complete invariant Haar norm count")
    minimum = min(norms.values())
    minimal_keys = [key for key, value in norms.items() if value == minimum]
    return minimum, minimal_keys, gram_count


def scalar_products(table):
    H, PH, W, G, W0, my, mg = (table[name] for name in ARRAYS)
    return dict(zip(MOMENTS, (
        H*my**3*mg, H**2*my**6*G, H**2*mg**2*W**3,
        H**2*W**3*G, PH**2*mg**2*W0, PH**2*W0*G,
    )))


def ceiling(value):
    return -(-value.numerator//value.denominator)


def exact_sqrt_ceiling(value):
    require(value > 0, "nonpositive squared range")
    n, d = value.numerator, value.denominator
    result = math.isqrt(n//d)
    if result*result*d < n:
        result += 1
    require((result-1)**2*d < n <= result**2*d, "square-root ceiling identity")
    return result


def small_primes():
    limit = math.isqrt(UPPER)
    flags = bytearray(b"\x01")*(limit+1)
    flags[0:2] = b"\x00\x00"
    for p in range(2, math.isqrt(limit)+1):
        if flags[p]:
            flags[p*p:limit+1:p] = b"\x00"*((limit-p*p)//p+1)
    return [p for p in range(2, limit+1) if flags[p]]


def admissible_descending(exclusion):
    """Segmented Eratosthenes sieve, no probable-prime or primary test."""
    base = small_primes()
    high = UPPER
    while high > LOWER:
        low = max(LOWER+1, high-WINDOW+1)
        flags = bytearray(b"\x01")*(high-low+1)
        for p in base:
            if p*p > high:
                break
            first = max(p*p, ((low+p-1)//p)*p)
            if first <= high:
                flags[first-low:high-low+1:p] = b"\x00"*((high-first)//p+1)
        for prime in range(high if high % 2 else high-1, low-1, -2):
            if flags[prime-low] and math.gcd(prime, exclusion) == 1:
                yield prime
        high = low-1


def inventories(bounds, exclusion):
    largest = max(bounds.values())
    sequence = []
    prefixes = [1]
    for prime in admissible_descending(exclusion):
        sequence.append(prime)
        prefixes.append(prefixes[-1]*prime)
        if prefixes[-1] > 2*largest:
            break
    require(prefixes[-1] > 2*largest, "insufficient admissible primes")
    out = {}
    for name, bound in bounds.items():
        k = next(i for i, product in enumerate(prefixes) if product > 2*bound)
        primes = sequence[:k]
        product = prefixes[k]
        require(all(LOWER < p <= UPPER and math.gcd(p, exclusion) == 1 for p in primes),
                "prime exclusion or range")
        require(k == 0 or prefixes[k-1] <= 2*bound, "nonminimal inventory")
        out[name] = {
            "primes": primes, "prime_product": str(product),
            "strict_crt_margin": str(product-2*bound),
        }
    return out


def read_pair_receipt(path, expected_sha):
    require(digest(path) == expected_sha, "pair-only receipt seal")
    with path.open(encoding="ascii") as stream:
        receipt = json.load(stream)
    den = keyed(receipt["input_denominators"], ARRAYS, exact_int)
    components = keyed(receipt["row_component_norms"], ARRAYS, exact_fraction)
    require(all(value > 0 for value in den.values()), "input denominator positivity")
    require(all(value > 0 for value in components.values()), "component norm positivity")

    clears = scalar_products(den)
    bounds = scalar_products(components)
    input_lcm = math.lcm(*den.values())
    reduced = math.lcm(*clears.values())
    scaled = ceiling(reduced*max(bounds.values()))
    require(clears == keyed(receipt["scalar_clearings"], MOMENTS, exact_int),
            "pair receipt individual clearings")
    require(bounds == keyed(receipt["raw_component_bounds"], MOMENTS, exact_fraction),
            "pair receipt component bounds")
    require(input_lcm == exact_int(receipt["input_denominator_lcm"]),
            "pair receipt input lcm")
    require(reduced == exact_int(receipt["scalar_lcm_clearing"]), "pair receipt common clearing")
    require(scaled == exact_int(receipt["scaled_component_bound"]), "pair receipt integer bound")
    pair_inventory = inventories({"reduced": scaled}, math.lcm(input_lcm, reduced))["reduced"]
    for key, value in pair_inventory.items():
        require(receipt[key] == value, "pair receipt independent sieve/primes")
    return den, components, clears, bounds, input_lcm, reduced, scaled


def run(args):
    output = args.output
    output.mkdir()
    den, components, clears, bounds, input_lcm, Dred, Bred = read_pair_receipt(
        args.pair_receipt, args.pair_sha)
    print("PASS independently recomputed pair-only products and prime inventory", flush=True)
    map_lcm, map_den_count, map_count, map_nonempty = stream_map(args.map)
    Dpair = math.lcm(*(clears[moment] for moment in MOMENTS[1:]))
    DF = math.lcm(clears["M"], Dpair*map_lcm)
    print("PASS complete map digest, sparse schema, denominator clearing", flush=True)
    norms_path = output / "haar-norms.csv"
    minimum, keys, gram_count = direct_haar_norms(norms_path)
    BF = exact_sqrt_ceiling(F((245*DF)**2)/minimum)
    exclusion = math.lcm(input_lcm, map_lcm, Dred, Dpair, DF)
    selected = inventories({"fourier_only": BF, "reduced_only": Bred,
                            "combined": max(BF, Bred)}, exclusion)
    print("PASS 1359 direct Haar norms and all three exact sieve inventories", flush=True)
    result = {
        "pair_receipt_sha256": args.pair_sha,
        "pair_map_sha256": MAP_SHA,
        "map_nonzero_count": map_count,
        "map_nonempty_columns": map_nonempty,
        "distinct_map_denominators": map_den_count,
        "input_denominators": encode(den),
        "input_denominator_lcm": str(input_lcm),
        "row_component_norms": encode(components),
        "scalar_clearings": encode(clears),
        "raw_component_bounds": encode(bounds),
        "D_red": str(Dred),
        "D_pair": str(Dpair),
        "D_map": str(map_lcm),
        "D_F": str(DF),
        "B_red": str(Bred),
        "B_F": str(BF),
        "absolute_moment_bound": 245,
        "local_haar_gram_checks": gram_count,
        "haar_norm_count": 1359,
        "haar_norms_sha256": digest(norms_path),
        "minimum_haar_norm_squared": str(minimum),
        "minimum_haar_key": keys[0],
        "all_minimum_haar_keys": keys,
        "prime_exclusion_lcm": str(exclusion),
        "inventories": selected,
    }
    with (output / "preflight.json").open("x") as stream:
        json.dump(result, stream, sort_keys=True, indent=2)
        stream.write("\n")
    print("PASS exact combined arithmetic record sealed", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--pair-receipt", type=Path, required=True)
    parser.add_argument("--pair-sha", required=True)
    parser.add_argument("--map", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    run(parser.parse_args())
