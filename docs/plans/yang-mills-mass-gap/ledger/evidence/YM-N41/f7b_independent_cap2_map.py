#!/usr/bin/env python3
"""Independent cap-two local factors, color projection, and direct controls."""

import csv
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from pathlib import Path

from f4_independent_total_color import (
    ONE, TOTAL_HEADER, channels, dual, fused_local, invariant_singlet,
    local_transforms, mean_to_fourier, scale,
)
from invariant_direct_check import column

K = 2
LOCAL_RAW = tuple((n, i, j) for n in range(K+1)
                  for i, j in itertools.product(range(n+1), repeat=2))
LOCAL_COLOR = tuple((n, r, A) for n in range(K+1)
                    for r in range(0, 2*n+1, 2) for A in range(r+1))
LOCAL_LABEL = tuple((n, r) for n in range(K+1) for r in range(0, 2*n+1, 2))
COLORS = tuple(range(0, 4*K+1, 2))
INPUT_COLORS = tuple(range(0, 2*K+1, 2))
TARGET_COLORS = tuple(cs for cs in itertools.product(COLORS, repeat=3)
                      if cs[2] in channels(cs[0], cs[1]))
FOURIER_KEYS = {
    js+cs for js in itertools.product(range(2*K+1), repeat=3)
    for cs in itertools.product(*(range(0, 2*j+1, 2) for j in js))
    if cs[2] in channels(cs[0], cs[1])
}
PAIR_HEADER = (
    *("l_" + x for x in TOTAL_HEADER), *("r_" + x for x in TOTAL_HEADER),
    "j1", "j2", "j3", "R1", "R2", "R3", "num", "den",
)
LOCAL_HEADER = ("n", "r", "m", "s", "j", "c", "num", "den")
ODD = (
    (1, 1, 0, 2, 2, 0, 2, 2, 1),
    (0, 0, 1, 0, 0, 2, 0, 2, 1),
)
ODD_TARGET = (1, 1, 1, 2, 2, 2)
SELECTED = (
    ((2, 1, 0, 2, 2, 0, 0, 0, 0), (1, 2, 1, 2, 2, 0, 0, 0, 0)),
    ODD,
    ((2, 2, 1, 4, 2, 2, 2, 2, 1), (1, 2, 2, 2, 4, 2, 4, 2, 1)),
    ((2, 1, 2, 4, 2, 4, 2, 4, 2), (2, 2, 0, 4, 4, 0, 4, 4, 2)),
    ((2, 2, 1, 4, 4, 2, 4, 6, 3), (1, 2, 2, 2, 4, 4, 2, 6, 3)),
    ((2, 2, 1, 4, 4, 2, 6, 8, 4), (2, 1, 2, 4, 2, 4, 4, 8, 4)),
    ((2, 2, 1, 4, 4, 2, 8, 10, 5), (2, 2, 2, 4, 4, 4, 6, 10, 5)),
    ((2, 2, 2, 4, 4, 4, 8, 12, 6), (2, 2, 2, 4, 4, 4, 8, 12, 6)),
)


def require(condition, description):
    if not condition:
        raise ValueError(description)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def cleaned(table):
    return {key: value for key, value in table.items() if value}


def clear(table, denominator=None):
    """Clear an exact common denominator, returning integer coefficients."""
    if denominator is None:
        denominator = math.lcm(*(value.denominator for value in table.values()))
    integers = {}
    for key, value in table.items():
        require(denominator % value.denominator == 0, "incorrect denominator clearing")
        if value:
            integers[key] = value.numerator * (denominator // value.denominator)
    return denominator, integers


def center_groups():
    groups = {R: [] for R in range(0, 6*K+1, 2)}
    for ns in itertools.product(range(K+1), repeat=3):
        for rs in itertools.product(*(range(0, 2*n+1, 2) for n in ns)):
            for ell in channels(rs[0], rs[1]):
                for R in channels(ell, rs[2]):
                    groups[R].append((*ns, *rs, ell, R, R//2))
    groups = {R: tuple(sorted(group)) for R, group in groups.items()}
    require(tuple(map(len, groups.values())) == (99, 204, 183, 99, 36, 8, 1),
            "center multiplicities")
    require(sum(map(len, groups.values())) == 630, "complete center basis")
    require(sum(len(group)**2 for group in groups.values()) == 96068, "pair count")
    require(len(FOURIER_KEYS) == 1359, "target Fourier dimension")
    return groups


class LocalAlgebra:
    def __init__(self):
        self.inverse = defaultdict(dict)
        self.raw_products = {}
        for raw in LOCAL_RAW:
            n, _, _ = raw
            for r, A, _, b in local_transforms(raw):
                self.inverse[n, r, A][raw] = b
        require(set(self.inverse) == set(LOCAL_COLOR), "local inverse key coverage")
        # Check both local value-map compositions, including exact zeros.
        forwards = {
            raw: {(raw[0], r, A): f for r, A, f, _ in local_transforms(raw)}
            for raw in LOCAL_RAW
        }
        for outer, inner in ((forwards, self.inverse), (self.inverse, forwards)):
            for key, targets in outer.items():
                comp = defaultdict(F)
                for mid, a in targets.items():
                    for final, b in inner[mid].items():
                        comp[final] += a*b
                require(cleaned(comp) == {key: F(1)}, "local inverse composition")
        for left, right in itertools.product(LOCAL_RAW, repeat=2):
            image = defaultdict(F)
            for j, c, A, coefficient in fused_local(left, right):
                image[j, c, A] += coefficient
            self.raw_products[left, right] = cleaned(image)
        self.lambdas = self.derive_local_scalars()
        choices = defaultdict(list)
        for (n, r, m, s, j, c), value in self.lambdas.items():
            choices[n, r, m, s, c].append((j, value))
        self.choices = {key: tuple(sorted(values)) for key, values in choices.items()}

    def direct_value_product(self, left, right):
        image = defaultdict(F)
        for l, x in self.inverse[left].items():
            for r, y in self.inverse[right].items():
                for target, value in self.raw_products[l, r].items():
                    image[target] += x*y*value
        return cleaned(image)

    def derive_local_scalars(self):
        # Infer the reduced scalar from every actual nonzero magnetic
        # coefficient. Inconsistency at any weight is an immediate failure.
        scalars = {}
        products = {}
        for left, right in itertools.product(LOCAL_COLOR, repeat=2):
            n, r, A = left
            m, s, B = right
            image = self.direct_value_product(left, right)
            products[left, right] = image
            for (j, c, C), value in image.items():
                require(j in channels(n, m) and c in channels(r, s) and c <= 2*j,
                        "local product output selection")
                require(C == A+B-(r+s-c)//2, "local magnetic selection")
                embedding = column(r, s, c, C).get((A, B), F(0))
                require(embedding != 0, "nonzero product at zero embedding")
                key = n, r, m, s, j, c
                reduced = value/embedding
                if key not in scalars:
                    scalars[key] = reduced
                require(scalars[key] == reduced, "local reduced coefficient disagrees across weights")
        # Independently reconstruct every full local image, including all
        # missing channels and weights, from the inferred reduced scalars.
        for (left, right), exact in products.items():
            n, r, A = left
            m, s, B = right
            predicted = {}
            for j in channels(n, m):
                for c in channels(r, s):
                    if c > 2*j:
                        continue
                    C = A+B-(r+s-c)//2
                    if not 0 <= C <= c:
                        continue
                    value = scalars.get((n, r, m, s, j, c), F(0))
                    value *= column(r, s, c, C).get((A, B), F(0))
                    if value:
                        predicted[j, c, C] = value
            require(predicted == exact, "complete local product reconstruction")
        require(len(products) == 196, "local pair count")
        return scalars


@cache
def center_values(color_key, embedding=False):
    """Actual center dual via two successive closed-binomial columns."""
    r1, r2, r3, ell, R, A = color_key
    out = {}
    for (P, C), second in column(ell, r3, R, A).items():
        if not embedding:
            second = dual(ell, r3, R, A, P, C)
        for (a, b), first in column(r1, r2, ell, P).items():
            if not embedding:
                first = dual(r1, r2, ell, P, a, b)
            key = (a, b, C)
            require(key not in out, "duplicate center magnetic path")
            if first and second:
                out[key] = first*second
    require(bool(out), "empty center value")
    return out


@cache
def center_integers(color_key, embedding=False):
    return clear(center_values(color_key, embedding))


def raw_center(key, algebra):
    labels = key[:3]
    colors = key[3:6]
    out = defaultdict(F)
    for weights, coefficient in center_values(key[3:]).items():
        factors = [algebra.inverse[n, r, A] for n, r, A in zip(labels, colors, weights)]
        for terms in itertools.product(*(factor.items() for factor in factors)):
            raw = tuple(x for label, _ in terms for x in label)
            out[raw] += coefficient*math.prod(value for _, value in terms)
    return cleaned(out)


class Projection:
    def __init__(self, algebra):
        self.algebra = algebra
        self.embedding_den = {}
        embedding_terms = defaultdict(list)
        # Integer embedding tables clear one denominator per
        # (input color, input color, output color) channel.
        for r, s in itertools.product(INPUT_COLORS, repeat=2):
            for c in channels(r, s):
                embeddings = {
                    (A, B, C): coefficient for C in range(c+1)
                    for (A, B), coefficient in column(r, s, c, C).items()
                }
                denominator, integers = clear(embeddings)
                self.embedding_den[r, s, c] = denominator
                for (A, B, C), value in integers.items():
                    embedding_terms[r, s, A, B].append((c, C, value))
        self.embedding_terms = dict(embedding_terms)
        self.singlet_den = {}
        self.singlet_terms = {}
        for cs in TARGET_COLORS:
            r, s, t = cs
            entries = {}
            for A, B in itertools.product(range(r+1), range(s+1)):
                C = (r+s+t)//2-A-B
                if 0 <= C <= t:
                    factor = invariant_singlet(cs, (A, B, C))
                    if factor:
                        entries[A, B, C] = factor
            require(entries, "empty target singlet")
            denominator, integers = clear(entries)
            self.singlet_den[cs] = denominator
            for weights, coefficient in integers.items():
                self.singlet_terms[(*cs, *weights)] = coefficient

        # An independent direct raw-entry fusion table with a single
        # common positive denominator. It does not use local Lambda.
        self.raw_fusion_den = math.lcm(*(
            value.denominator for terms in algebra.raw_products.values()
            for value in terms.values()
        ))
        self.raw_fusion = {}
        for key, values in algebra.raw_products.items():
            _, ints = clear(values, self.raw_fusion_den)
            self.raw_fusion[key] = tuple((*target, value) for target, value in ints.items())

    def project_color_pair(self, left, right, *, embedding=False):
        """Contract all magnetic products once, accumulating exact integers."""
        lden, lvalues = center_integers(left, embedding)
        rden, rvalues = center_integers(right, embedding)
        embed = self.embedding_terms
        singlet = self.singlet_terms
        r1, r2, r3 = left[:3]
        s1, s2, s3 = right[:3]
        sums = defaultdict(int)
        for (A1, A2, A3), dx in lvalues.items():
            for (B1, B2, B3), dy in rvalues.items():
                prefactor = dx*dy
                first = embed.get((r1, s1, A1, B1), ())
                second = embed.get((r2, s2, A2, B2), ())
                third = embed.get((r3, s3, A3, B3), ())
                for c1, C1, u in first:
                    for c2, C2, v in second:
                        partial = prefactor*u*v
                        for c3, C3, w in third:
                            factor = singlet.get((c1, c2, c3, C1, C2, C3), 0)
                            if factor:
                                sums[c1, c2, c3] += partial*w*factor
        result = {}
        for cs, value in sums.items():
            if value:
                denominator = lden*rden*self.singlet_den[cs]
                denominator *= math.prod(self.embedding_den[r, s, c]
                                         for r, s, c in zip(left[:3], right[:3], cs))
                result[cs] = F(value, denominator)
        return result

    @cache
    def color_network(self, left, right):
        return self.project_color_pair(left, right)

    def factor_image(self, left, right):
        ns, rs = left[:3], left[3:6]
        ms, ss = right[:3], right[3:6]
        R = left[-2]
        require(R == right[-2], "mixed total colors")
        network = self.color_network(left[3:], right[3:])
        choices = self.algebra.choices
        image = {}
        for cs, value in network.items():
            # Only original-spin channels with nonzero independently
            # generated reduced products can supply this color network.
            axes = [choices.get((n, r, m, s, c), ())
                    for n, r, m, s, c in zip(ns, rs, ms, ss, cs)]
            prefactor = (R+1)*value
            for (j1, a), (j2, b), (j3, c) in itertools.product(*axes):
                key = (j1, j2, j3, *cs)
                require(key not in image and key in FOURIER_KEYS, "factor image key")
                image[key] = prefactor*a*b*c
        return image

    def direct_image(self, left, right):
        """Explicit older raw-entry expansion, with no color-network or Lambda."""
        lden, lvalues = clear(raw_center(left, self.algebra))
        rden, rvalues = clear(raw_center(right, self.algebra))
        sums = defaultdict(int)
        fusion = self.raw_fusion
        singlet = self.singlet_terms
        # Commute identical left/right raw functions only in the self-pair
        # direct control. Each remaining term is an explicit raw product.
        self_pair = left == right
        for lraw, x in lvalues.items():
            l1, l2, l3 = lraw[:3], lraw[3:6], lraw[6:]
            for rraw, y in rvalues.items():
                if self_pair and lraw > rraw:
                    continue
                prefactor = x*y*(2 if self_pair and lraw != rraw else 1)
                first = fusion[l1, rraw[:3]]
                second = fusion[l2, rraw[3:6]]
                third = fusion[l3, rraw[6:]]
                for j1, c1, C1, u in first:
                    for j2, c2, C2, v in second:
                        partial = prefactor*u*v
                        for j3, c3, C3, w in third:
                            factor = singlet.get((c1, c2, c3, C1, C2, C3), 0)
                            if factor:
                                sums[j1, j2, j3, c1, c2, c3] += partial*w*factor
        result = {}
        denominator = lden*rden*self.raw_fusion_den**3
        R = left[-2]
        for key, value in sums.items():
            if value:
                require(key in FOURIER_KEYS, "direct image key")
                result[key] = F((R+1)*value, denominator*self.singlet_den[key[3:]])
        return result


def write_local(path, algebra):
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(LOCAL_HEADER)
        for key, value in sorted(algebra.lambdas.items()):
            writer.writerow((*key, value.numerator, value.denominator))


def write_image(writer, left, right, image):
    for key, value in sorted(image.items()):
        writer.writerow((*left, *right, *key, value.numerator, value.denominator))


def controls(output, groups, algebra, projection):
    linear_count = 0
    for key in groups[0]:
        raw = {raw: scale(ONE, value) for raw, value in raw_center(key, algebra).items()}
        image = mean_to_fourier(raw)
        require(image == {key[:6]: ONE}, "direct linear invariant normalization")
        linear_count += 1

    # Same fixed wrong-center-metric mutation as the primary.
    metric_color = (2, 2, 0, 0, 0, 0)
    correct = projection.project_color_pair(metric_color, metric_color).get((0, 0, 0), F(0))
    wrong = projection.project_color_pair(metric_color, metric_color, embedding=True).get(
        (0, 0, 0), F(0))
    require(correct != wrong, "wrong center metric mutation invisible")

    count = 0
    odd = None
    direct_file = output / "selected-direct.csv"
    with direct_file.open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(PAIR_HEADER)
        for left, right in sorted(SELECTED, key=lambda pair: (pair[0][-2], *pair)):
            R = left[-2]
            require(left in groups[R] and right in groups[R], "selected control key invalid")
            direct = projection.direct_image(left, right)
            factorized = projection.factor_image(left, right)
            require(direct == factorized, "selected direct original-entry image mismatch")
            if (left, right) == ODD:
                odd = direct.get(ODD_TARGET, F(0))
                require(odd != 0, "missing odd orientation")
                require(direct != {key: value/(R+1) for key, value in factorized.items()},
                        "dimension-factor mutation invisible")
            write_image(writer, left, right, direct)
            count += 1
            print(f"direct control R={R}, nonzero entries={len(direct)}", flush=True)
    require(count == 8 and odd is not None and linear_count == 99, "control count")
    return {
        "complete_local_product_checks": 196,
        "local_map_compositions": 28,
        "linear_invariant_controls": linear_count,
        "selected_direct_columns": count,
        "selected_logical_entries": count*len(FOURIER_KEYS),
        "odd_orientation_coefficient": str(odd),
        "wrong_center_dual_correct_factor": str(correct),
        "wrong_center_dual_mutated_factor": str(wrong),
        "wrong_center_dual_detected": True,
        "dimension_factor_mutation_detected": True,
        "selected_direct_sha256": digest(direct_file),
    }


def full_map(output, groups, projection):
    total = 0
    nonempty = 0
    nonzero = 0
    path = output / "pair-to-fourier.csv"
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(PAIR_HEADER)
        for R, group in groups.items():
            group_nonzero = 0
            for left in group:
                for right in group:
                    image = projection.factor_image(left, right)
                    require(all(image.values()), "stored zero coefficient")
                    write_image(writer, left, right, image)
                    total += 1
                    nonempty += bool(image)
                    nonzero += len(image)
                    group_nonzero += len(image)
            print(f"R={R}: {len(group)**2} columns, {group_nonzero} nonzeros", flush=True)
    require(total == 96068, "complete logical map coverage")
    return {
        "complete_local_product_checks": 196,
        "local_map_compositions": 28,
        "center_keys": 630,
        "logical_pair_keys": total,
        "logical_fourier_keys": len(FOURIER_KEYS),
        "logical_entries": total*len(FOURIER_KEYS),
        "nonempty_pair_keys": nonempty,
        "sparse_map_count": nonzero,
        "color_network_cache": projection.color_network.cache_info()._asdict(),
        "pair_to_fourier_sha256": digest(path),
    }


def run(mode, output):
    output.mkdir()
    groups = center_groups()
    algebra = LocalAlgebra()
    projection = Projection(algebra)
    local_path = output / "local-reduced.csv"
    write_local(local_path, algebra)
    print("196 local products and 28 local map compositions verified", flush=True)
    if mode == "controls":
        manifest = controls(output, groups, algebra, projection)
    else:
        manifest = full_map(output, groups, projection)
    manifest.update({
        "cap": K,
        "local_reduced_count": len(algebra.lambdas),
        "local_reduced_sha256": digest(local_path),
    })
    with (output / "manifest.json").open("x") as stream:
        json.dump(manifest, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print(json.dumps(manifest, sort_keys=True), flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("controls", "map"):
        raise SystemExit("usage: f7b_independent_cap2_map.py controls|map NEW_DIRECTORY")
    run(sys.argv[1], Path(sys.argv[2]))
