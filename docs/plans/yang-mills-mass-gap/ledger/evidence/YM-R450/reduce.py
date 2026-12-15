#!/usr/bin/env python3
"""Stream registered R450 affine records and reduce the exact conditional moments."""

import argparse
from contextlib import ExitStack
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from itertools import combinations
import sys
from time import perf_counter


AXES = tuple(range(4))
PLANES = tuple(combinations(AXES, 2))
TWIST_COUNT = 1 << len(PLANES)
TWISTS = tuple(range(TWIST_COUNT))
ALL_TWISTS = (1 << TWIST_COUNT) - 1
FIELDS = range(3)
WEIGHTS = (2, 3)
STATIC_PLANES = tuple(index for index, (_, j) in enumerate(PLANES) if j < 3)
CYCLE_PLANES = tuple(index for index, (_, j) in enumerate(PLANES) if j == 3)
LIFTS = (
    (2, 0, 0, 0), (0, 2, 0, 0), (0, 0, 2, 0), (0, 0, 0, 2),
    (1, 1, 1, 1), (1, 1, -1, 1),
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def set_bits(word):
    while word:
        bit = word & -word
        yield bit.bit_length() - 1
        word ^= bit


def parity(word):
    return word.bit_count() & 1


def walsh(values):
    output = list(values)
    stride = 1
    while stride < len(output):
        for base in range(0, len(output), 2 * stride):
            for pos in range(base, base + stride):
                lo, hi = output[pos], output[pos + stride]
                output[pos], output[pos + stride] = lo + hi, lo - hi
        stride *= 2
    return tuple(output)


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def conjugate(value):
    a, b, c, d = value
    return a, -b, -c, -d


@dataclass(frozen=True)
class Geometry:
    length: int
    face_links: tuple
    plane_words: tuple
    twist_words: tuple
    curvature_counts: dict


def geometry(length):
    face_links = []
    link_words = []
    plane_words = [0] * len(PLANES)
    stack_words = [0] * len(PLANES)
    for site in range(length):
        for plane, (i, j) in enumerate(PLANES):
            face = len(PLANES) * site + plane
            next_i = (site + 1) % length if i == 3 else site
            next_j = (site + 1) % length if j == 3 else site
            links = 4 * site + i, 4 * next_i + j, 4 * next_j + i, 4 * site + j
            word = 0
            for link in links:
                word ^= 1 << link
            face_links.append(links)
            link_words.append(word)
            plane_words[plane] |= 1 << face
            if j < 3 or site == length - 1:
                stack_words[plane] |= 1 << face
            expected = (0 if j < 3 else
                        (1 << (4 * site + i)) ^ (1 << (4 * ((site + 1) % length) + i)))
            require(word == expected, "indexed center occurrences disagree with the cycle check")
    twist_words = tuple(sum(stack_words[plane] for plane in set_bits(mask)) for mask in TWISTS)
    counts = {}
    for word in range(1 << (4 * length)):
        curvature = sum(parity(word & incidence) << face
                        for face, incidence in enumerate(link_words))
        counts[curvature] = counts.get(curvature, 0) + 1
    require(len(counts) == 1 << (3 * (length - 1))
            and set(counts.values()) == {1 << (length + 3)},
            f"L={length}: direct links did not give three even-parity cycle images")
    return Geometry(length, tuple(face_links), tuple(plane_words), twist_words, counts)


def plaquette_signs(shape, field):
    if field == 0:
        links = (LIFTS[0],) * (4 * shape.length)
    else:
        links = tuple(
            LIFTS[((2 * field + 1) * site + (field + 1) * axis + site * axis + field) % 6]
            for site in range(shape.length) for axis in AXES
        )
    halves = units = negatives = 0
    for face, (a, b, c, d) in enumerate(shape.face_links):
        forward = multiply(links[a], links[b])
        backward = multiply(conjugate(links[c]), conjugate(links[d]))
        quaternion = multiply(forward, backward)
        scalar = quaternion[0]
        require(scalar in (0, 8, -8, 16, -16) and sum(value**2 for value in quaternion) == 256,
                f"L={shape.length} field={field} face={face}: invalid integer quaternion")
        bit = 1 << face
        if abs(scalar) == 8:
            halves |= bit
        if abs(scalar) == 16:
            units |= bit
        if scalar < 0:
            negatives |= bit
    return halves, units, negatives


@cache
def coset_mask(fixed, value):
    return sum(1 << twist for twist in TWISTS if twist & fixed == value)


def expected_affine(shape, active, signs):
    """Independent special-geometry formula for every active mask in these fixtures."""
    fixed = value = rank = 0
    consistent = True
    for plane in STATIC_PLANES:
        selected = active & shape.plane_words[plane]
        if selected:
            negative = selected & signs
            if negative and negative != selected:
                consistent = False
            fixed |= 1 << plane
            if negative:
                value |= 1 << plane
    for plane in CYCLE_PLANES:
        selected = active & shape.plane_words[plane]
        count = selected.bit_count()
        closed_cycle = count == shape.length
        rank += count - int(closed_cycle)
        if closed_cycle:
            fixed |= 1 << plane
            value |= parity(selected & signs) << plane
    allowed = coset_mask(fixed, value) if consistent else 0
    return rank, allowed, fixed, value


@cache
def affine_fourier(allowed, fixed, value):
    size = allowed.bit_count()
    require(size == 1 << (6 - fixed.bit_count()) and not value & ~fixed,
            "affine fiber has invalid dimension or offset")
    members = set(set_bits(allowed))
    kernel = {point ^ value for point in members}
    require(0 in kernel and all(a ^ b in kernel for a in kernel for b in kernel),
            "allowed twist set is not an affine translate")
    indicator = tuple(int(twist in members) for twist in TWISTS)
    coefficients = walsh(indicator)
    expected = tuple(
        0 if h & ~fixed else (-size if parity(h & value) else size) for h in TWISTS
    )
    require(coefficients == expected and walsh(coefficients) == tuple(TWIST_COUNT * v for v in indicator)
            and sum(coefficient**2 for coefficient in coefficients) == TWIST_COUNT * size,
            "affine Walsh inversion, annihilator, or Parseval check failed")
    return coefficients


@cache
def swap_columns(allowed):
    output = 0
    for twist in set_bits(allowed):
        different = (twist & 1) ^ ((twist >> 5) & 1)
        changed = twist ^ (different * ((1 << 5) | 1))
        output |= 1 << changed
    return output


class Reader:
    def __init__(self, file):
        self.file = file
        self.line = 0

    def read(self, key):
        self.line += 1
        fields = self.file.readline().split()
        require(len(fields) == 5 and all(field.isascii() and field.isdecimal() for field in fields),
                f"{self.file.name}:{self.line}: expected five unsigned decimal integers")
        length, field, active, rank, allowed = map(int, fields)
        require((length, field, active) == key,
                f"{self.file.name}:{self.line}: expected key {key}, got {(length, field, active)}")
        require(0 <= rank <= min(4 * length, active.bit_count()) and 0 <= allowed <= ALL_TWISTS,
                f"{self.file.name}:{self.line}: invalid rank or 64-bit mask at {key}")
        return rank, allowed

    def finish(self):
        require(not self.file.readline(), f"{self.file.name}:{self.line + 1}: extra record")


def direct_partitions(shape, half, unit, signs, q):
    """Direct link-center sum, grouping only words with identical face curvature."""
    powers = tuple(q**index for index in range(4 * len(shape.face_links) + 1))
    values = []
    for twist in shape.twist_words:
        total = 0
        for curvature, count in shape.curvature_counts.items():
            incompatible = curvature ^ twist ^ signs
            compatible_half = (half & ~incompatible).bit_count()
            compatible_unit = (unit & ~incompatible).bit_count()
            total += count * powers[2 * compatible_half + 4 * compatible_unit]
        values.append(total)
    return tuple(values)


@dataclass(frozen=True)
class Moments:
    partitions: tuple
    first: tuple
    raw_second: tuple
    rb_second: tuple
    total: int
    ordinary_first: int
    ordinary_raw_second: int
    ordinary_rb_second: int


def exact_moments(grouped, tags, direct, link_count, label):
    partitions = [0] * TWIST_COUNT
    first = [0] * TWIST_COUNT
    rb_second = [0] * TWIST_COUNT
    rb_second_by_constraints = [0] * TWIST_COUNT
    ordinary_first = ordinary_rb_second = ordinary_rb_by_constraints = 0
    for allowed, weight in grouped.items():
        fixed, value = tags[allowed]
        size = allowed.bit_count()
        for twist in set_bits(allowed):
            partitions[twist] += weight
        coefficients = affine_fourier(allowed, fixed, value)
        for h, coefficient in enumerate(coefficients):
            first[h] += weight * coefficient
            rb_second[h] += weight * (coefficient**2 // size)
            if not h & ~fixed:
                rb_second_by_constraints[h] += weight * size
        if allowed & 1:
            ordinary_first += TWIST_COUNT * weight
            ordinary_rb_second += weight * TWIST_COUNT**2 // size
        if value == 0:
            ordinary_rb_by_constraints += weight * TWIST_COUNT * (1 << fixed.bit_count())

    for twist, (expanded, independent) in enumerate(zip(partitions, direct)):
        require(expanded == independent,
                f"{label} twist={twist}: expanded partition disagrees with direct link sum")
    total = sum(direct)
    require(total > 0 and all(value > 0 for value in direct),
            f"{label}: nonpositive direct partition")
    raw_second = (total,) * TWIST_COUNT
    independent_first = tuple(sum(-v if parity(h & twist) else v for twist, v in enumerate(direct))
                              for h in TWISTS)
    require(tuple(first) == independent_first and walsh(direct) == independent_first
            and first[0] == total and sum(value**2 for value in first) == TWIST_COUNT * sum(v**2 for v in direct),
            f"{label}: signed moments disagree with direct sums or Walsh orthogonality")
    require(rb_second == rb_second_by_constraints and
            sum(rb_second) == TWIST_COUNT * sum(grouped.values()),
            f"{label}: conditional second moments disagree with the affine constraints or Parseval")
    empty_activity_mass = TWIST_COUNT << link_count
    require(rb_second[0] == total and all(
        first[h]**2 <= total * rb_second[h] and total - rb_second[h] >= empty_activity_mass
        for h in TWISTS[1:]
    ), f"{label}: nontrivial sign variance drop failed")
    ordinary_raw_second = TWIST_COUNT**2 * direct[0]
    require(ordinary_first == TWIST_COUNT * direct[0] and
            ordinary_rb_second == ordinary_rb_by_constraints and
            ordinary_first**2 <= total * ordinary_rb_second and
            ordinary_raw_second - ordinary_rb_second >= (TWIST_COUNT - 1) * empty_activity_mass,
            f"{label}: ordinary first/second moment or variance drop failed")
    return Moments(tuple(partitions), tuple(first), raw_second, tuple(rb_second), total,
                   ordinary_first, ordinary_raw_second, ordinary_rb_second)


def field_groups(shape, field, readers, mutant):
    half, unit, signs = plaquette_signs(shape, field)
    groups = {q: {} for q in WEIGHTS}
    tags = {}
    witness = None
    changed = empty = empty_positive_weight = inactive_weight = 0
    faces = len(shape.face_links)
    weight_table = {
        q: tuple(tuple((q**2 - 1)**i * (q**4 - 1)**j for j in range(unit.bit_count() + 1))
                 for i in range(half.bit_count() + 1))
        for q in WEIGHTS
    }
    for active in range(1 << faces):
        key = shape.length, field, active
        rank, allowed = readers[0].read(key)
        for reader in readers[1:]:
            require(reader.read(key) == (rank, allowed), f"{reader.file.name}: readers disagree at {key}")
        want_rank, want_allowed, fixed, value = expected_affine(shape, active, signs)
        require((rank, allowed) == (want_rank, want_allowed),
                f"{key}: reader pair rank={rank}, S={allowed} disagrees with cycle/plane "
                f"rank={want_rank}, S={want_allowed}")
        if not active:
            require(rank == 0 and allowed == ALL_TWISTS, f"{key}: empty active mask is not unrestricted")
        if mutant is not None:
            mutant_rank, mutant_allowed = mutant.read(key)
            require((mutant_rank, mutant_allowed) == (rank, swap_columns(allowed)),
                    f"{key}: mutant file does not match the registered 01/23 column swap")
            changed += int(mutant_allowed != allowed)
            if key == (1, 0, 1):
                require(allowed == coset_mask(1, 0) and mutant_allowed == coset_mask(1 << 5, 0)
                        and mutant_allowed != allowed,
                        "identity single-face mutant did not change its allowed set")
                witness = allowed, mutant_allowed
        nonzero_weight = not active & ~(half | unit)
        inactive_weight += int(not nonzero_weight)
        if not allowed:
            empty += 1
            empty_positive_weight += int(nonzero_weight)
            continue
        if allowed not in tags:
            affine_fourier(allowed, fixed, value)
            tags[allowed] = fixed, value
        else:
            require(tags[allowed] == (fixed, value), f"{key}: repeated coset disagrees on fixed bits")
        if not nonzero_weight:
            continue
        count_half = (active & half).bit_count()
        count_unit = (active & unit).bit_count()
        for q, grouped in groups.items():
            weight = weight_table[q][count_half][count_unit] << (4 * shape.length - rank)
            grouped[allowed] = grouped.get(allowed, 0) + weight
    return groups, tags, (half, unit, signs), (empty, empty_positive_weight, inactive_weight, changed, witness)


def report(q, length, field, moments, details):
    drops = tuple(Fraction(moments.raw_second[h] - moments.rb_second[h], moments.total)
                  for h in TWISTS[1:])
    low, high = min(drops), max(drops)
    ordinary_drop = Fraction(moments.ordinary_raw_second - moments.ordinary_rb_second, moments.total)
    print(f"q={q} L={length} field={field} partitions=64 signs=64+ordinary "
          f"sign_drop_min={low} h={drops.index(low) + 1} "
          f"sign_drop_max={high} h={drops.index(high) + 1} ordinary_drop={ordinary_drop}")
    if details:
        for twist, value in enumerate(moments.partitions):
            print("partition", q, length, field, twist, value)
        for h in TWISTS:
            print("moment", q, length, field, h, moments.total,
                  moments.first[h], moments.raw_second[h], moments.rb_second[h])
        print("ordinary", q, length, field, moments.total, moments.ordinary_first,
              moments.ordinary_raw_second, moments.ordinary_rb_second)
    return low, high, ordinary_drop


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rows", nargs="+", help="two or three normal exact readers, same key order")
    parser.add_argument("--mutant", required=True, help="registered pilot-format 01/23 swap file")
    parser.add_argument("--pilot", action="store_true", help="use the length-one and length-two fixtures")
    parser.add_argument("--details", action="store_true", help="print every exact partition and moment numerator")
    parser.add_argument("--timings", action="store_true", help="print elapsed reduction times on stderr")
    args = parser.parse_args()
    if len(args.rows) not in (2, 3):
        parser.error("supply two or three exact reader files")

    low_signs = []
    high_signs = []
    ordinary = []
    changed = row_count = empty_count = 0
    witness = None
    with ExitStack() as files:
        readers = tuple(Reader(files.enter_context(open(path, encoding="ascii"))) for path in args.rows)
        mutant = Reader(files.enter_context(open(args.mutant, encoding="ascii")))
        for length in range(1, 3 if args.pilot else 4):
            shape = geometry(length)
            for field in FIELDS:
                started = perf_counter()
                groups, tags, phases, counts = field_groups(shape, field, readers, mutant if length <= 2 else None)
                empty, empty_positive_weight, inactive_weight, edits, current_witness = counts
                changed += edits
                empty_count += empty
                row_count += 1 << len(shape.face_links)
                if current_witness is not None:
                    witness = current_witness
                print(f"L={length} field={field} empty={empty} "
                      f"empty_positive_weight={empty_positive_weight} zero_weight_masks={inactive_weight} "
                      f"cosets={len(tags)}")
                for q in WEIGHTS:
                    direct = direct_partitions(shape, *phases, q)
                    label = f"q={q} L={length} field={field}"
                    moments = exact_moments(groups[q], tags, direct, 4 * length, label)
                    lo, hi, ordinary_drop = report(q, length, field, moments, args.details)
                    low_signs.append((lo, q, length, field))
                    high_signs.append((hi, q, length, field))
                    ordinary.append((ordinary_drop, q, length, field))
                if args.timings:
                    print(f"time L={length} field={field} {perf_counter() - started:.6f}", file=sys.stderr)
        for reader in (*readers, mutant):
            reader.finish()

    require(row_count == (12480 if args.pilot else 798912) and witness is not None and changed > 0,
            "registered row count or swapped-column witness missing")
    print(f"rows={row_count} readers={len(args.rows)} compared_partitions={768 if args.pilot else 1152} "
          f"empty={empty_count} mutant=wrong-01-23:rejected changed_pilot_rows={changed} "
          f"identity_single_face={witness[0]}->{witness[1]}")
    print("exact_drop_extrema", "coordinates=(value,q,L,field)",
          "sign_min", *min(low_signs), "sign_max", *max(high_signs),
          "ordinary_min", *min(ordinary), "ordinary_max", *max(ordinary))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(2) from error
