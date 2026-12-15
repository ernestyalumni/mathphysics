import itertools
import struct
import sys
from array import array
from fractions import Fraction
from math import isqrt


def cube_link_permutations():
    permutations = []
    for axes in itertools.permutations(range(3)):
        for mask in range(8):
            permutation = []
            for e in range(12):
                axis, code = divmod(e, 4)
                b = (axis + 1) % 3
                c = (axis + 2) % 3
                vertex = ((code & 1) << b) | (((code >> 1) & 1) << c)

                transformed_vertex = 0
                for old_axis in range(3):
                    transformed_vertex |= (
                        (vertex >> old_axis) & 1
                    ) << axes[old_axis]
                transformed_vertex ^= mask

                new_axis = axes[axis]
                nb = (new_axis + 1) % 3
                nc = (new_axis + 2) % 3
                new_code = (
                    ((transformed_vertex >> nb) & 1)
                    + 2 * ((transformed_vertex >> nc) & 1)
                )
                permutation.append(4 * new_axis + new_code)

            if sorted(permutation) != list(range(12)):
                raise RuntimeError("invalid cube link permutation")
            permutations.append(tuple(permutation))

    if len(permutations) != 48 or len(set(permutations)) != 48:
        raise RuntimeError("cube symmetry group does not have 48 actions")
    return permutations


def permute_word(word, shifts):
    result = 0
    for old_shift, new_shift in shifts:
        result |= ((word >> old_shift) & 15) << new_shift
    return result


def group_states(labels):
    permutations = cube_link_permutations()
    shifts = [
        tuple((4 * e, 4 * permutation[e]) for e in range(12))
        for permutation in permutations
    ]

    group_ids = {}
    groups = []
    group_external = []
    external_rows = array("I")

    for index, word in enumerate(labels):
        if word >= 1 << 48:
            raise ValueError("state word contains bits outside its twelve labels")

        degree = sum((word >> shift) & 15 for shift in range(0, 48, 4))
        is_external = degree <= 20
        if is_external:
            external_rows.append(index)

        canonical = min(permute_word(word, item) for item in shifts)
        group_id = group_ids.get(canonical)
        if group_id is None:
            group_ids[canonical] = len(groups)
            groups.append([index])
            group_external.append(is_external)
        else:
            if group_external[group_id] != is_external:
                raise ValueError("inconsistent degree within an orbit")
            groups[group_id].append(index)

    for group in groups:
        if len(group) > 48 or 48 % len(group) != 0:
            raise ValueError("orbit size does not divide 48")

    representatives = array(
        "I",
        [
            group[0]
            for group, is_external in zip(groups, group_external)
            if is_external
        ],
    )

    boundary_offsets = array("I", [0])
    boundary_indices = array("I")
    for group, is_external in zip(groups, group_external):
        if not is_external:
            boundary_indices.extend(group)
            boundary_offsets.append(len(boundary_indices))

    if len(external_rows) + len(boundary_indices) != len(labels):
        raise RuntimeError("external/boundary partition is incomplete")

    return (
        representatives,
        external_rows,
        boundary_offsets,
        boundary_indices,
    )


def make_weight_sequences():
    betas = (
        (1, 2),
        (1, 1),
        (3, 2),
        (2, 1),
        (9, 4),
        (11949, 5000),
        (5, 2),
        (11, 4),
        (3, 1),
        (4, 1),
    )

    sequences = []
    for numerator, denominator in betas:
        t = Fraction(6 * numerator, denominator)
        terms = [Fraction(1)]
        for k in range(1, 202):
            terms.append(terms[-1] * t / k)

        normalization = (
            sum(terms[:201], Fraction(0))
            + terms[201] / (1 - t / 202)
        )

        weights = array("q")
        for k in range(81):
            scaled = (1 << 60) * terms[k] / normalization
            weight = scaled.numerator // scaled.denominator
            if not 0 <= weight < 1 << 63:
                raise RuntimeError("weight does not fit signed int64")
            weights.append(weight)
        sequences.append(weights)

    return sequences


def write_array(output, values):
    if sys.byteorder == "little":
        values.tofile(output)
    else:
        swapped = array(values.typecode, values)
        swapped.byteswap()
        swapped.tofile(output)


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: program input_path")
    if (
        array("I").itemsize != 4
        or array("i").itemsize != 4
        or array("q").itemsize != 8
    ):
        raise RuntimeError("required array element sizes are unavailable")

    with open(sys.argv[1], "rb") as input_file:
        data = input_file.read()

    if len(data) < 8:
        raise ValueError("input is truncated")
    n = struct.unpack_from("<Q", data, 0)[0]
    if n > 0xFFFFFFFF:
        raise ValueError("n does not fit the output u32 size")

    labels_end = 8 + 8 * n
    if labels_end > len(data):
        raise ValueError("input is truncated within state labels")
    edge_bytes = len(data) - labels_end
    if edge_bytes % 16:
        raise ValueError("input has trailing bytes or a truncated edge")
    m = edge_bytes // 16
    if m > 0xFFFFFFFF:
        raise ValueError("m does not fit the output u32 size")

    if n:
        labels = struct.unpack_from("<%dQ" % n, data, 8)
    else:
        labels = ()

    (
        representatives,
        external_rows,
        boundary_offsets,
        boundary_indices,
    ) = group_states(labels)
    del labels

    input_sources = array("I")
    input_targets = array("I")
    numerators = array("i")
    denominators = array("I")

    edge_view = memoryview(data)[labels_end:]
    for source, target, numerator, denominator in struct.iter_unpack(
        "<IIiI", edge_view
    ):
        if source >= n or target >= n:
            raise ValueError("edge endpoint is outside the state range")
        if denominator == 0:
            raise ValueError("zero edge denominator")
        input_sources.append(source)
        input_targets.append(target)
        numerators.append(numerator)
        denominators.append(denominator)

    del edge_view
    del data
    if len(input_sources) != m:
        raise RuntimeError("incorrect edge count")

    pair_index = {}
    counts = array("I", [0]) * n
    for i in range(m):
        source = input_sources[i]
        target = input_targets[i]
        key = source * n + target
        if key in pair_index:
            raise ValueError("duplicate directed source/target pair")
        pair_index[key] = i
        counts[target] += 1

    offsets = array("I", [0]) * (n + 1)
    total = 0
    for row in range(n):
        total += counts[row]
        offsets[row + 1] = total
    if total != m or offsets[0] != 0 or offsets[-1] != m:
        raise RuntimeError("invalid CSR offsets")

    cursor = array("I", offsets[:-1])
    order = array("I", [0]) * m
    for i in range(m):
        target = input_targets[i]
        position = cursor[target]
        order[position] = i
        cursor[target] = position + 1

    csr_sources = array("I")
    coefficients = array("q")

    for row in range(n):
        ids = list(order[offsets[row]:offsets[row + 1]])
        ids.sort(key=input_sources.__getitem__)
        previous_source = -1

        for i in ids:
            source = input_sources[i]
            target = input_targets[i]
            if target != row or source <= previous_source:
                raise RuntimeError("CSR sources are not strictly increasing")
            previous_source = source

            reverse = pair_index.get(target * n + source)
            if reverse is None:
                raise ValueError("missing reverse edge")

            p = numerators[i]
            q = denominators[i]
            r = numerators[reverse]
            s = denominators[reverse]
            if (p < 0) != (r < 0) or (p > 0) != (r > 0):
                raise ValueError("reverse edges do not have the same sign")

            product_numerator = abs(p) * abs(r)
            product_denominator = q * s
            magnitude = isqrt(
                (1 << 120) * product_numerator * product_denominator
            ) // (12 * product_denominator)
            coefficient = -magnitude if p < 0 else magnitude

            if not -(1 << 63) <= coefficient < 1 << 63:
                raise ValueError("coefficient does not fit signed int64")
            csr_sources.append(source)
            coefficients.append(coefficient)

        del ids

    if len(csr_sources) != m or len(coefficients) != m:
        raise RuntimeError("incorrect CSR output size")

    del pair_index
    del counts
    del cursor
    del order
    del input_sources
    del input_targets
    del numerators
    del denominators

    weight_sequences = make_weight_sequences()
    if len(weight_sequences) != 10 or any(
        len(sequence) != 81 for sequence in weight_sequences
    ):
        raise RuntimeError("incorrect weight sequence sizes")

    header = struct.pack(
        "<8I",
        n,
        m,
        len(representatives),
        len(external_rows),
        len(boundary_offsets) - 1,
        len(boundary_indices),
        80,
        10,
    )

    with open("alternate.bin", "wb") as output:
        output.write(header)
        write_array(output, offsets)
        write_array(output, csr_sources)
        write_array(output, coefficients)
        write_array(output, representatives)
        write_array(output, external_rows)
        write_array(output, boundary_offsets)
        write_array(output, boundary_indices)
        for sequence in weight_sequences:
            write_array(output, sequence)


if __name__ == "__main__":
    main()
