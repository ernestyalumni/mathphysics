"""L4a. Independent common-denominator construction by Kimi K3.1 Pro via Pi."""
import math
import struct
import sys

SCALE = 1 << 60
NEW_PARAMETERS = (
    5000, 7500, 10000, 12500, 15000, 17500, 20000, 22500, 23898,
    25000, 27500, 30000, 31000, 32000, 33000, 34000, 35000, 36000,
    37000, 37500, 38000, 38500, 39000, 39250, 39500, 39750, 40000,
)
OLD_PARAMETERS = (
    5000, 10000, 15000, 20000, 22500, 23898, 25000, 27500, 30000, 40000,
)

FACTORIALS = [1]
for _i in range(1, 202):
    FACTORIALS.append(FACTORIALS[-1] * _i)


def calculate_weight_row(parameter):
    # x = parameter/10000 and t = 6*x = r/s, exactly.
    r = 3 * parameter
    s = 5000
    divisor = math.gcd(r, s)
    r //= divisor
    s //= divisor

    # All terms share C = 201! * s**201:
    # terms[i] = C*w_i = (201!/i!) * r**i * s**(201-i).
    terms = [
        (FACTORIALS[201] // FACTORIALS[i])
        * pow(r, i)
        * pow(s, 201 - i)
        for i in range(202)
    ]
    subtotal = sum(terms[:201])
    tail_factor = 202 * s - r
    truncation_factor = 82 * s - r
    if tail_factor <= 0 or truncation_factor <= 0:
        raise ArithmeticError("invalid rational denominator")

    # U = denominator/(C*tail_factor), hence w_i/U =
    # terms[i]*tail_factor/denominator.
    denominator = subtotal * tail_factor + terms[201] * 202 * s
    if denominator <= 0:
        raise ArithmeticError("nonpositive normalization")

    if (SCALE * terms[81] * 82 * s
            > 8 * truncation_factor * subtotal):
        raise ArithmeticError("weight truncation validation failed")

    row = tuple(
        SCALE * terms[i] * tail_factor // denominator
        for i in range(81)
    ) + (0,)

    if any(value < 0 or value > SCALE for value in row):
        raise ArithmeticError("weight outside fixed-point range")
    if not 0 <= sum(row) <= SCALE:
        raise ArithmeticError("weight sum outside fixed-point range")
    return row


def read_groups(path, n):
    degrees = [None] * n
    groups = []

    with open(path, "r", encoding="utf-8") as source:
        for line_number, line in enumerate(source, 1):
            fields = line.split()
            if not fields:
                continue
            try:
                degree = int(fields[0])
                count = int(fields[1])
                members = [int(value) for value in fields[2:]]
            except (ValueError, IndexError) as exc:
                raise ValueError(
                    "invalid group file line %d" % line_number
                ) from exc

            if degree < 0 or count <= 0 or len(members) != count:
                raise ValueError("invalid group at line %d" % line_number)
            if 48 % count != 0:
                raise ValueError("group size does not divide 48")

            for member in members:
                if member < 0 or member >= n:
                    raise ValueError("member index outside row range")
                if degrees[member] is not None:
                    raise ValueError("row assigned a degree more than once")
                degrees[member] = degree

            groups.append((degree, tuple(members)))

    if any(degree is None for degree in degrees):
        raise ValueError("not every row has a degree assignment")
    return degrees, groups


def pack_indices(values):
    return struct.pack("<%dI" % len(values), *values)


def main():
    if len(sys.argv) != 4:
        raise ValueError("usage: script old-binary groups-text new-binary")

    if any(p <= 0 for p in NEW_PARAMETERS + OLD_PARAMETERS):
        raise ValueError("parameters must be positive")
    if any(x >= y for x, y in zip(NEW_PARAMETERS, NEW_PARAMETERS[1:])):
        raise ValueError("new parameter grid is not increasing")
    if any(x >= y for x, y in zip(OLD_PARAMETERS, OLD_PARAMETERS[1:])):
        raise ValueError("old parameter grid is not increasing")
    if any(p not in NEW_PARAMETERS for p in OLD_PARAMETERS):
        raise ValueError("old parameter is absent from new grid")

    # Calculate every new row independently before inspecting old weights.
    new_rows = tuple(calculate_weight_row(p) for p in NEW_PARAMETERS)
    old_positions = [NEW_PARAMETERS.index(p) for p in OLD_PARAMETERS]

    with open(sys.argv[1], "rb") as source:
        data = source.read()
    if len(data) < 32:
        raise ValueError("truncated header")

    n, m, g, a, h, l, k, b = struct.unpack_from("<8I", data, 0)
    if (g, a, k, b) != (291, 8168, 81, 10):
        raise ValueError("unexpected old header constants")

    csr_size = 4 * (n + 1) + 12 * m
    seed_offset = 32 + csr_size
    observed_offset = seed_offset + 4 * g
    middle_offset = observed_offset + 4 * a
    middle_size = 4 * (h + 1 + l)
    weights_offset = middle_offset + middle_size
    weight_layout = struct.Struct("<%dq" % (k + 1))
    expected_size = weights_offset + b * weight_layout.size
    if len(data) != expected_size:
        raise ValueError("truncated file or trailing bytes")

    seeds = list(struct.unpack_from("<%dI" % g, data, seed_offset))
    observed = list(struct.unpack_from("<%dI" % a, data, observed_offset))
    if any(row >= n for row in seeds + observed):
        raise ValueError("seed or observed row outside row range")

    degrees, groups = read_groups(sys.argv[2], n)

    expected_seeds = [
        min(members) for degree, members in groups if degree <= 20
    ]
    if seeds != expected_seeds:
        raise ValueError("old seeds are not ordered group minima")

    expected_observed = [
        row for row, degree in enumerate(degrees) if degree <= 20
    ]
    if observed != expected_observed:
        raise ValueError("old observed rows are inconsistent")

    new_seeds = [row for row in seeds if degrees[row] <= 16]
    new_observed = [row for row in observed if degrees[row] <= 16]
    if len(new_observed) != 1922:
        raise ValueError("new observed row count is not 1922")

    old_rows = [
        weight_layout.unpack_from(data, weights_offset + i * weight_layout.size)
        for i in range(b)
    ]
    for old_index, new_index in enumerate(old_positions):
        if old_rows[old_index] != new_rows[new_index]:
            raise ValueError("reconstructed weights differ at an old point")

    parts = [
        struct.pack(
            "<8I", n, m, len(new_seeds), len(new_observed),
            h, l, k, len(new_rows),
        ),
        data[32:seed_offset],
        pack_indices(new_seeds),
        pack_indices(new_observed),
        data[middle_offset:weights_offset],
    ]
    parts.extend(weight_layout.pack(*row) for row in new_rows)
    output = b"".join(parts)

    expected_output_size = (
        32 + csr_size + 4 * len(new_seeds) + 4 * len(new_observed)
        + middle_size + len(new_rows) * weight_layout.size
    )
    if len(output) != expected_output_size:
        raise RuntimeError("internal output size inconsistency")

    with open(sys.argv[3], "xb") as destination:
        if destination.write(output) != len(output):
            raise OSError("short write")


if __name__ == "__main__":
    main()
