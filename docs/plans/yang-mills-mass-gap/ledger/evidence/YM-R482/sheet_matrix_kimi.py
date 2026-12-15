#!/usr/bin/env python3
"""R482 adapter of Kimi's R470 independent matrix reader.

Source snapshot 2469a98b, Git blob ba4a97c23e993275ac897bb81b047b26fef51f30.
The R482 run key, schedule and bias follow registration 1945d40e.
Sheet rows carry both biased endpoint posteriors for the downstream aggregate.
"""
import argparse
import math
import re
import sys

LABEL_XOR = 0x174BE963A8C0536D
MASK32 = 0xFFFFFFFF
MASK64 = 0xFFFFFFFFFFFFFFFF
PROB_TOL = 2.0e-11
BETA0_TOL = 2.0e-15
DECIMAL = re.compile(r"([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+))([eE][+-]?[0-9]+)?")

CELL_PARAMETERS = {
    0: (0.0, 64, 32, 4),
    1: (0.5, 1024, 256, 8),
    2: (2.3898, 65536, 2048, 64),
}

FROZEN_BIAS_CENTS = (
    0, 115, 217, 320, 368, 433, 468, 491, 460,
    497, 490, 479, 403, 364, 290, 198, 90,
)


class ReaderError(Exception):
    pass


def require(condition, message):
    if not condition:
        raise ReaderError(message)


def parse_int(token, name):
    require(token.isascii() and token.isdecimal(), "invalid integer for " + name)
    return int(token, 10)


def parse_float(token, name, *, precise=False, scientific=False):
    match = DECIMAL.fullmatch(token)
    require(match is not None, "invalid binary64 decimal for " + name)
    if scientific:
        require(match[2] is not None, "expected scientific notation for " + name)
    if precise:
        digits = match[1].lstrip("+-").replace(".", "")
        require(len(digits.lstrip("0") or digits) >= 17,
                "fewer than 17 significant decimal digits for " + name)
    value = float(token)
    require(math.isfinite(value), "non-finite binary64 value for " + name)
    return value


def expected_seed(cell, mode, replica):
    return 9482000000 + 10000 * cell + 1000 * mode + 100 * replica


_ALL_SEEDS = [
    expected_seed(cell, mode, replica)
    for cell in range(3)
    for mode in range(2)
    for replica in range(4)
]
require(len(set(_ALL_SEEDS)) == 24, "internal seed disjointness failure")


# Native plus-Pauli SU(2) operations. Matrices are (a,b,c,d), representing [[a,b],[c,d]].
def mat_from_q(q0, q1, q2, q3):
    return (
        complex(q0, q3),
        complex(q2, q1),
        complex(-q2, q1),
        complex(q0, -q3),
    )


def mmul(X, Y):
    a, b, c, d = X
    e, f, g, h = Y
    return (
        a * e + b * g,
        a * f + b * h,
        c * e + d * g,
        c * f + d * h,
    )


def madj(X):
    a, b, c, d = X
    return (a.conjugate(), c.conjugate(), b.conjugate(), d.conjugate())


def madd(X, Y, coefficient):
    return tuple(x + coefficient * y for x, y in zip(X, Y))


def mprod(mats):
    result = (1.0 + 0.0j, 0.0j, 0.0j, 1.0 + 0.0j)
    for mat in mats:
        result = mmul(result, mat)
    return result


def half_trace(X):
    return 0.5 * (X[0] + X[3]).real


def qnorm(X):
    determinant = half_trace(mmul(X, madj(X)))
    if determinant < 0.0 and determinant > -1.0e-12:
        determinant = 0.0
    require(determinant >= 0.0, "invalid staple norm")
    return math.sqrt(determinant)


def haar_q(x, xmax):
    require(0.0 <= x <= xmax, "invalid Haar Q argument")
    if x == 0.0:
        return 1.0, 0.0

    t = 0.25 * x * x
    square_upper = math.nextafter(x * x, math.inf)
    t_upper = math.nextafter(0.25 * square_upper, math.inf)
    term = upper_term = 1.0
    terms = [term]
    for m in range(1, 256):
        divisor = m * (m + 1)
        term *= t / divisor
        terms.append(term)
        upper_product = math.nextafter(upper_term * t_upper, math.inf)
        upper_term = math.nextafter(upper_product / divisor, math.inf)
        next_ratio = math.nextafter(t_upper / ((m + 1) * (m + 2)), math.inf)
        if next_ratio <= 0.5:
            next_upper = math.nextafter(upper_term * next_ratio, math.inf)
            tail_upper = math.nextafter(2.0 * next_upper, math.inf)
            if tail_upper <= 2.0e-16:
                return math.fsum(terms), tail_upper
    raise ReaderError("Haar Q series did not meet the checked tail bound")


def real_number(value, name):
    try:
        z = complex(value)
    except (TypeError, ValueError):
        raise ReaderError("invalid real scalar for " + name)
    require(math.isfinite(z.real) and math.isfinite(z.imag), "non-finite " + name)
    require(abs(z.imag) <= 1.0e-10 * (1.0 + abs(z.real)), "complex " + name)
    return z.real


def staple_norm(matrix):
    value = real_number(qnorm(matrix), "staple norm")
    require(value >= 0.0, "negative staple norm")
    return value


def log_haar_q(x, xmax):
    require(math.isfinite(x) and x >= 0.0, "invalid Haar Q argument")
    if x == 0.0:
        return 0.0
    require(xmax > 0.0 and x <= xmax, "Haar Q argument exceeds xmax")
    value, error = haar_q(x, xmax)
    value = real_number(value, "Haar Q value")
    error = real_number(error, "Haar Q error")
    require(value > 0.0 and error >= 0.0, "invalid Haar Q result")
    require(error <= 1.0e-12 * max(1.0, value), "Haar Q error is too large")
    return math.log(value)


def philox_label_uniform(seed, update, replica):
    require(0 <= update <= MASK32, "UPDATE does not fit Philox counter")
    require(0 <= replica <= MASK32, "REPLICA does not fit Philox counter")

    mixed = (seed ^ LABEL_XOR) & MASK64
    key0 = mixed & MASK32
    key1 = (mixed >> 32) & MASK32

    c0, c1, c2, c3 = 0, update, 0, replica
    m0 = 0xD2511F53
    m1 = 0xCD9E8D57
    w0 = 0x9E3779B9
    w1 = 0xBB67AE85

    for round_index in range(10):
        if round_index > 0:
            key0 = (key0 + w0) & MASK32
            key1 = (key1 + w1) & MASK32

        product0 = m0 * c0
        product1 = m1 * c2
        hi0 = (product0 >> 32) & MASK32
        lo0 = product0 & MASK32
        hi1 = (product1 >> 32) & MASK32
        lo1 = product1 & MASK32

        c0, c1, c2, c3 = (
            (hi1 ^ c1 ^ key0) & MASK32,
            lo1,
            (hi0 ^ c3 ^ key1) & MASK32,
            lo0,
        )

    concatenated = (c0 << 32) | c1
    top53 = concatenated >> 11
    uniform = (float(top53) + 0.5) / 9007199254740992.0
    return min(uniform, 1.0 - 2.0 ** -53)


def shift(site, direction, amount=1):
    result = list(site)
    result[direction] = (result[direction] + amount) % 4
    return tuple(result)


def link_key(site, direction):
    return (site[0], site[1], site[2], site[3], direction)


def plaquette_path(site, mu, nu):
    return (
        (link_key(site, mu), False),
        (link_key(shift(site, mu), nu), False),
        (link_key(shift(site, nu), mu), True),
        (link_key(site, nu), True),
    )


def marked_staple_geometry(site):
    # The marked link is U_0(site). The forward 01 staple is B; the
    # other five incident staples sum to A.
    a_paths = []
    b_path = None
    incident_faces = []

    for nu in (1, 2, 3):
        forward_face = plaquette_path(site, 0, nu)
        incident_faces.append(forward_face)
        forward_staple = forward_face[1:]
        if nu == 1:
            b_path = forward_staple
        else:
            a_paths.append(forward_staple)

        backward_site = shift(site, nu, -1)
        incident_faces.append(plaquette_path(backward_site, 0, nu))
        backward_staple = (
            (link_key(shift(backward_site, 0), nu), True),
            (link_key(backward_site, 0), True),
            (link_key(backward_site, nu), False),
        )
        a_paths.append(backward_staple)

    require(b_path is not None and len(a_paths) == 5, "internal staple geometry failure")
    return a_paths, b_path, incident_faces


def make_geometry():
    bases = [(3, 3, x2, x3) for x2 in range(4) for x3 in range(4)]
    stack_paths = [plaquette_path(base, 0, 1) for base in bases]
    expected_by_color = []
    marked_by_color = []

    for color in (0, 1):
        expected = set()
        marked_links = {link_key(base, 0) for base in bases if (base[2] + base[3]) % 2 == color}
        stack = set(stack_paths)
        marked = {}
        for path in stack_paths:
            keys = {key for key, _ in path}
            marked_start = {path[0][0]} if path[0][0] in marked_links else set()
            require(len(keys) == 4 and keys & marked_links == marked_start,
                    "wrong marked-link member in a stack face")
            expected.update(keys)

        for j, base in enumerate(bases):
            if (base[2] + base[3]) % 2 != color:
                continue
            a_paths, b_path, faces = marked_staple_geometry(base)
            require(len(set(faces)) == 6 and set(faces) & stack == {stack_paths[j]},
                    "a marked link does not have exactly its own stage-dependent face")
            marked[j] = (a_paths, b_path)
            for face in faces:
                keys = {key for key, _ in face}
                require(keys & marked_links == {link_key(base, 0)},
                        "an incident face has a wrong or shared marked link")
                expected.update(keys)

        require(len(marked) == 8 and len(expected) == 152, "internal marked-link union failure")
        expected_by_color.append(expected)
        marked_by_color.append(marked)

    return bases, stack_paths, expected_by_color, marked_by_color


def stage_probabilities(terms, bias):
    require(len(terms) == 16 and len(bias) == 17, "internal stage-vector size failure")
    logits = [bias[0]]
    prefix = 0.0
    for j in range(16):
        prefix += terms[j]
        logits.append(bias[j + 1] + prefix)
    require(all(math.isfinite(value) for value in logits), "non-finite stage logit")

    largest = max(logits)
    weights = [math.exp(value - largest) for value in logits]
    normalization = math.fsum(weights)
    require(normalization > 0.0 and math.isfinite(normalization), "invalid stage normalization")
    probabilities = [value / normalization for value in weights]
    require(all(math.isfinite(value) and value > 0.0 for value in probabilities),
            "invalid stage probability")
    return probabilities


def categorical_decision(probabilities, uniform, frame_id=None):
    cumulative = 0.0
    selected = None
    for stage, mass in enumerate(probabilities[:-1]):
        cumulative += mass
        if frame_id is not None:
            require(abs(cumulative - uniform) > PROB_TOL,
                    "diagnostic: categorical tie within 2e-11 on frame " + str(frame_id))
        if selected is None and cumulative > uniform:
            selected = stage
    # The final cumulative probability is exactly one by registration.
    return 16 if selected is None else selected


def check_beta_zero(raw, joint, saved_p0, saved_p16, bias):
    target = 1.0 / 17.0
    for vector in (raw, joint):
        for probability in vector:
            require(abs(probability - target) <= BETA0_TOL,
                    "beta-zero stage weight is not 1/17")
        predicted_log_ratio = (
            math.log(vector[16] / vector[0]) - bias[16] + bias[0]
        )
        require(predicted_log_ratio == 0.0,
                "beta-zero canonical log ratio is not zero")
    require(abs(saved_p0 - target) <= BETA0_TOL and
            abs(saved_p16 - target) <= BETA0_TOL,
            "saved beta-zero endpoint weight is not 1/17")


class LineCursor:
    def __init__(self, path):
        if path == "-":
            text_lines = sys.stdin.read().splitlines()
        else:
            with open(path, "r", encoding="utf-8") as handle:
                text_lines = handle.read().splitlines()
        self.lines = [
            (number, line.strip())
            for number, line in enumerate(text_lines, 1)
        ]
        self.index = 0

    def take(self):
        require(self.index < len(self.lines), "unexpected end of input")
        item = self.lines[self.index]
        self.index += 1
        return item

    def peek_tag(self):
        if self.index >= len(self.lines):
            return None
        fields = self.lines[self.index][1].split()
        require(bool(fields), "empty record in R482 stream")
        return fields[0]

    def at_end(self):
        return self.index == len(self.lines)


def check_switches(records, stride, switches):
    hidden = stride // 4 - 1
    visible = sum(before != after for _, before, after in records)
    differing = sum(previous[2] != current[1]
                    for previous, current in zip(records, records[1:]))

    # The first unobserved segment admits 0 through hidden changes.
    # Later segments admit 1 through hidden for differing endpoints and
    # zero or 2 through hidden for agreeing endpoints. When hidden is at
    # least two, the initial interval's width fills that last gap, so
    # summing the sets gives every integer between the extrema.
    if hidden >= 2:
        maximum = hidden * len(records)
    else:
        maximum = hidden * (1 + differing)
    require(differing <= switches - visible <= maximum,
            "postburn switch count contradicts the visible stages")


def replay_zero(records, seed, replica, burn, refreshes, switches):
    uniform = (1.0 / 17.0,) * 17
    known = {update: (before, after) for update, before, after in records}
    stage = 16 * replica // 3
    count = changes = 0
    for update in range(4, records[-1][0] + 1, 4):
        after = categorical_decision(uniform, philox_label_uniform(seed, update, replica),
                                     update if update >= burn else None)
        if update > burn:
            count += 1
            changes += int(after != stage)
        if update in known:
            require(known[update] == (stage, after), "beta-zero full label replay disagrees")
        stage = after
    require((count, changes) == (refreshes, switches), "beta-zero footer disagrees with full replay")


def read_run(path):
    cursor = LineCursor(path)
    line_number, header_line = cursor.take()
    header = header_line.split()
    require(len(header) == 9 and header[0] == "R482",
            "invalid R482 header at line " + str(line_number))

    cell = parse_int(header[1], "CELL")
    mode = parse_int(header[2], "MODE")
    replica = parse_int(header[3], "REPLICA")
    seed = parse_int(header[4], "SEED")
    beta = parse_float(header[5], "BETA")
    burn = parse_int(header[6], "BURN")
    frames = parse_int(header[7], "FRAMES")
    stride = parse_int(header[8], "STRIDE")

    require(cell in CELL_PARAMETERS, "invalid CELL")
    require(mode in (0, 1), "invalid MODE")
    require(0 <= replica < 4, "invalid REPLICA")
    require(seed == expected_seed(cell, mode, replica), "SEED does not match run key")

    expected_beta, expected_burn, expected_frames, expected_stride = CELL_PARAMETERS[cell]
    require(beta == expected_beta, "BETA binary64 value does not match CELL")
    require(burn == expected_burn and frames == expected_frames and stride == expected_stride,
            "run lengths do not match CELL")
    require(burn % 4 == 0 and stride % 4 == 0, "burn and stride must be multiples of four")

    if cell == 2:
        bias = [cents / 100.0 for cents in FROZEN_BIAS_CENTS]
    else:
        bias = [0.0] * 17

    _, stack_paths, expected_by_color, marked_by_color = make_geometry()
    xmax = 6.0 * beta * (1.0 + 4.0e-8)

    sheet_rows = []
    records = []

    for index in range(frames):
        line_number, frame_line = cursor.take()
        tokens = frame_line.split()
        require(len(tokens) == 9 and tokens[0] == "FRAME",
                "invalid FRAME at line " + str(line_number))

        frame_id = parse_int(tokens[1], "FRAME ID")
        update = parse_int(tokens[2], "UPDATE")
        color = parse_int(tokens[3], "COLOR")
        before = parse_int(tokens[4], "BEFORE")
        after = parse_int(tokens[5], "AFTER")
        uniform = parse_float(tokens[6], "UNIFORM", precise=True)
        saved_p0 = parse_float(tokens[7], "P0", precise=True)
        saved_p16 = parse_float(tokens[8], "P16", precise=True)

        require(frame_id == index and update == burn + (index + 1) * stride,
                "FRAME ID or complete-update counter differs from registration")
        require(color in (0, 1) and color == (update // 4) % 2, "invalid checkerboard COLOR")
        require(0 <= before <= 16 and 0 <= after <= 16, "stage label outside 0..16")
        require(0.0 < uniform < 1.0, "UNIFORM outside (0,1)")
        require(0.0 < saved_p0 < 1.0 and 0.0 < saved_p16 < 1.0,
                "saved endpoint probability outside (0,1)")

        field_values = []
        keys = []

        while True:
            link_line_number, data_line = cursor.take()
            data = data_line.split()
            require(bool(data), "empty record within LINK block")
            if data[0] == "END":
                require(len(data) == 3, "invalid END record")
                require(parse_int(data[1], "END ID") == frame_id, "END ID mismatch")
                end_count = parse_int(data[2], "END COUNT")
                break

            require(len(data) == 10 and data[0] == "LINK",
                    "LINK must have exactly 10 tokens at line " + str(link_line_number))
            coords = [parse_int(data[i], "LINK coordinate") for i in range(1, 5)]
            direction = parse_int(data[5], "LINK MU")
            require(all(0 <= value < 4 for value in coords) and 0 <= direction < 4,
                    "LINK key outside 4^4 lattice")
            quaternion = tuple(parse_float(data[i], "LINK quaternion", precise=True, scientific=True)
                               for i in range(6, 10))
            require(abs(math.hypot(*quaternion) - 1.0) <= 1.0e-8,
                    "LINK quaternion norm outside tolerance at line " + str(link_line_number))
            key = (coords[0], coords[1], coords[2], coords[3], direction)
            keys.append(key)
            field_values.append((key, quaternion))

        require(end_count == len(field_values), "END COUNT does not match LINK records")
        require(keys == sorted(keys), "LINK keys are not sorted")
        require(len(set(keys)) == len(keys), "duplicate LINK key")
        expected_keys = expected_by_color[color]
        require(len(keys) == len(expected_keys) and set(keys) == expected_keys,
                "LINK keys differ from the exact derived boundary union on frame " + str(frame_id))

        links = {
            key: mat_from_q(*quaternion)
            for key, quaternion in field_values
        }
        adjoints = {}

        def product(path):
            matrices = []
            for key, use_adjoint in path:
                if use_adjoint:
                    if key not in adjoints:
                        adjoints[key] = madj(links[key])
                    matrices.append(adjoints[key])
                else:
                    matrices.append(links[key])
            return mprod(matrices)

        def sum_products(paths):
            total = product(paths[0])
            for path in paths[1:]:
                total = madd(total, product(path), 1.0)
            return total

        stack_tau = []
        for path in stack_paths:
            plaquette = product(path)
            stack_tau.append(real_number(half_trace(plaquette), "plaquette half-trace"))

        raw_terms = [-2.0 * beta * tau for tau in stack_tau]
        joint_terms = list(raw_terms)

        for j in sorted(marked_by_color[color]):
            a_paths, b_path = marked_by_color[color][j]
            A = sum_products(a_paths)
            B = product(b_path)
            staple_minus = madd(A, B, -1.0)
            staple_plus = madd(A, B, 1.0)
            x_minus = beta * staple_norm(staple_minus)
            x_plus = beta * staple_norm(staple_plus)
            joint_terms[j] = (
                log_haar_q(x_minus, xmax) - log_haar_q(x_plus, xmax)
            )

        raw = stage_probabilities(raw_terms, bias)
        joint = stage_probabilities(joint_terms, bias)
        selected = raw if mode == 0 else joint

        if beta == 0.0:
            check_beta_zero(raw, joint, saved_p0, saved_p16, bias)

        require(abs(saved_p0 - selected[0]) <= PROB_TOL,
                "saved P0 differs from recomputed selected posterior")
        require(abs(saved_p16 - selected[16]) <= PROB_TOL,
                "saved P16 differs from recomputed selected posterior")

        drawn_uniform = philox_label_uniform(seed, update, replica)
        require(uniform == drawn_uniform,
                "Philox uniform mismatch on frame " + str(frame_id))
        decision = categorical_decision(selected, uniform, frame_id)
        require(after == decision,
                "categorical AFTER label mismatch on frame " + str(frame_id))

        sheet_rows.append(
            "sheet {} {} {} {} {} {} {} {} {} {}".format(
                cell, mode, replica, frame_id, before, after,
                format(raw[0], ".17e"),
                format(raw[16], ".17e"),
                format(joint[0], ".17e"),
                format(joint[16], ".17e"),
            )
        )
        records.append((update, before, after))

    require(len(sheet_rows) == frames, "number of FRAME records does not match header")
    require(cursor.peek_tag() == "DONE", "missing DONE record")
    _, done_line = cursor.take()
    done = done_line.split()
    require(len(done) == 4, "invalid DONE record")

    done_frames = parse_int(done[1], "DONE FRAMES")
    refreshes = parse_int(done[2], "POSTBURN_REFRESHES")
    switches = parse_int(done[3], "POSTBURN_SWITCHES")
    require(done_frames == frames, "DONE FRAMES mismatch")
    require(refreshes == (frames * stride) // 4,
            "listed postburn refresh count is not frames*stride/4")
    require(0 <= switches <= refreshes, "invalid postburn switch count")
    require(cursor.at_end(), "extra content after DONE")
    check_switches(records, stride, switches)
    if beta == 0.0:
        replay_zero(records, seed, replica, burn, refreshes, switches)

    switches_row = "switches {} {} {} {} {}".format(
        cell, mode, replica, refreshes, switches
    )
    return sheet_rows, switches_row


def main():
    parser = argparse.ArgumentParser(description="Independent R482 matrix frame reader")
    parser.add_argument("input", metavar="PATH")
    args = parser.parse_args()

    try:
        rows, switches_row = read_run(args.input)
    except (ReaderError, OSError, UnicodeError) as error:
        sys.stderr.write("R482 reader diagnostic: " + str(error) + "\n")
        return 1

    for row in rows:
        print(row)
    print(switches_row)
    return 0


if __name__ == "__main__":
    sys.exit(main())
