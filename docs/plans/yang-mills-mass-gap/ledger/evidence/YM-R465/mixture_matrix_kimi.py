#!/usr/bin/env python3
"""Independent blind reader for R465 expanded Wilson seam streams."""

import argparse
import hashlib
import math
import numbers
import re
import sys
from pathlib import Path

EXPECTED_READER_SHA256 = (
    "35968ed8b62566427cdd478727642531d14e79734ef961d4a0a7036a814e54a8"
)
CELLS = (0, 2, 4, 5)
BIASES = {0: 0.0, 2: 0.49, 4: 0.53, 5: 0.86}
LABEL_XOR = 0x81AA38F0986D4B57
MARKED_XOR = 0x637D21BE1744A905
MASK32 = 0xFFFFFFFF
PROBABILITY_TOLERANCE = 2.0e-11


class ReaderFailure(Exception):
    pass


def fail(message):
    raise ReaderFailure(message)


def parse_int(token, description="integer"):
    if re.fullmatch(r"[+-]?[0-9]+", token) is None:
        fail("invalid {}: {!r}".format(description, token))
    try:
        return int(token, 10)
    except ValueError:
        fail("invalid {}: {!r}".format(description, token))


def parse_float(token, description="floating-point value"):
    if "_" in token:
        fail("invalid {}: {!r}".format(description, token))
    try:
        value = float(token)
    except ValueError:
        fail("invalid {}: {!r}".format(description, token))
    if not math.isfinite(value):
        fail("nonfinite {}: {!r}".format(description, token))
    return value


def scalar_matches(token, value):
    if isinstance(value, numbers.Integral):
        try:
            return parse_int(token) == int(value)
        except ReaderFailure:
            return False
    if isinstance(value, numbers.Real):
        try:
            return parse_float(token) == float(value)
        except ReaderFailure:
            return False
    return token == str(value)


def header_value_matches(token, value):
    if isinstance(value, (tuple, list)):
        parts = token.split(",")
        return (
            len(parts) == len(value)
            and all(scalar_matches(part, item) for part, item in zip(parts, value))
        )
    return scalar_matches(token, value)


def load_reference(path):
    path = Path(path).resolve()
    try:
        payload = path.read_bytes()
    except OSError as exc:
        fail("cannot read R461 reference module: {}".format(exc))
    digest = hashlib.sha256(payload).hexdigest()
    if digest != EXPECTED_READER_SHA256:
        fail(
            "R461 reference SHA-256 mismatch: expected {}, got {}".format(
                EXPECTED_READER_SHA256, digest
            )
        )

    # Import only after the immutable module has passed its digest gate.
    import importlib.util

    module_name = "_immutable_r461_matrix_{}".format(digest[:16])
    specification = importlib.util.spec_from_file_location(module_name, str(path))
    if specification is None or specification.loader is None:
        fail("cannot construct import specification for R461 reference")
    module = importlib.util.module_from_spec(specification)
    sys.modules[module_name] = module
    try:
        specification.loader.exec_module(module)
    except Exception as exc:
        fail("cannot import R461 reference module: {}".format(exc))

    for attribute in (
        "REGISTERED",
        "build_geometry",
        "mat_from_q",
        "evaluate_frame",
    ):
        if not hasattr(module, attribute):
            fail("R461 reference lacks {}".format(attribute))
    if not set(CELLS).issubset(module.REGISTERED):
        fail("R461 registry does not contain all selected mixture cells")
    return module


def verify_seed_space():
    base_seeds = []
    label_keys = []
    marked_keys = []
    for cell in CELLS:
        for mode in (0, 1):
            for replica in range(4):
                seed = 9465000000 + 10000 * cell + 1000 * mode + 100 * replica
                base_seeds.append(seed)
                label_keys.append(seed ^ LABEL_XOR)
                marked_keys.append(seed ^ MARKED_XOR)
    if len(set(base_seeds)) != len(base_seeds):
        fail("registered chain seeds are not disjoint")
    if len(set(label_keys)) != len(label_keys):
        fail("registered label-stream keys are not disjoint")
    if len(set(marked_keys)) != len(marked_keys):
        fail("registered marked-link-stream keys are not disjoint")
    if set(label_keys).intersection(marked_keys):
        fail("label and marked-link stream keys are not disjoint")


def philox_label_draw(seed, update, replica):
    if not 0 <= update <= MASK32:
        fail("UPDATE does not fit the registered Philox counter word")
    if not 0 <= replica <= MASK32:
        fail("REPLICA does not fit the registered Philox counter word")

    key = seed ^ LABEL_XOR
    k0 = key & MASK32
    k1 = (key >> 32) & MASK32
    counter = [0, update, 0, replica]

    m0 = 0xD2511F53
    m1 = 0xCD9E8D57
    w0 = 0x9E3779B9
    w1 = 0xBB67AE85

    for round_number in range(10):
        if round_number > 0:
            k0 = (k0 + w0) & MASK32
            k1 = (k1 + w1) & MASK32

        product0 = m0 * counter[0]
        product1 = m1 * counter[2]
        hi0 = (product0 >> 32) & MASK32
        lo0 = product0 & MASK32
        hi1 = (product1 >> 32) & MASK32
        lo1 = product1 & MASK32

        counter = [
            (hi1 ^ counter[1] ^ k0) & MASK32,
            lo1,
            (hi0 ^ counter[3] ^ k1) & MASK32,
            lo0,
        ]

    concatenated = (counter[0] << 32) | counter[1]
    bits = concatenated >> 11
    draw = (float(bits) + 0.5) / 9007199254740992.0
    return min(draw, 1.0 - 2.0 ** -53)


def posterior(minus_weight, plus_weight, exponential_bias, description):
    minus_weight = float(minus_weight)
    plus_weight = float(plus_weight)
    if not math.isfinite(minus_weight) or not math.isfinite(plus_weight):
        fail("nonfinite {} weights".format(description))
    if minus_weight < 0.0 or plus_weight < 0.0:
        fail("negative {} weights".format(description))
    numerator = exponential_bias * minus_weight
    denominator = numerator + plus_weight
    if not math.isfinite(denominator) or denominator <= 0.0:
        fail("invalid {} posterior denominator".format(description))
    result = numerator / denominator
    if not math.isfinite(result) or not 0.0 <= result <= 1.0:
        fail("invalid {} posterior".format(description))
    return result


def flatten_key(key):
    if isinstance(key, (tuple, list)):
        result = []
        for item in key:
            result.extend(flatten_key(item))
        return result
    if isinstance(key, str):
        stripped = key.strip()
        if (
            len(stripped) >= 2
            and stripped[0] in "(["
            and stripped[-1] in ")]"
        ):
            stripped = stripped[1:-1]
        if "," in stripped:
            return [part.strip() for part in stripped.split(",")]
    return [key]


def coordinate_rows_match(coordinate_tokens, expected_key):
    components = flatten_key(expected_key)
    if len(coordinate_tokens) == len(components) and all(
        scalar_matches(token, component)
        for token, component in zip(coordinate_tokens, components)
    ):
        return True

    # Also accept the single-token coordinate-key spelling if used by R461.
    if len(coordinate_tokens) == 1:
        token = coordinate_tokens[0]
        joined = ",".join(str(component).strip() for component in components)
        original = str(expected_key).replace(" ", "")
        if token == joined or token.replace(" ", "") == original:
            return True
    return False


class TokenLines:
    def __init__(self, text):
        self.lines = [
            (line_number, line.strip())
            for line_number, line in enumerate(text.splitlines(), 1)
            if line.strip()
        ]
        self.position = 0

    def take(self):
        if self.position >= len(self.lines):
            fail("unexpected end of input")
        line_number, line = self.lines[self.position]
        self.position += 1
        return line.split(), line_number

    def peek_tag(self):
        if self.position >= len(self.lines):
            return None
        return self.lines[self.position][1].split()[0]


class IndependentReader:
    def __init__(self, reference):
        verify_seed_space()
        self.reference = reference
        self.output = []
        self.chain_ids = set()
        self.chain_seeds = set()

    def read(self, path):
        try:
            text = Path(path).read_text(encoding="utf-8")
        except OSError as exc:
            fail("cannot read input: {}".format(exc))
        lines = TokenLines(text)
        if lines.peek_tag() is None:
            fail("empty input")
        while lines.peek_tag() is not None:
            if lines.peek_tag() != "R465":
                fail("expected R465 header at input item {}".format(lines.position + 1))
            self.read_chain(lines)
        return self.output

    def read_chain(self, lines):
        tokens, line_number = lines.take()
        if len(tokens) != 16 or tokens[0] != "R465":
            fail("malformed R465 header at line {}".format(line_number))

        cell = parse_int(tokens[1], "CELL")
        mode = parse_int(tokens[2], "MODE")
        replica = parse_int(tokens[3], "REPLICA")
        seed = parse_int(tokens[4], "SEED")
        shape = tuple(parse_int(tokens[5 + i], "L{}".format(i)) for i in range(4))
        beta_token = tokens[9]
        bias = parse_float(tokens[10], "BIAS")
        first_token = tokens[11]
        offsets_token = tokens[12]
        burn = parse_int(tokens[13], "BURN")
        frames = parse_int(tokens[14], "FRAMES")
        stride = parse_int(tokens[15], "STRIDE")

        if cell not in CELLS:
            fail("unregistered CELL {}".format(cell))
        if mode not in (0, 1):
            fail("MODE must be 0 or 1")
        if replica not in range(4):
            fail("REPLICA must be 0,1,2,3")

        expected_seed = 9465000000 + 10000 * cell + 1000 * mode + 100 * replica
        if seed != expected_seed:
            fail(
                "seed mismatch for cell/mode/replica {}/{}/{}: expected {}".format(
                    cell, mode, replica, expected_seed
                )
            )
        chain_id = (cell, mode, replica)
        if chain_id in self.chain_ids or seed in self.chain_seeds:
            fail("duplicate chain or non-disjoint chain seed")
        self.chain_ids.add(chain_id)
        self.chain_seeds.add(seed)

        spec = self.reference.REGISTERED[cell]
        if shape != tuple(int(value) for value in spec["L"]):
            fail("lattice shape does not match R461 registration")
        if parse_float(beta_token, "BETA") != float(spec["beta"]):
            fail("BETA does not match the immutable R461 beta")
        if bias != BIASES[cell]:
            fail("BIAS does not match the registered value for cell {}".format(cell))
        if not header_value_matches(first_token, spec["first"]):
            fail("FIRST does not match R461 registration")
        if not header_value_matches(offsets_token, spec["offsets"]):
            fail("OFFSETS does not match R461 registration")
        if burn != int(spec["burn"]):
            fail("BURN does not match R461 registration")
        if frames != int(spec["frames"]):
            fail("FRAMES does not match R461 registration")
        if stride != int(spec["stride"]):
            fail("STRIDE does not match R461 registration")
        if burn < 0 or burn % 4 or frames <= 0 or stride <= 0 or stride % 4:
            fail("invalid burn/frame/stride registration")

        try:
            geometry = self.reference.build_geometry(spec)
            required = list(geometry["required"])
        except Exception as exc:
            fail("cannot construct registered R461 geometry: {}".format(exc))
        if not required:
            fail("registered geometry has no required links")
        try:
            if len(set(required)) != len(required):
                fail("registered geometry contains duplicate coordinate keys")
        except TypeError:
            fail("registered geometry keys are not hashable")

        beta_float = float(spec["beta"])
        exponential_bias = math.exp(bias)
        seen_labels = set()

        for expected_frame_id in range(frames):
            frame, frame_line = lines.take()
            if len(frame) != 7 or frame[0] != "FRAME":
                fail("expected FRAME at line {}".format(frame_line))
            frame_id = parse_int(frame[1], "FRAME ID")
            update = parse_int(frame[2], "UPDATE")
            before = parse_int(frame[3], "BEFORE")
            after = parse_int(frame[4], "AFTER")
            uniform_token = frame[5]
            saved_uniform = parse_float(uniform_token, "UNIFORM")
            saved_posterior = parse_float(frame[6], "POSTERIOR")

            if frame_id != expected_frame_id:
                fail(
                    "FRAME ID {} does not match expected {}".format(
                        frame_id, expected_frame_id
                    )
                )
            expected_update = burn + (expected_frame_id + 1) * stride
            if update != expected_update or update % 4:
                fail(
                    "UPDATE {} does not match registered replay counter {}".format(
                        update, expected_update
                    )
                )
            if before not in (0, 1) or after not in (0, 1):
                fail("BEFORE and AFTER must be minus-label bits")
            if not 0.0 < saved_uniform < 1.0:
                fail("UNIFORM is not in the open unit interval")
            seen_labels.add(before)
            seen_labels.add(after)

            matrix_links = {}
            for expected_key in required:
                link, link_line = lines.take()
                if len(link) < 7 or link[0] != "LINK":
                    fail("expected LINK at line {}".format(link_line))
                link_id = parse_int(link[1], "LINK ID")
                if link_id != frame_id:
                    fail("LINK ID does not match its FRAME ID")
                payload = link[2:]
                coordinate_tokens = payload[:-4]
                quaternion_tokens = payload[-4:]
                if not coordinate_rows_match(coordinate_tokens, expected_key):
                    fail(
                        "LINK rows are not exactly the R461 coordinate-sorted keys "
                        "at line {}".format(link_line)
                    )
                quaternion = [
                    parse_float(token, "quaternion component")
                    for token in quaternion_tokens
                ]
                norm = math.sqrt(math.fsum(value * value for value in quaternion))
                if abs(norm - 1.0) > 1.0e-8:
                    fail("non-unit quaternion at line {}".format(link_line))
                try:
                    matrix_links[expected_key] = self.reference.mat_from_q(
                        quaternion[0], quaternion[1], quaternion[2], quaternion[3]
                    )
                except Exception as exc:
                    fail("mat_from_q failed at line {}: {}".format(link_line, exc))

            end, end_line = lines.take()
            if len(end) != 3 or end[0] != "END":
                fail("expected END at line {}".format(end_line))
            if parse_int(end[1], "END ID") != frame_id:
                fail("END ID does not match FRAME ID")
            if parse_int(end[2], "END COUNT") != len(required):
                fail("END COUNT does not equal the registered LINK count")

            try:
                weights, internal_error = self.reference.evaluate_frame(
                    geometry, matrix_links, beta_float
                )
                raw_minus, raw_plus, cond_minus, cond_plus = weights
                internal_error = float(internal_error)
            except Exception as exc:
                fail("evaluate_frame failed for frame {}: {}".format(frame_id, exc))
            if not math.isfinite(internal_error) or internal_error > 1.0e-8:
                fail("R461 matrix evaluation internal error is too large")

            q_full = posterior(
                raw_minus, raw_plus, exponential_bias, "full-field"
            )
            q_joint = posterior(
                cond_minus, cond_plus, exponential_bias, "joint-conditional"
            )
            selected = q_full if mode == 0 else q_joint

            expected_uniform = philox_label_draw(seed, update, replica)
            # Exact round-trip binary64 agreement; no probability tolerance here.
            if saved_uniform != expected_uniform:
                fail(
                    "serialized UNIFORM does not exactly match the Philox draw "
                    "at frame {}".format(frame_id)
                )
            if abs(saved_posterior - selected) > PROBABILITY_TOLERANCE:
                fail("saved POSTERIOR disagrees at frame {}".format(frame_id))
            if abs(expected_uniform - selected) <= PROBABILITY_TOLERANCE:
                fail(
                    "floating label-decision tie requires inspection at frame {}".format(
                        frame_id
                    )
                )
            expected_after = 1 if expected_uniform < selected else 0
            if after != expected_after:
                fail("AFTER decision disagrees at frame {}".format(frame_id))

            if beta_float == 0.0:
                if (
                    q_full != 0.5
                    or q_joint != 0.5
                    or saved_posterior != 0.5
                ):
                    fail("beta-zero posterior is not exactly one half")

            self.output.append(
                "mixture {} {} {} {} {} {} {} {}".format(
                    cell,
                    mode,
                    replica,
                    frame_id,
                    before,
                    after,
                    format(q_full, ".17g"),
                    format(q_joint, ".17g"),
                )
            )

        done, done_line = lines.take()
        if len(done) != 4 or done[0] != "DONE":
            fail("expected DONE at line {}".format(done_line))
        done_frames = parse_int(done[1], "DONE FRAMES")
        refreshes = parse_int(done[2], "POSTBURN_REFRESHES")
        switches = parse_int(done[3], "POSTBURN_SWITCHES")
        expected_refreshes = frames * stride // 4
        if done_frames != frames:
            fail("DONE frame count does not match the header")
        if refreshes != expected_refreshes:
            fail(
                "DONE postburn refresh count {} does not match {}".format(
                    refreshes, expected_refreshes
                )
            )
        if switches < 0 or switches > refreshes:
            fail("invalid DONE switch count")
        if seen_labels != {0, 1}:
            fail("chain did not visit both labels in its saved frames")
        if beta_float == 0.0 and seen_labels != {0, 1}:
            fail("beta-zero control did not occupy both labels")
        if beta_float != 0.0 and 100 * switches < refreshes:
            fail("nonzero chain switches less than 1% of postburn refreshes")

        self.output.append(
            "switches {} {} {} {} {}".format(
                cell, mode, replica, refreshes, switches
            )
        )


def main():
    default_reference = (
        Path(__file__).resolve().parent.parent
        / "YM-R461"
        / "bridge_matrix_opus.py"
    )
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", help="R465 stream file")
    parser.add_argument(
        "--r461-reader",
        default=str(default_reference),
        help="immutable R461 matrix module",
    )
    arguments = parser.parse_args()
    try:
        reference = load_reference(arguments.r461_reader)
        rows = IndependentReader(reference).read(arguments.path)
    except ReaderFailure as exc:
        print("reader error: {}".format(exc), file=sys.stderr)
        return 1
    except Exception as exc:
        print("reader error: {}".format(exc), file=sys.stderr)
        return 1
    sys.stdout.write("\n".join(rows) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
