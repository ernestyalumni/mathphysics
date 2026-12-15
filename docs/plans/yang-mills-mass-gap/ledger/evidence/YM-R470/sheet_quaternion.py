#!/usr/bin/env python3
"""Quaternion reader for one registered R470 complete-seam chain."""

import argparse
from contextlib import nullcontext
from dataclasses import dataclass
from hashlib import sha256
from itertools import product
import math
from pathlib import Path
import re
import subprocess
import sys
from types import ModuleType


R461_REVISION = "79746054"
R461_PATH = "docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R461/bridge_quaternion.py"
R461_DIGEST = "def5be528a98627ff52ea740dba59e7258150e2d8865d041471ac52105940a90"
SIDES = (4, 4, 4, 4)
STAGES = 17
CELLS = {0: (0.0, 64, 32, 4), 1: (0.5, 1024, 256, 8), 2: (2.3898, 4096, 512, 16)}
BARRIER = 4
TOLERANCE = 2e-11
ZERO_TOLERANCE = 2e-15
LABEL_XOR = 0x174BE963A8C0536D
WORD = 1 << 32
MASK32 = WORD - 1
STEP53 = 2.0**-53
DECIMAL = re.compile(r"([+-]?(?:[0-9]+(?:\.[0-9]*)?|[.][0-9]+))(?:[eE][+-]?[0-9]+)?")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pinned_reader(path):
    if path is None:
        origin = f"{R461_REVISION}:{R461_PATH}"
        result = subprocess.run(["git", "show", origin], cwd=Path(__file__).resolve().parent,
                                capture_output=True, check=False)
        require(result.returncode == 0,
                "local R461 pin unavailable; supply its exact source with --r461-reader")
        source = result.stdout
    else:
        origin = str(path)
        source = path.read_bytes()
    require(sha256(source).hexdigest() == R461_DIGEST, "R461 quaternion source failed SHA-256")
    # The pinned reader's dataclass definitions need a registered module name.
    reader = ModuleType("_r470_pinned_r461")
    reader.__file__ = origin
    sys.modules[reader.__name__] = reader
    exec(compile(source, origin, "exec"), reader.__dict__)
    return reader


@dataclass(frozen=True)
class Chain:
    cell: int
    mode: int
    replica: int
    seed: int
    beta: float
    burn: int
    frames: int
    stride: int


@dataclass(frozen=True)
class StackFace:
    forward_link: tuple
    target: object
    other_staples: tuple


@dataclass(frozen=True)
class Frame:
    index: int
    update: int
    before: int
    after: int
    endpoints: tuple


class LinkBlock:
    """Read R461 LINK and END rows after separately parsing the R470 FRAME row."""

    def __init__(self, stream, index, update):
        self.stream = stream
        self.pending = f"FRAME {index} {update}\n"

    def readline(self):
        if self.pending is None:
            return self.stream.readline()
        line = self.pending
        self.pending = None
        return line


def header(stream, reader):
    fields = stream.readline().split()
    require(len(fields) == 9 and fields[0] == "R470", "invalid R470 header")
    cell, mode, replica, seed = reader.uints(fields[1:5], "R470 header")
    require(cell in CELLS and mode in (0, 1) and replica in range(4),
            "unregistered R470 cell, mode, or replica")
    beta = float(fields[5])
    burn, frames, stride = reader.uints(fields[6:9], "R470 schedule")
    require((beta, burn, frames, stride) == CELLS[cell], "header coupling or schedule differs")
    require(burn % BARRIER == 0 and stride % BARRIER == 0,
            "burn and stride must be multiples of the label barrier")
    require(seed == 9470000000 + 10000 * cell + 1000 * mode + 100 * replica,
            "wrong registered R470 seed")
    return Chain(cell, mode, replica, seed, beta, burn, frames, stride)


def selected_staples(anchor, stack, marks, expected_keys, reader):
    marked = anchor + (0,)
    target = (anchor, 0, 1)
    faces = tuple((start, 0, j) for j in (1, 2, 3)
                  for start in (anchor, reader.shift(anchor, j, -1, SIDES)))
    require(len(set(faces)) == 6 and set(faces) & stack == {target},
            "each marked link must see exactly its own stage-dependent plaquette")
    others = []
    for face in faces:
        factors = reader.face_factors(face, SIDES)
        keys = tuple(key for key, _ in factors)
        require(len(set(keys)) == 4 and set(keys) & marks == {marked},
                "a marked-link plaquette has a wrong or shared member")
        expected_keys.update(keys)
        if face != target:
            pivot = keys.index(marked)
            others.append(reader.Detour(factors[pivot + 1:] + factors[:pivot], factors[pivot][1] == -1))
    require(len(others) == 5, "a target must have five stage-independent staples")
    return tuple(others)


def patch(color, reader):
    anchors = tuple((3, 3, x2, x3) for x2, x3 in product(range(4), repeat=2))
    stack = {(anchor, 0, 1) for anchor in anchors}
    marks = {anchor + (0,) for anchor in anchors if (anchor[2] + anchor[3]) % 2 == color}
    require(len(stack) == STAGES - 1 and len(marks) == 8, "wrong stack or checkerboard size")
    expected_keys = set()
    plans = []
    for anchor in anchors:
        forward = anchor + (0,)
        face = (anchor, 0, 1)
        factors = reader.face_factors(face, SIDES)
        keys = tuple(key for key, _ in factors)
        expected_marks = {forward} if forward in marks else set()
        require(len(set(keys)) == 4 and factors[0] == (forward, 1)
                and set(keys) & marks == expected_marks, "wrong stack face or marked forward link")
        expected_keys.update(keys)
        others = selected_staples(anchor, stack, marks, expected_keys, reader) if expected_marks else ()
        plans.append(StackFace(forward, reader.Detour(factors[1:], False), others))
    require(len(expected_keys) == 152, "wrong indexed union of stack and marked staples")
    return tuple(sorted(expected_keys)), tuple(plans)


def label_uniform(seed, update, replica):
    """First native open01 value from the independently transcribed label stream."""
    seed ^= LABEL_XOR
    key0, key1 = seed & MASK32, (seed >> 32) & MASK32
    count0, count1, count2, count3 = 0, update, 0, replica
    for _ in range(10):
        hi0, lo0 = divmod(0xD2511F53 * count0, WORD)
        hi1, lo1 = divmod(0xCD9E8D57 * count2, WORD)
        count0, count1, count2, count3 = hi1 ^ count1 ^ key0, lo1, hi0 ^ count3 ^ key1, lo0
        key0 = (key0 + 0x9E3779B9) & MASK32
        key1 = (key1 + 0xBB67AE85) & MASK32
    bits = ((count0 << 32) | count1) >> 11
    return min((float(bits) + 0.5) * STEP53, 1.0 - STEP53)


def probability(token, label):
    match = DECIMAL.fullmatch(token)
    require(match is not None, f"{label}: invalid decimal probability")
    significant = match[1].lstrip("+-").replace(".", "").lstrip("0")
    require(len(significant) >= 17, f"{label}: probability lacks registered decimal precision")
    value = float(token)
    require(math.isfinite(value) and 0.0 < value < 1.0, f"{label}: probability outside (0,1)")
    return value


def normalize(increments, cell):
    logits = [0.0]
    total = 0.0
    for stage, increment in enumerate(increments, start=1):
        total += increment
        bias = 2 * min(stage, STAGES - 1 - stage) / 5 if cell == 2 else 0.0
        logits.append(total + bias)
    maximum = max(logits)
    weights = tuple(math.exp(value - maximum) for value in logits)
    denominator = math.fsum(weights)
    probabilities = tuple(weight / denominator for weight in weights)
    require(len(probabilities) == STAGES and all(0.0 < value < 1.0 for value in probabilities),
            "invalid categorical stage vector")
    return probabilities


def posteriors(links, faces, chain, reader):
    raw = []
    joint = []
    for face in faces:
        target = reader.staple(links, face.target)
        half_trace = reader.multiply(links[face.forward_link], target)[0]
        increment = -2.0 * chain.beta * half_trace
        raw.append(increment)
        if face.other_staples:
            detours = tuple(reader.staple(links, plan) for plan in face.other_staples)
            background = tuple(math.fsum(detour[i] for detour in detours) for i in range(4))
            minus = math.hypot(*(a - b for a, b in zip(background, target)))
            plus = math.hypot(*(a + b for a, b in zip(background, target)))
            increment = (math.log(reader.q_series(chain.beta * minus))
                         - math.log(reader.q_series(chain.beta * plus)))
        joint.append(increment)
    return normalize(raw, chain.cell), normalize(joint, chain.cell)


def choose_stage(draw, probabilities, label=None):
    cumulative = 0.0
    chosen = None
    for stage, probability_at_stage in enumerate(probabilities[:-1]):
        cumulative += probability_at_stage
        if label is not None:
            require(abs(draw - cumulative) > TOLERANCE,
                    f"{label}: categorical threshold tie at stage {stage}")
        if chosen is None and draw < cumulative:
            chosen = stage
    # The final cumulative limit is forced to one for an open draw.
    return STAGES - 1 if chosen is None else chosen


def frame(stream, index, chain, patches, reader):
    label = f"cell {chain.cell}, mode {chain.mode}, replica {chain.replica}, frame {index}"
    fields = stream.readline().split()
    require(len(fields) == 9 and fields[0] == "FRAME", f"{label}: invalid FRAME record")
    saved_id, update, color, before, after = reader.uints(fields[1:6], label)
    require(saved_id == index and update == chain.burn + (index + 1) * chain.stride,
            f"{label}: wrong frame or full-update counter")
    require(color == (update // BARRIER) % 2 and before < STAGES and after < STAGES,
            f"{label}: wrong color or out-of-range stage")
    saved_draw = probability(fields[6], f"{label} UNIFORM")
    saved_endpoints = tuple(probability(fields[i], f"{label} P{stage}")
                            for i, stage in ((7, 0), (8, 16)))
    draw = label_uniform(chain.seed, update, chain.replica)
    require(draw == saved_draw, f"{label}: saved label draw differs from Philox")

    keys, plans = patches[color]
    links = reader.linked_quaternions(LinkBlock(stream, index, update), index, chain, keys)
    raw, joint = posteriors(links, plans, chain, reader)
    active = raw if chain.mode == 0 else joint
    require(all(abs(saved - calculated) <= TOLERANCE
                for saved, calculated in zip(saved_endpoints, (active[0], active[-1]))),
            f"{label}: endpoint probabilities differ from the active reconstruction")
    require(after == choose_stage(draw, active, label), f"{label}: wrong categorical stage decision")

    if chain.cell == 0:
        uniform = (1.0 / STAGES,) * STAGES
        require(raw == joint == uniform
                and all(abs(saved - 1.0 / STAGES) <= ZERO_TOLERANCE for saved in saved_endpoints),
                f"{label}: beta-zero posterior is not uniform at the registered tolerance")
        require(math.log(raw[-1] / raw[0]) == math.log(joint[-1] / joint[0]) == 0.0,
                f"{label}: beta-zero endpoint log ratio is not exactly zero")
    return Frame(index, update, before, after, (raw[0], raw[-1], joint[0], joint[-1]))


def check_switches(chain, records, switches):
    """Check exact feasibility of the footer count with the visible stage constraints."""
    hidden = chain.stride // BARRIER - 1
    visible = sum(record.before != record.after for record in records)
    # The stage at burn is unrecorded. Every count 0..hidden could
    # precede the first recorded before-stage.
    possible = (1 << (hidden + 1)) - 1
    for previous, current in zip(records, records[1:]):
        if previous.after == current.before:
            # With 17 stages a closed walk can use zero or at least two switches.
            updated = possible
            for count in range(2, hidden + 1):
                updated |= possible << count
        else:
            updated = 0
            for count in range(1, hidden + 1):
                updated |= possible << count
        possible = updated
    remaining = switches - visible
    require(remaining >= 0 and (possible >> remaining) & 1,
            "postburn switch count is inconsistent with the visible and hidden transitions")


def replay_zero(chain, records, refreshes, switches):
    uniform = (1.0 / STAGES,) * STAGES
    saved = {record.update: record for record in records}
    before = 16 * chain.replica // 3
    counted_refreshes = counted_switches = 0
    for update in range(BARRIER, records[-1].update + 1, BARRIER):
        draw = label_uniform(chain.seed, update, chain.replica)
        label = f"beta-zero replay update {update}" if update >= chain.burn else None
        after = choose_stage(draw, uniform, label)
        if update > chain.burn:
            counted_refreshes += 1
            counted_switches += int(before != after)
        if update in saved:
            record = saved[update]
            require((record.before, record.after) == (before, after),
                    f"beta-zero full replay disagrees at frame {record.index}")
        before = after
    require((counted_refreshes, counted_switches) == (refreshes, switches),
            "beta-zero footer does not match the independent full replay")


def reduce(stream, reader):
    chain = header(stream, reader)
    patches = tuple(patch(color, reader) for color in (0, 1))
    records = tuple(frame(stream, index, chain, patches, reader) for index in range(chain.frames))
    footer = stream.readline().split()
    require(len(footer) == 4 and footer[0] == "DONE", "invalid R470 footer")
    frames, refreshes, switches = reader.uints(footer[1:], "R470 footer")
    require(frames == chain.frames and refreshes == chain.frames * chain.stride // BARRIER
            and 0 <= switches <= refreshes, "footer counters disagree with registration")
    require(not stream.readline(), "extra record after the R470 footer")
    check_switches(chain, records, switches)
    if chain.cell == 0:
        replay_zero(chain, records, refreshes, switches)

    for record in records:
        print("sheet", chain.cell, chain.mode, chain.replica, record.index, record.before,
              record.after, *(f"{value:.17e}" for value in record.endpoints))
    print("switches", chain.cell, chain.mode, chain.replica, refreshes, switches)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chain", nargs="?", default="-", help="one private R470 chain or - for stdin")
    parser.add_argument("--r461-reader", type=Path, help="exact pinned R461 source file")
    args = parser.parse_args()
    reader = pinned_reader(args.r461_reader)
    source = nullcontext(sys.stdin) if args.chain == "-" else Path(args.chain).open(encoding="ascii")
    with source as stream:
        reduce(stream, reader)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(2) from error
