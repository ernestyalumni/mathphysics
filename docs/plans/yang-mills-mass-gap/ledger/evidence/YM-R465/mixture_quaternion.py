#!/usr/bin/env python3
"""Read one R465 chain and reconstruct its two local sign posteriors and label draws."""

import argparse
from contextlib import nullcontext
from dataclasses import dataclass
from hashlib import sha256
import math
from pathlib import Path
import re
import subprocess
import sys
from types import ModuleType


R461_REVISION = "79746054"
R461_PATH = "docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R461/bridge_quaternion.py"
R461_DIGEST = "def5be528a98627ff52ea740dba59e7258150e2d8865d041471ac52105940a90"
BIASES = {0: 0.0, 2: 0.49, 4: 0.53, 5: 0.86}
POSTERIOR_TOL = 2e-11
BARRIER = 4
LABEL_SEED_XOR = 0x81AA38F0986D4B57
WORD = 1 << 32
MASK32 = WORD - 1
STEP53 = 2.0**-53
DECIMAL = re.compile(r"([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+))(?:[eE][+-]?[0-9]+)?")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pinned_reader(path):
    if path is not None:
        source = path.read_bytes()
        origin = str(path)
    else:
        origin = f"{R461_REVISION}:{R461_PATH}"
        result = subprocess.run(
            ["git", "show", origin],
            cwd=Path(__file__).resolve().parent,
            capture_output=True,
            check=False,
        )
        require(result.returncode == 0,
                "local R461 pin unavailable; supply its exact source with --r461-reader")
        source = result.stdout
    require(sha256(source).hexdigest() == R461_DIGEST, "R461 reader failed its exact SHA-256 pin")
    # Execute precisely the authenticated bytes. A dataclass definition
    # in the reader needs the private module name registered in sys.modules.
    name = "_r465_pinned_r461"
    reader = ModuleType(name)
    reader.__file__ = origin
    sys.modules[name] = reader
    exec(compile(source, origin, "exec"), reader.__dict__)
    return reader


@dataclass(frozen=True)
class Chain:
    base: object
    mode: int
    seed: int
    bias: float


@dataclass(frozen=True)
class Frame:
    index: int
    update: int
    before: int
    after: int
    q_full: float
    q_joint: float


class LinkBlock:
    """Delegate the unchanged LINK/END layout to the pinned R461 reader."""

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
    require(len(fields) == 16 and fields[0] == "R465", "invalid R465 chain header")
    cell, mode, replica, seed, *sides = reader.uints(fields[1:9], "R465 chain header")
    require(cell in BIASES and mode in (0, 1) and replica in range(4),
            "unregistered R465 cell, mode, or replica")
    beta, bias = map(float, fields[9:11])
    first, = reader.uints(fields[11:12], "FIRST")
    offsets = reader.uints(fields[12].split(","), "OFFSETS")
    burn, frames, stride = reader.uints(fields[13:16], "burn, frames, and stride")

    registered_sides, registered_beta, *schedule = reader.CELL_DATA[cell]
    require(tuple(sides) == registered_sides and (first, offsets, burn, frames, stride) == tuple(schedule)
            and beta == float(registered_beta) and bias == BIASES[cell],
            "R465 header geometry, coupling, bias, or schedule differs from registration")
    require(burn % BARRIER == 0 and stride % BARRIER == 0,
            "burn and stride must be multiples of the label barrier")
    require(seed == 9465000000 + 10000 * cell + 1000 * mode + 100 * replica,
            "wrong registered R465 seed")
    return Chain(reader.Chain(cell, replica, tuple(sides), beta, first, offsets, burn, frames, stride),
                 mode, seed, bias)


def label_uniform(seed, update, replica):
    """First open01 from the registered Philox4x32-10 label stream."""
    seed ^= LABEL_SEED_XOR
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
    digits = match[1].lstrip("+-").replace(".", "").lstrip("0")
    require(len(digits) >= 17, f"{label}: probability lacks registered serialization precision")
    value = float(token)
    require(math.isfinite(value) and 0.0 < value < 1.0, f"{label}: probability outside (0,1)")
    return value


def posterior(minus, plus, log_bias):
    biased = math.exp(log_bias) * minus
    value = biased / (biased + plus)
    require(math.isfinite(value) and 0.0 < value < 1.0, "invalid normalized posterior")
    return value


def frame(stream, reader, chain, keys, plans, index):
    base = chain.base
    label = f"cell {base.cell}, mode {chain.mode}, replica {base.replica}, frame {index}"
    fields = stream.readline().split()
    require(len(fields) == 7 and fields[0] == "FRAME", f"{label}: invalid FRAME record")
    saved_index, update, before, after = reader.uints(fields[1:5], label)
    require(saved_index == index and update == base.burn + (index + 1) * base.stride,
            f"{label}: wrong frame or update counter")
    require(before in (0, 1) and after in (0, 1), f"{label}: labels must be bits")
    saved_draw = probability(fields[5], f"{label}, UNIFORM")
    saved_posterior = probability(fields[6], f"{label}, POSTERIOR")
    draw = label_uniform(chain.seed, update, base.replica)
    require(saved_draw == draw, f"{label}: saved label draw differs from Philox")
    links = reader.linked_quaternions(LinkBlock(stream, index, update), index, base, keys)
    weights = reader.bridge(links, plans, base.beta)
    q_full = posterior(weights[0], weights[1], chain.bias)
    q_joint = posterior(weights[2], weights[3], chain.bias)
    active_posterior = q_full if chain.mode == 0 else q_joint
    require(abs(saved_posterior - active_posterior) <= POSTERIOR_TOL,
            f"{label}: saved posterior disagrees with the active reconstruction")
    require(min(abs(draw - saved_posterior), abs(draw - active_posterior)) > POSTERIOR_TOL,
            f"{label}: label threshold tie within the comparison tolerance")
    require(after == int(draw < active_posterior) == int(draw < saved_posterior),
            f"{label}: AFTER disagrees with the label threshold")
    if base.cell == 0:
        require(weights == (1.0, 1.0, 1.0, 1.0)
                and saved_posterior == q_full == q_joint == 0.5,
                f"{label}: beta-zero posterior is not exactly one half")
    return Frame(index, update, before, after, q_full, q_joint)


def visible_switch_bounds(records, stride):
    hidden = stride // BARRIER - 1
    visible = sum(record.before != record.after for record in records)
    # Before the first saved barrier the postburn label is unobserved.
    lower, upper = visible, visible + hidden
    for previous, current in zip(records, records[1:]):
        parity = int(previous.after != current.before)
        require(parity <= hidden, "saved labels disagree across consecutive barriers")
        lower += parity
        upper += hidden - ((hidden - parity) % 2)
    return lower, upper


def check_zero_path(chain, records, refreshes, switches):
    base = chain.base
    saved = {record.update: record for record in records}
    before = base.replica % 2
    counted_refreshes = counted_switches = 0
    labels = set()
    for update in range(BARRIER, records[-1].update + 1, BARRIER):
        after = int(label_uniform(chain.seed, update, base.replica) < 0.5)
        if update > base.burn:
            counted_refreshes += 1
            counted_switches += int(before != after)
            labels.update((before, after))
        if update in saved:
            item = saved[update]
            require((item.before, item.after) == (before, after),
                    f"beta-zero frame {item.index}: labels disagree with full Philox replay")
        before = after
    require((counted_refreshes, counted_switches) == (refreshes, switches),
            "beta-zero footer disagrees with full Philox replay")
    require(labels == {0, 1}, "beta-zero chain did not occupy both labels after burn")


def reduce(stream, reader):
    chain = header(stream, reader)
    base = chain.base
    keys, plans = reader.patch(base)
    records = tuple(frame(stream, reader, chain, keys, plans, index) for index in range(base.frames))
    footer = stream.readline().split()
    require(len(footer) == 4 and footer[0] == "DONE", "invalid R465 DONE footer")
    frames, refreshes, switches = reader.uints(footer[1:], "R465 footer")
    require(frames == base.frames and refreshes == base.frames * base.stride // BARRIER
            and 0 <= switches <= refreshes,
            "R465 footer counters disagree with the registered schedule")
    require(not stream.readline(), "extra data after the R465 DONE footer")
    lower, upper = visible_switch_bounds(records, base.stride)
    require(lower <= switches <= upper, "R465 footer switches disagree with visible label transitions")
    if base.cell == 0:
        check_zero_path(chain, records, refreshes, switches)

    for record in records:
        print("mixture", base.cell, chain.mode, base.replica, record.index, record.before, record.after,
              f"{record.q_full:.17e}", f"{record.q_joint:.17e}")
    print("switches", base.cell, chain.mode, base.replica, refreshes, switches)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chain", nargs="?", default="-", help="one private chain, or - for stdin")
    parser.add_argument("--r461-reader", type=Path, help="exact pinned R461 source file to authenticate")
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
