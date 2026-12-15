#!/usr/bin/env python3
"""YM-R453 independent inactive-dual compatibility checker.

Python 3.9+, standard library only. One mask stream on stdin.
Frame records on stdout. Diagnostics on stderr.

The right-hand side of every frame is the pure dual homology class 23.
Twist c is not added to it. Link boundaries and the six period bits share
one integer: links in the low bits, periods 01,02,03,12,13,23 above them.
"""

from __future__ import annotations

import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple

WORD_BITS = 64
WORD_BUDGET = 25_000_000
G6_SECONDS = 300.0
G6_FRAMES = 128
SMALL_CELLS = frozenset((0, 1, 2))
SEED0 = 9453000000

# Orientation order is the external face order.
ORIENTS = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
ORIENT_INDEX = {pair: index for index, pair in enumerate(ORIENTS)}
COMPLEMENT = {
    (0, 1): (2, 3),
    (0, 2): (1, 3),
    (0, 3): (1, 2),
    (1, 2): (0, 3),
    (1, 3): (0, 2),
    (2, 3): (0, 1),
}
PERIOD_23 = ORIENT_INDEX[(2, 3)]

# (sides, burn-in updates, frames, stride). Beta is not part of the equation.
MANIFEST = {
    0: ((4, 4, 4, 4), 64, 32, 4),
    1: ((2, 2, 2, 2), 512, 128, 8),
    2: ((4, 4, 4, 4), 4096, 128, 16),
    3: ((6, 12, 12, 12), 4096, 128, 16),
}


class FormatError(Exception):
    """The mask stream disagrees with the frozen manifest or the geometry."""


def popcount(value: int) -> int:
    return bin(value).count("1")


def parse_u(token: str, label: str) -> int:
    if not token or any(ch not in "0123456789" for ch in token):
        raise FormatError("bad integer %s %s" % (label, token))
    return int(token)


class Budget:
    """Deterministic 64-bit XOR-limb allowance plus a measured deadline."""

    def __init__(self, limit: int, deadline: Optional[float]) -> None:
        self.words = 0
        self.limit = limit
        self.deadline = deadline
        self.operations = 0
        self.exceeded = False
        self.reason = ""

    def xor(self, left: int, right: int) -> int:
        width = left.bit_length()
        other = right.bit_length()
        if other > width:
            width = other
        if width:
            self.words += (width + WORD_BITS - 1) // WORD_BITS
        self.operations += 1
        if self.words > self.limit:
            self.exceeded = True
            self.reason = "words"
        elif (
            self.deadline is not None
            and (self.operations & 63) == 0
            and time.perf_counter() >= self.deadline
        ):
            self.exceeded = True
            self.reason = "wall"
        return left ^ right


class Geometry:
    """Cached dual boundaries and the two coordinate-plane masks."""

    def __init__(self, lengths: Tuple[int, int, int, int]) -> None:
        self.L = lengths
        n_sites = 1
        for side in lengths:
            if side < 2 or side % 2 != 0:
                raise FormatError("side %s is not an even lattice length" % side)
            n_sites *= side
        self.n_sites = n_sites
        self.n_faces = 6 * n_sites
        self.n_links = 4 * n_sites
        self.n_bits = self.n_links + 6
        self.rhs = 1 << (self.n_links + PERIOD_23)
        self.packed = [self._packed(face) for face in range(self.n_faces)]
        self.planes = self._group_masks(plane=True)
        self.stacks = self._group_masks(plane=False)
        plane_faces = lengths[0] * lengths[1]
        stack_faces = lengths[2] * lengths[3]
        for mask in self.planes:
            if popcount(mask) != plane_faces:
                raise RuntimeError("01 plane mask has the wrong face count")
        for mask in self.stacks:
            if popcount(mask) != stack_faces:
                raise RuntimeError("01 stack mask has the wrong face count")

    def site(self, x0: int, x1: int, x2: int, x3: int) -> int:
        _l0, l1, l2, l3 = self.L
        return ((x0 * l1 + x1) * l2 + x2) * l3 + x3

    def _group_masks(self, plane: bool) -> Tuple[int, ...]:
        l0, l1, l2, l3 = self.L
        groups: List[int] = []
        if plane:
            outer_a, outer_b = l2, l3
        else:
            outer_a, outer_b = l0, l1
        for aa in range(outer_a):
            for bb in range(outer_b):
                mask = 0
                if plane:
                    for x0 in range(l0):
                        for x1 in range(l1):
                            mask |= 1 << (self.site(x0, x1, aa, bb) * 6)
                else:
                    for x2 in range(l2):
                        for x3 in range(l3):
                            mask |= 1 << (self.site(aa, bb, x2, x3) * 6)
                groups.append(mask)
        return tuple(groups)

    def plane_witness(self, active: int) -> bool:
        for mask in self.planes:
            if active & mask == mask:
                return True
        return False

    def inactive_stack(self, active: int) -> bool:
        for mask in self.stacks:
            if active & mask == 0:
                return True
        return False

    def _link(self, y: Sequence[int], mu: int) -> int:
        return self.site(y[0], y[1], y[2], y[3]) * 4 + mu

    def _packed(self, face: int) -> int:
        site, orient = divmod(face, 6)
        _l0, l1, l2, l3 = self.L
        x3 = site % l3
        site //= l3
        x2 = site % l2
        site //= l2
        x1 = site % l1
        x0 = site // l1
        i, j = ORIENTS[orient]
        k, l = COMPLEMENT[(i, j)]
        x = (x0, x1, x2, x3)
        y = [0, 0, 0, 0]
        y[i] = x[i]
        y[j] = x[j]
        y[k] = (x[k] - 1) % self.L[k]
        y[l] = (x[l] - 1) % self.L[l]
        p, q = k, l
        vec = 0
        vec |= 1 << self._link(y, p)
        vec |= 1 << self._link(y, q)
        yp = list(y)
        yq = list(y)
        yp[p] = (y[p] + 1) % self.L[p]
        yq[q] = (y[q] + 1) % self.L[q]
        vec |= 1 << self._link(yp, q)
        vec |= 1 << self._link(yq, p)
        # Seam representative: dual ab-face based at y_a = y_b = 0.
        if y[p] == 0 and y[q] == 0:
            vec |= 1 << (self.n_links + ORIENT_INDEX[(p, q)])
        return vec


class Chain:
    def __init__(
        self,
        cell: int,
        twist: int,
        replica: int,
        seed: int,
        lengths: Tuple[int, int, int, int],
        frames: int,
        stride: int,
        burn: int,
        geometry: Geometry,
    ) -> None:
        self.cell = cell
        self.twist = twist
        self.replica = replica
        self.seed = seed
        self.lengths = lengths
        self.frames = frames
        self.stride = stride
        self.burn = burn
        self.geometry = geometry
        self.counts: List[int] = []
        self.witnesses: List[int] = []
        self.masks: List[int] = []
        self.statuses: List[str] = []
        self.words = 0
        self.solve_seconds = 0.0
        self.word_aborts = 0
        self.wall_aborts = 0
        self.design_unknown = 0


def expected_seed(cell: int, twist: int, replica: int) -> int:
    return SEED0 + 10000 * cell + 1000 * twist + 100 * replica


def parse_mask(token: str, n_faces: int) -> int:
    nbytes = (n_faces + 7) // 8
    if len(token) != 2 * nbytes:
        raise FormatError("hex length %s for %s faces" % (len(token), n_faces))
    if any(ch not in "0123456789abcdef" for ch in token):
        raise FormatError("hex is not lowercase face bytes")
    mask = 0
    for index in range(nbytes):
        byte = int(token[2 * index : 2 * index + 2], 16)
        mask |= byte << (8 * index)
    extra = n_faces % 8
    if extra and (int(token[-2:], 16) >> extra):
        raise FormatError("last hex byte has nonzero padding")
    if mask >> n_faces:
        raise FormatError("mask has bits above the face count")
    return mask


def parse_header(line: str) -> Tuple[int, int, int, int, Tuple[int, int, int, int], int, int, int]:
    parts = line.split()
    if len(parts) != 11 or parts[0] != "R453":
        raise FormatError("bad header")
    cell = parse_u(parts[1], "cell")
    twist = parse_u(parts[2], "c")
    replica = parse_u(parts[3], "r")
    seed = parse_u(parts[4], "seed")
    lengths = (
        parse_u(parts[5], "L0"),
        parse_u(parts[6], "L1"),
        parse_u(parts[7], "L2"),
        parse_u(parts[8], "L3"),
    )
    frames = parse_u(parts[9], "frames")
    stride = parse_u(parts[10], "stride")
    if cell not in MANIFEST:
        raise FormatError("cell %s is outside the frozen table" % cell)
    if twist not in (0, 1) or replica not in (0, 1, 2, 3):
        raise FormatError("c,r %s,%s is outside four chains per twist" % (twist, replica))
    manifest_l, burn, manifest_frames, manifest_stride = MANIFEST[cell]
    if lengths != manifest_l or frames != manifest_frames or stride != manifest_stride:
        raise FormatError("chain manifest mismatch for cell %s" % cell)
    if seed != expected_seed(cell, twist, replica):
        raise FormatError(
            "seed %s != %s for cell %s c %s r %s"
            % (seed, expected_seed(cell, twist, replica), cell, twist, replica)
        )
    return cell, twist, replica, seed, lengths, frames, stride, burn


def parse_stream(text: str, catalog: Dict[Tuple[int, int, int, int], Geometry]) -> List[Chain]:
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines:
        raise FormatError("empty input")
    chains: List[Chain] = []
    index = 0
    while index < len(lines):
        cell, twist, replica, seed, lengths, frames, stride, burn = parse_header(lines[index])
        geometry = catalog.get(lengths)
        if geometry is None:
            geometry = Geometry(lengths)
            catalog[lengths] = geometry
        chain = Chain(cell, twist, replica, seed, lengths, frames, stride, burn, geometry)
        index += 1
        for frame_id in range(frames):
            if index >= len(lines):
                raise FormatError("missing frame %s" % frame_id)
            parts = lines[index].split()
            index += 1
            if len(parts) != 5:
                raise FormatError("frame %s does not have 5 fields" % frame_id)
            got_id = parse_u(parts[0], "id")
            update = parse_u(parts[1], "update")
            count = parse_u(parts[2], "count")
            witness = parse_u(parts[3], "witness")
            if got_id != frame_id:
                raise FormatError("frame index %s != %s" % (got_id, frame_id))
            expect = burn + (frame_id + 1) * stride
            if update != expect:
                raise FormatError("frame %s update %s != %s" % (frame_id, update, expect))
            if witness not in (0, 1):
                raise FormatError("frame %s witness is not 0 or 1" % frame_id)
            mask = parse_mask(parts[4], geometry.n_faces)
            ones = popcount(mask)
            if count != ones:
                raise FormatError("frame %s count %s != popcount %s" % (frame_id, count, ones))
            got_witness = 1 if geometry.plane_witness(mask) else 0
            if witness != got_witness:
                raise FormatError(
                    "frame %s witness %s != recomputed %s" % (frame_id, witness, got_witness)
                )
            chain.counts.append(count)
            chain.witnesses.append(witness)
            chain.masks.append(mask)
        if index >= len(lines):
            raise FormatError("missing DONE")
        done = lines[index].split()
        index += 1
        if len(done) != 2 or done[0] != "DONE":
            raise FormatError("missing DONE")
        if parse_u(done[1], "done") != frames:
            raise FormatError("DONE %s != %s frames" % (done[1], frames))
        chains.append(chain)
    return chains


def leading_insert(vec: int, basis: List[int], budget: Budget) -> None:
    while vec and not budget.exceeded:
        pivot = vec.bit_length() - 1
        row = basis[pivot]
        if row == 0:
            basis[pivot] = vec
            return
        vec = budget.xor(vec, row)


def absorb(target: int, basis: List[int], budget: Budget) -> int:
    while target and not budget.exceeded:
        pivot = target.bit_length() - 1
        row = basis[pivot]
        if row == 0:
            return target
        target = budget.xor(target, row)
    return target


def solve_frame(geometry: Geometry, active: int, deadline: Optional[float]) -> Tuple[str, int, str]:
    """Return status, word updates, and abort reason."""
    if geometry.plane_witness(active):
        return "no", 0, ""
    if deadline is not None and time.perf_counter() >= deadline:
        return "unknown", 0, "wall"
    # A fully inactive 01 stack dualizes to an explicit pure 23-cycle.
    if geometry.inactive_stack(active):
        return "yes", 0, ""
    budget = Budget(WORD_BUDGET, deadline)
    basis = [0] * geometry.n_bits
    target = geometry.rhs
    for face, vec in enumerate(geometry.packed):
        if (active >> face) & 1:
            continue
        leading_insert(vec, basis, budget)
        if budget.exceeded:
            return "unknown", budget.words, budget.reason
        target = absorb(target, basis, budget)
        if budget.exceeded:
            return "unknown", budget.words, budget.reason
        if target == 0:
            return "yes", budget.words, ""
    if target == 0:
        return "yes", budget.words, ""
    return "no", budget.words, ""


def should_solve(cell: int, frame_id: int) -> bool:
    return cell in SMALL_CELLS or frame_id < G6_FRAMES


def classify(chain: Chain) -> None:
    started = time.perf_counter()
    deadline = started + G6_SECONDS
    for frame_id, mask in enumerate(chain.masks):
        if chain.witnesses[frame_id]:
            chain.statuses.append("no")
            continue
        if not should_solve(chain.cell, frame_id):
            chain.statuses.append("unknown")
            chain.design_unknown += 1
            continue
        frame_deadline = deadline if chain.cell == 3 and frame_id < G6_FRAMES else None
        tick = time.perf_counter()
        status, words, reason = solve_frame(chain.geometry, mask, frame_deadline)
        chain.solve_seconds += time.perf_counter() - tick
        chain.words += words
        if reason == "words":
            chain.word_aborts += 1
        elif reason == "wall":
            chain.wall_aborts += 1
        chain.statuses.append(status)


def interval(statuses: Sequence[str]) -> Tuple[int, int]:
    yes = 0
    unknown = 0
    for status in statuses:
        if status == "yes":
            yes += 1
        elif status == "unknown":
            unknown += 1
    return yes, yes + unknown


def fraction(numerator: int, denominator: int) -> float:
    if denominator == 0:
        return 0.0
    return numerator / float(denominator)


def harmonic(left: float, right: float) -> float:
    if left <= 0.0 or right <= 0.0:
        return 0.0
    return 2.0 / ((1.0 / left) + (1.0 / right))


def chain_diagnostic(chain: Chain) -> str:
    yes, upper = interval(chain.statuses)
    no = sum(status == "no" for status in chain.statuses)
    unknown = upper - yes
    g6_lower, g6_upper = interval(chain.statuses[:G6_FRAMES])
    mid = chain.frames // 2
    h0_lower, h0_upper = interval(chain.statuses[:mid])
    h1_lower, h1_upper = interval(chain.statuses[mid:])
    active = fraction(sum(chain.counts), chain.frames * chain.geometry.n_faces)
    witness = fraction(sum(chain.witnesses), chain.frames)
    return (
        "chain cell=%s c=%s r=%s frames=%s yes=%s no=%s unknown=%s "
        "lower=%s upper=%s g6_lower=%s g6_upper=%s "
        "h0_lower=%s h0_upper=%s h1_lower=%s h1_upper=%s "
        "witness_frac=%.6f active_frac=%.6f solve_seconds=%.6f words=%s "
        "word_aborts=%s wall_aborts=%s design_unknown=%s"
        % (
            chain.cell,
            chain.twist,
            chain.replica,
            chain.frames,
            yes,
            no,
            unknown,
            yes,
            upper,
            g6_lower,
            g6_upper,
            h0_lower,
            h0_upper,
            h1_lower,
            h1_upper,
            witness,
            active,
            chain.solve_seconds,
            chain.words,
            chain.word_aborts,
            chain.wall_aborts,
            chain.design_unknown,
        )
    )


def harmonic_diagnostics(chains: Sequence[Chain]) -> List[str]:
    by_cell: Dict[int, Dict[int, List[Chain]]] = {}
    for chain in chains:
        by_cell.setdefault(chain.cell, {}).setdefault(chain.twist, []).append(chain)
    lines: List[str] = []
    for cell in sorted(by_cell):
        groups = by_cell[cell]
        if 0 not in groups or 1 not in groups:
            continue

        def mean_frac(group: Sequence[Chain], g6: bool) -> Tuple[float, float]:
            lowers = []
            uppers = []
            for chain in group:
                statuses = chain.statuses[:G6_FRAMES] if g6 else chain.statuses
                lower, upper = interval(statuses)
                width = len(statuses)
                lowers.append(fraction(lower, width))
                uppers.append(fraction(upper, width))
            return sum(lowers) / float(len(lowers)), sum(uppers) / float(len(uppers))

        low0, up0 = mean_frac(groups[0], False)
        low1, up1 = mean_frac(groups[1], False)
        g0, gu0 = mean_frac(groups[0], True)
        g1, gu1 = mean_frac(groups[1], True)
        lines.append(
            "harmonic cell=%s c0=%s c1=%s lower_frac=%.6f upper_frac=%.6f "
            "g6_lower_frac=%.6f g6_upper_frac=%.6f"
            % (
                cell,
                len(groups[0]),
                len(groups[1]),
                harmonic(low0, low1),
                harmonic(up0, up1),
                harmonic(g0, g1),
                harmonic(gu0, gu1),
            )
        )
    return lines


def emit(chains: Sequence[Chain]) -> None:
    out = [
        "frame %s %s %s %s %s %s"
        % (chain.cell, chain.twist, chain.replica, frame_id, chain.witnesses[frame_id], status)
        for chain in chains
        for frame_id, status in enumerate(chain.statuses)
    ]
    sys.stdout.write("\n".join(out) + "\n")
    err = [
        "diagnostic program=ym-r453-independent-dual "
        "seam=y_a=0,y_b=0 period=01,02,03,12,13,23 rhs=pure23 "
        "update=burn+(id+1)*stride word=64 limb-xor "
        "budget_words=%s g6_seconds=300 small_cells=0,1" % WORD_BUDGET
    ]
    err.extend(chain_diagnostic(chain) for chain in chains)
    err.extend(harmonic_diagnostics(chains))
    sys.stderr.write("\n".join(err) + "\n")


def main(argv: Sequence[str]) -> int:
    if len(argv) != 1:
        sys.stderr.write("error: read one mask stream on stdin\n")
        return 1
    try:
        chains = parse_stream(sys.stdin.read(), {})
        for chain in chains:
            classify(chain)
    except FormatError as exc:
        sys.stderr.write("error: %s\n" % exc)
        return 1
    emit(chains)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
