"""Verify replica exchanges with independent complex-SU(2) arithmetic."""

from argparse import ArgumentParser
from collections import Counter
import hashlib
import itertools
import json
import math
from pathlib import Path
import struct
import subprocess
from statistics import fmean


BETAS = (1.75, 1.85, 1.95, 2.05, 2.15, 2.25, 2.32, 2.3898)
BIAS_CENTS = (0, 115, 217, 320, 368, 433, 468, 491, 460, 497, 490, 479, 403, 364, 290, 198, 90)
MASK32 = (1 << 32) - 1
TORUS = tuple(tuple((i >> (2 * mu)) & 3 for mu in range(4)) for i in range(256))
FIELD = struct.Struct("<4096d")


def require(test, message):
    if not test:
        raise ValueError(message)


def matrix_source():
    prior = "2469a98b:docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R470/sheet_matrix_kimi.py"
    source = subprocess.check_output(
        ["git", "-C", str(Path(__file__).resolve().parent), "show", prior])
    require(hashlib.sha256(source).hexdigest() ==
            "aa079341396f47d70163f7de635895794dbd48e3681504846201d02d9909395c",
            "independent Kimi matrix source digest mismatch")
    namespace = {"__name__": "r470_independent"}
    exec(compile(source, prior, "exec"), namespace)
    return namespace


def swap_uniform(chain, update, rung):
    key = 9492000000 + chain
    k0, k1 = key & MASK32, key >> 32
    c0, c1, c2, c3 = 0, update, rung, chain
    for _ in range(10):
        p0, p1 = 0xD2511F53 * c0, 0xCD9E8D57 * c2
        c0, c1, c2, c3 = ((p1 >> 32) ^ c1 ^ k0, p1 & MASK32,
                          (p0 >> 32) ^ c3 ^ k1, p0 & MASK32)
        k0, k1 = (k0 + 0x9E3779B9) & MASK32, (k1 + 0xBB67AE85) & MASK32
    top = ((c0 << 32) | c1) >> 11
    return min((top + .5) * 2**-53, 1 - 2**-53)


class MatrixAudit:
    def __init__(self):
        self.kin = matrix_source()
        _, self.stack, _, marked = self.kin["make_geometry"]()
        self.marked = marked[0]
        self.face_path = self.kin["plaquette_path"]
        self.index = {(*site, mu): 4 * s + mu for s, site in enumerate(TORUS)
                      for mu in range(4)}
        self.paths = [self.face_path(site, mu, nu) for site in TORUS
                      for mu, nu in itertools.combinations(range(4), 2)]
        self.stage_rank = {p: j for j, p in enumerate(self.stack)}
        self.compiled = [(tuple((self.index[key], adj) for key, adj in p),
                          self.stage_rank.get(p, 16)) for p in self.paths]

    def read_field(self, stream):
        data = stream.read(FIELD.size)
        require(len(data) == FIELD.size, "truncated binary audit field")
        values = FIELD.unpack(data)
        decode = self.kin["mat_from_q"]
        adjoint = self.kin["madj"]
        matrices = []
        for offset in range(0, len(values), 4):
            q = values[offset:offset + 4]
            require(abs(sum(x*x for x in q) - 1) <= 1e-8, "nonunit field in reader")
            matrix = decode(*q)
            matrices.append((matrix, adjoint(matrix)))
        return matrices

    def energy(self, mats, stage):
        product = self.kin["mprod"]
        trace = self.kin["half_trace"]
        return math.fsum((-1 if rank < stage else 1) *
                         trace(product(mats[idx][adj] for idx, adj in path))
                         for path, rank in self.compiled)

    def probabilities(self, mats):
        def path_value(path):
            return self.kin["mprod"](mats[self.index[key]][adj] for key, adj in path)

        raw = [-2 * BETAS[-1] * self.kin["half_trace"](path_value(path)) for path in self.stack]
        joint = list(raw)
        madd = self.kin["madd"]
        norm = self.kin["staple_norm"]
        logq = self.kin["log_haar_q"]
        for j, (a_paths, b_path) in self.marked.items():
            a = (0j, 0j, 0j, 0j)
            for path in a_paths:
                a = madd(a, path_value(path), 1)
            b = path_value(b_path)
            minus, plus = (BETAS[-1] * norm(madd(a, b, s)) for s in (-1, 1))
            joint[j] = logq(minus, 6 * BETAS[-1] + 1e-10) - logq(
                plus, 6 * BETAS[-1] + 1e-10)
        bias = [c / 100 for c in BIAS_CENTS]
        distributions = [self.kin["stage_probabilities"](u, bias) for u in (raw, joint)]
        return tuple(p[i] for p in distributions for i in (0, 16))


def read_chain(chain, ledger, binary, audit):
    tags = list(range(8))
    endpoints = [[] for _ in tags]
    proposed, accepted = Counter(), Counter()
    audited_pairs = 0
    saved = []
    max_energy_error = max_posterior_error = 0.0
    lines = iter(ledger.read_text().splitlines())

    with binary.open("rb") as raw:
        for barrier in range(1088):
            update = 16 * (barrier + 1)
            postburn = barrier - 63
            audits_due = postburn > 0 and postburn % 16 in (15, 0)
            high_due = postburn > 0 and postburn % 4 == 3
            high_stage = None
            high_field = None
            for rung in range(barrier % 2, 7, 2):
                tag, *fields = next(lines).split()
                require(tag == "SWAP" and len(fields) == 13, "unexpected swap schema")
                c, b, u, r, stage0, stage1, tag0, tag1 = map(int, fields[:8])
                require((c, b, u, r) == (chain, barrier, update, rung), "unexpected swap key")
                require((tag0, tag1) == tuple(tags[rung:rung + 2]), "incorrect origin history")
                require(0 <= stage0 <= 16 and 0 <= stage1 <= 16, "bad stage")
                energy0, energy1, logged, uniform = map(float, fields[8:12])
                require(all(map(math.isfinite, (energy0, energy1, logged, uniform))),
                        "nonfinite swap row")
                ratio = (BETAS[rung + 1] - BETAS[rung]) * (energy0 - energy1)
                require(abs(ratio - logged) < 2e-11, "wrong swap log ratio")
                draw = swap_uniform(chain, update, rung)
                require(uniform == draw, "wrong Philox uniform")
                require(abs(math.log(draw) - min(0, ratio)) > 2e-11, "swap tie near tolerance")
                moved = math.log(draw) < min(0, ratio)
                require(int(fields[12]) == int(moved), "wrong accept decision")
                if audits_due:
                    current_fields = []
                    for slot, (stage, value) in enumerate(((stage0, energy0), (stage1, energy1))):
                        kind, *key = next(lines).split()
                        require(kind == "AUDIT" and tuple(map(int, key)) ==
                                (chain, barrier, rung, slot), "wrong audit key")
                        field = audit.read_field(raw)
                        error = abs(audit.energy(field, stage) - value)
                        require(error <= 2e-10, "matrix energy disagreement")
                        max_energy_error = max(max_energy_error, error)
                        current_fields.append(field)
                    audited_pairs += 1
                    if rung == 6:
                        high_field = current_fields[0 if moved else 1]
                if rung == 6:
                    high_stage = stage0 if moved else stage1
                if moved:
                    tags[rung], tags[rung + 1] = tags[rung + 1], tags[rung]
                if postburn > 0:
                    proposed[rung] += 1
                    accepted[rung] += int(moved)

            if postburn > 0:
                for rung in (0, 7):
                    path = endpoints[tags[rung]]
                    if not path or rung != path[-1][1]:
                        path.append((barrier, rung))
            if high_due:
                kind, *fields = next(lines).split()
                require(kind == "HIGH" and len(fields) == 8, "bad high-rung row")
                require(tuple(map(int, fields[:4])) ==
                        (chain, barrier, update, high_stage), "wrong post-swap high label")
                weights = tuple(map(float, fields[4:]))
                require(all(0 < p < 1 for p in weights), "invalid high posterior")
                if high_field is not None:
                    error = max(abs(x - y) for x, y in zip(audit.probabilities(high_field), weights))
                    require(error <= 2e-11, "independent high posterior differs")
                    max_posterior_error = max(max_posterior_error, error)
                saved.append((high_stage, weights))
        require(raw.read(1) == b"", "extra binary data")
    require(next(lines, None) is None, "extra ledger rows")
    require(len(saved) == 256 and audited_pairs == 448, "incomplete prescribed audits")
    require(set(proposed) == set(range(7)) and all(n == 512 for n in proposed.values()),
            "incomplete rung proposals")

    ratios = [accepted[i] / proposed[i] for i in range(7)]
    occupancy = [sum(stage == j for stage, _ in saved) for j in range(17)]

    def log_mean(frames, offset):
        p0 = fmean(values[offset] for _, values in frames)
        p16 = fmean(values[offset + 1] for _, values in frames)
        return math.log(p16 / p0) - .9

    return {
        "chain": chain,
        "attempts_total": 3808,
        "audit_fields": 2 * audited_pairs,
        "audited_high_posteriors": 64,
        "maximum_matrix_energy_error": max_energy_error,
        "maximum_matrix_posterior_error": max_posterior_error,
        "adjacent_acceptance": ratios,
        "recorded_high_stage_counts": occupancy,
        "origin_endpoint_paths": endpoints,
        "bias_corrected_high_log_ratios": {
            method: {
                "full": log_mean(saved, offset),
                "halves": [log_mean(saved[i:i+128], offset) for i in (0, 128)],
                "quarters": [log_mean(saved[i:i+64], offset) for i in range(0, 256, 64)],
            } for method, offset in (("raw", 0), ("joint", 2))
        },
        "predictions": {
            "minimum_adjacent_acceptance_at_least_point08": min(ratios) >= .08,
            "some_origin_has_full_temperature_excursion": any(len(path) >= 3 for path in endpoints),
            "high_slot_visits_both_recorded_stage_endpoints": occupancy[0] > 0 and occupancy[-1] > 0,
        }
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("chain", type=int, choices=range(4))
    parser.add_argument("ledger", type=Path)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    result = read_chain(args.chain, args.ledger, args.binary, MatrixAudit())
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
