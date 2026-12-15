"""Compare R504 frame and audit rows, preserving all preregistered gates."""

from math import isfinite
from pathlib import Path
from statistics import fmean, stdev
import argparse
import json

BETA = (0, 8, 32)
FRAMES = 512
AUDITS = (0, 1, 15, 31, 63, 127, 255, 511)
EPS = 2e-12


def read(path, cell, replica):
    scores, audit = {}, {}
    for row in path.read_text().splitlines():
        kind, c, r, f, *payload = row.split()
        frame = int(f)
        if (int(c), int(r)) != (cell, replica):
            raise ValueError("chain tag mismatch")
        if kind == "R504ROW" and len(payload) == 5 and frame not in scores:
            scores[frame] = tuple(map(float, payload))
        elif kind == "R504AUDIT" and len(payload) == 3 and (frame, int(payload[0])) not in audit:
            audit[frame, int(payload[0])] = tuple(map(float, payload[1:]))
        else:
            raise ValueError("unrecognized or duplicate record")
    if set(scores) != set(range(FRAMES)):
        raise ValueError("wrong frame set")
    if set(audit) != {(f, i) for f in AUDITS for i in range(32)}:
        raise ValueError("wrong audit set")
    return scores, audit


def stats(rows):
    mean, *products = map(fmean, zip(*rows))
    return (mean, *(value-mean*mean for value in products))


def max_shift(before, after):
    diffs = [abs(a-b) for a, b in zip(before, after)]
    return diffs[0], max(diffs[1:])


def pool(chains):
    return [value for chain in chains for value in chain]


def compare_chain(primary, independent, cell, replica):
    a, aa = read(primary, cell, replica)
    b, bb = read(independent, cell, replica)
    errors = {"paired": 0.0, "cyclic": 0.0, "audit": 0.0}
    for f in a:
        if not all(map(isfinite, (*a[f], *b[f]))):
            raise ArithmeticError("nonfinite row")
        errors["paired"] = max(errors["paired"], *(abs(x-y) for x, y in zip(a[f], b[f])))
        errors["cyclic"] = max(errors["cyclic"], abs(a[f][2]-a[f][4]), abs(b[f][2]-b[f][4]))
    for index in aa:
        if not all(map(isfinite, (*aa[index], *bb[index]))):
            raise ArithmeticError("nonfinite audit")
        errors["audit"] = max(errors["audit"],
                              *(abs(x-y) for x, y in zip(aa[index], bb[index])),
                              abs(aa[index][0]-aa[index][1]), abs(bb[index][0]-bb[index][1]))
    if max(errors.values()) > EPS:
        raise ArithmeticError(errors)
    return [a[f] for f in range(FRAMES)], errors


def diagnostics(chains, beta):
    half = FRAMES//2
    full = stats(pool(chains))
    entries = [stats(chain) for chain in chains]
    halves = [[stats(chain[:half]), stats(chain[half:])] for chain in chains]
    shifts = [max_shift(*pair) for pair in halves]
    pooled_halves = [stats(pool([c[:half] for c in chains])),
                     stats(pool([c[half:] for c in chains]))]
    pooled_shifts = max_shift(*pooled_halves)
    blocks = {}
    for width in (16, 32, 64, 128):
        values = [[stats(chain[i:i+width]) for i in range(0, FRAMES, width)]
                  for chain in chains]
        blocks[width] = {"by_chain": values, "deviations": tuple(map(stdev, zip(*pool(values))))}
    if beta == 0:
        mean_shift, cov_shift = max_shift(full, (0.5, 1/16, 0, 0, 0))
        gates = {"haar_targets": mean_shift <= .008 and cov_shift <= .006,
                 "chain_halves": max(pool(shifts)) <= .02}
    else:
        worst = tuple(map(max, zip(*shifts)))
        block128 = [max_shift(v, center)
                    for values, center in zip(blocks[128]["by_chain"], entries) for v in values]
        worst_block = tuple(map(max, zip(*block128)))
        _, c0, c1, c2, _ = full
        gates = {
            "chain_halves": worst[0] <= .08 and worst[1] <= .06,
            "pooled_halves": pooled_shifts[0] <= .04 and pooled_shifts[1] <= .03,
            "block128": worst_block[0] <= .12 and worst_block[1] <= .10,
            "monotonic_pool": c0+.012 >= c1 and c1+.012 >= c2 and c2 >= -.012,
        }
        if beta == 32:
            gates["relative_lag_suppression"] = c0 >= .015 and c1 <= c0/2+.010 and c2 <= c0/3+.010
    return {
        "beta": beta, "pooled": full, "chains": entries, "halves": halves,
        "individual_half_shifts": shifts, "pooled_halves": pooled_halves,
        "pooled_half_shifts": pooled_shifts, "blocks": blocks, "gates": gates,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primary", type=Path)
    parser.add_argument("independent", type=Path)
    args = parser.parse_args()
    max_delta = {"paired": 0.0, "cyclic": 0.0, "audit": 0.0}
    report = {"cells": []}
    for cell, beta in enumerate(BETA):
        chains = []
        for replica in range(4):
            name = f"c{cell}r{replica}.rows"
            chain, err = compare_chain(args.primary / name, args.independent / name, cell, replica)
            chains.append(chain)
            for key, value in err.items():
                max_delta[key] = max(max_delta[key], value)
        report["cells"].append(diagnostics(chains, beta))
    report["maximum_errors"] = max_delta
    report["total_frame_rows"] = len(BETA)*4*FRAMES
    report["total_audit_rows"] = len(BETA)*4*len(AUDITS)*32
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
