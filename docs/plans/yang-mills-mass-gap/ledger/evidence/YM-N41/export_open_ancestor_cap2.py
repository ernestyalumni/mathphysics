"""Capacity pilot for complete selected cap-two open-ancestor H/PH blocks.

No physical ancestor matrices, six moments, Fourier pairs, or GPU are used.
A fixed (a,c) ancestor-selector partial is retained while b rows stream.
"""
import argparse
import csv
import json
from hashlib import sha256
from itertools import product
from pathlib import Path

from common_frame_recoupled import IDENTITY, basis, compact_projection, insert, scale
from export_common_frame_host import BASIS_NAME, coefficients, projected_basis
from export_common_frame_cap2_streamed import h_rows, ph_rows
from open_ancestor_cap1 import WORDS, open_trace_word, eliminate_nonshared


CAP = 2
BLOCKS = ("000", "111", "212", "222")
OPEN_HEADER = ("ancestor_flat", "flat", "re_num", "re_den", "im_num", "im_den")
STATS_HEADER = ("a_p", "a_q", "c_p", "c_q", "b_p", "b_q", "ancestor_flat",
                "partial_nonzeros", "H_nonzeros", "PH_nonzeros")


def digest(path):
    result = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def rim_rows(n, rim, law):
    # Explicit row coverage, including an identically zero selector if present.
    rows = {(p, q): {} for p, q in product(range(n+1), repeat=2)}
    factor = (n+1)*law[n]**2
    for (ancestor, groups), coeff in open_trace_word(n, rim, WORDS[rim]).items():
        spin, p, q = ancestor[rim]
        if spin != n or any(label != IDENTITY
                            for i, label in enumerate(ancestor) if i != rim):
            raise ValueError("open trace changed its fixed rim label")
        insert(rows[(p, q)], (ancestor, groups), scale(coeff, factor))
    return rows


def finish_open_row(partial, b_row, law, labels, ancestor_expected):
    result = {}
    for (ancestor, group_key), coeff in eliminate_nonshared(
            partial, b_row, 2, law).items():
        g, n2, n3, *ys = group_key
        if ancestor != ancestor_expected or n2 != IDENTITY or n3 != IDENTITY:
            raise ValueError("ancestor selector changed or nonshared frame remains")
        if tuple(y[0] for y in ys) != labels or g[0] > sum(labels)+labels[2]:
            raise ValueError("unexpected fixed rim or shared degree")
        if coeff[1]:
            raise ValueError("nonreal open matrix-entry coefficient")
        insert(result, (*ys, g), coeff)
    return result


def flat_ancestor(ancestor, index, y):
    a, b, c = (index[label] for label in ancestor)
    return (a*y+b)*y+c


def export(labels, directory):
    directory.mkdir(parents=True, exist_ok=False)
    law = coefficients(CAP)
    ybasis, gbasis = basis(CAP), basis(4*CAP)
    pbasis = projected_basis(CAP)
    yi = {label: i for i, label in enumerate(ybasis)}
    gi = {label: i for i, label in enumerate(gbasis)}
    pi = {label: i for i, label in enumerate(pbasis)}
    y, g, projected = len(ybasis), len(gbasis), len(pbasis)
    if (y, g, projected) != (14, 285, 99):
        raise ValueError("unexpected cap-two basis dimensions")
    a_rows, b_rows, c_rows = (rim_rows(n, rim, law)
                              for rim, n in enumerate(labels))
    counts = {"H-open.csv": 0, "PH-open.csv": 0, "row-stats.csv": 0}
    expected_rows = 1
    for n in labels:
        expected_rows *= (n+1)**2
    max_row = [0, 0]

    with (directory/"H-open.csv").open("x", newline="") as h_file, \
         (directory/"PH-open.csv").open("x", newline="") as ph_file, \
         (directory/"row-stats.csv").open("x", newline="") as stat_file:
        h_writer = csv.writer(h_file, lineterminator="\n")
        ph_writer = csv.writer(ph_file, lineterminator="\n")
        stat_writer = csv.writer(stat_file, lineterminator="\n")
        h_writer.writerow(OPEN_HEADER)
        ph_writer.writerow(OPEN_HEADER)
        stat_writer.writerow(STATS_HEADER)
        for a_entry, c_entry in product(a_rows, c_rows):
            partial = eliminate_nonshared(a_rows[a_entry], c_rows[c_entry], 1, law)
            for b_entry in b_rows:
                ancestor = tuple((n, *entry) for n, entry in
                                 zip(labels, (a_entry, b_entry, c_entry)))
                anc_flat = flat_ancestor(ancestor, yi, y)
                h = finish_open_row(partial, b_rows[b_entry], law, labels, ancestor)
                ph = compact_projection(h)
                if any(key[:3] != labels for key in ph):
                    raise ValueError("projection changed fixed rim spin labels")
                h_flat = h_rows(h, yi, gi, y, g)
                ph_flat = ph_rows(ph, pi, gi, g)
                for writer, table in ((h_writer, h_flat), (ph_writer, ph_flat)):
                    if any(x[0] >= z[0] for x, z in zip(table, table[1:])):
                        raise ValueError("unordered flat keys within open ancestor row")
                    writer.writerows((anc_flat, *row) for row in table)
                counts["H-open.csv"] += len(h_flat)
                counts["PH-open.csv"] += len(ph_flat)
                counts["row-stats.csv"] += 1
                max_row[0] = max(max_row[0], len(h_flat))
                max_row[1] = max(max_row[1], len(ph_flat))
                stat_writer.writerow((*a_entry, *c_entry, *b_entry, anc_flat,
                                      len(partial), len(h_flat), len(ph_flat)))
                h_file.flush()
                ph_file.flush()
                stat_file.flush()

    if counts["row-stats.csv"] != expected_rows:
        raise ValueError("incomplete ancestor row coverage")
    if not counts["H-open.csv"] or not counts["PH-open.csv"]:
        raise ValueError("entire selected block unexpectedly vanished")
    manifest = {
        "basis": BASIS_NAME,
        "pairing": "bilinear",
        "cap": CAP,
        "shared_cap": 4*CAP,
        "y": y,
        "g": g,
        "projected": projected,
        "projected_labels": list(map(list, pbasis)),
        "rim_labels": list(labels),
        "ancestor_shape": [y, y, y],
        "ancestor_order": "a-entry,c-entry,b-entry,flat",
        "regime": "physical-grid20",
        "coefficients": list(map(str, law)),
        "rows": counts,
        "max_H_nonzeros_per_ancestor": max_row[0],
        "max_PH_nonzeros_per_ancestor": max_row[1],
        "sha256": {name: digest(directory/name) for name in counts},
    }
    with (directory/"manifest.json").open("x") as stream:
        json.dump(manifest, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("block", choices=BLOCKS)
    parser.add_argument("output")
    args = parser.parse_args()
    export(tuple(map(int, args.block)), Path(args.output))
