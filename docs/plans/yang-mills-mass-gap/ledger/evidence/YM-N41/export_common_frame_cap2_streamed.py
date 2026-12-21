"""Capacity-first exact cap-two host export by independent rim-label blocks.

No dense full-corner moment or Gram is formed. Each (a,b,c) label block
has disjoint output spin labels, so exact sparse chunks can be merged
by flat index without adding overlapping data. Local Gram maps are
the same exact E2a ABI maps.
"""
from contextlib import ExitStack
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
import csv
import heapq
import json
import sys

from common_frame_recoupled import (
    basis, IDENTITY, EMPTY6, trace_word, eliminate_product,
    compact_projection, multiply_labels, integral_pair, insert, scale,
)
from common_frame_cap1 import Q, P, Q0, Q1
from common_frame_three_rim_cap1 import RV
from su2_rational_recoupling import product_terms
from export_common_frame_host import (
    BASIS_NAME, H_HEADER, MAP_HEADER, coefficients, rational_fields,
    write_csv, projected_basis, gram_rows, compact_gram_rows, mean_rows,
)


CAP = 2


def rim_label_factor(q, n, word, temporal):
    if n == 0:
        return {EMPTY6: Q1}
    prefactor = (n+1)*temporal[n]**2
    return {key: scale(coeff, prefactor)
            for key, coeff in trace_word(q, n, word).items()
            if prefactor}


def finish_block(partial, rim13, temporal, labels):
    full = eliminate_product(partial, rim13, 2, temporal)
    out = {}
    for key, coeff in full.items():
        g, n2, n3, *ys = key
        if n2 != IDENTITY or n3 != IDENTITY:
            raise ValueError("nonshared frame left open")
        if tuple(y[0] for y in ys) != labels or g[0] > sum(labels)+labels[2]:
            raise ValueError("unexpected rim label block or shared degree")
        insert(out, (*ys, g), coeff)
    return out


def clear_product_caches():
    # Embedding and dual basis data are reused, but large matrix-entry
    # pair caches can be discarded between independent label blocks.
    multiply_labels.cache_clear()
    integral_pair.cache_clear()
    product_terms.cache_clear()


def h_rows(h, yi, gi, y, g):
    result = []
    for (a, b, c, d), coeff in h.items():
        if coeff != Q0:
            index = ((yi[a]*y+yi[b])*y+yi[c])*g+gi[d]
            result.append((index, *rational_fields(coeff)))
    result.sort()
    return result


def ph_rows(ph, pi, gi, g):
    result = []
    for key, coeff in ph.items():
        if coeff != Q0:
            index = pi[key[:6]]*g+gi[key[6]]
            result.append((index, *rational_fields(coeff)))
    result.sort()
    return result


def merge_chunks(paths, target):
    """Merge disjoint sorted sparse chunks, verifying strict flat order."""
    with ExitStack() as stack:
        readers = []
        for path in paths:
            fp = stack.enter_context(path.open(newline=""))
            reader = csv.reader(fp)
            if tuple(next(reader)) != H_HEADER:
                raise ValueError("unexpected chunk header")
            readers.append(reader)
        merged = heapq.merge(*readers, key=lambda row: int(row[0]))
        previous = -1

        def checked():
            nonlocal previous
            for row in merged:
                index = int(row[0])
                if index <= previous:
                    raise ValueError("overlapping or unordered rim-label blocks")
                previous = index
                yield row

        return write_csv(target, H_HEADER, checked())


def export(directory):
    directory.mkdir(parents=True, exist_ok=False)
    chunks = directory/"chunks"
    chunks.mkdir()
    law = coefficients(CAP)
    qs = Q, P, RV
    ybasis, gbasis = basis(CAP), basis(4*CAP)
    pbasis = projected_basis(CAP)
    yi = {label: i for i, label in enumerate(ybasis)}
    gi = {label: i for i, label in enumerate(gbasis)}
    pi = {label: i for i, label in enumerate(pbasis)}
    y, g, projected = len(ybasis), len(gbasis), len(pbasis)
    if (y, g, projected) != (14, 285, 99):
        raise ValueError("unexpected cap-two basis dimensions")

    rim12_word = ((3, True), (0, True), (1, True))
    rim13_word = ((4, True), (0, True), (2, True))
    rim23_word = ((1, False), (0, False), (5, True),
                  (0, True), (2, True))
    rim12 = [rim_label_factor(qs[0], n, rim12_word, law)
             for n in range(CAP+1)]
    rim13 = [rim_label_factor(qs[1], n, rim13_word, law)
             for n in range(CAP+1)]
    rim23 = [rim_label_factor(qs[2], n, rim23_word, law)
             for n in range(CAP+1)]
    h_chunks, ph_chunks = [], []
    totals = [0, 0]
    with (directory/"block-stats.csv").open("x", newline="") as stats:
        writer = csv.writer(stats, lineterminator="\n")
        writer.writerow(("a", "b", "c", "partial_nonzeros", "H_nonzeros",
                         "PH_nonzeros"))
        # One n2-integrated partial is reused for each possible b.
        for a, c in product(range(CAP+1), repeat=2):
            partial = eliminate_product(rim12[a], rim23[c], 1, law)
            for b in range(CAP+1):
                labels = a, b, c
                h = finish_block(partial, rim13[b], law, labels)
                ph = compact_projection(h)
                if any(key[:3] != labels for key in ph):
                    raise ValueError("projected block changed rim labels")
                h_path = chunks/f"H-{a}{b}{c}.csv"
                ph_path = chunks/f"PH-{a}{b}{c}.csv"
                h_count = write_csv(h_path, H_HEADER, h_rows(h, yi, gi, y, g))
                ph_count = write_csv(ph_path, H_HEADER, ph_rows(ph, pi, gi, g))
                h_chunks.append(h_path)
                ph_chunks.append(ph_path)
                totals[0] += h_count
                totals[1] += ph_count
                writer.writerow((a, b, c, len(partial), h_count, ph_count))
                stats.flush()
                del h, ph
                clear_product_caches()
            del partial
    counts = {
        "H.csv": merge_chunks(h_chunks, directory/"H.csv"),
        "PH.csv": merge_chunks(ph_chunks, directory/"PH.csv"),
    }
    if (counts["H.csv"], counts["PH.csv"]) != tuple(totals):
        raise ValueError("merged sparse counts differ from chunk stats")
    if not 0 < totals[0] <= y**3*g or not 0 < totals[1] <= projected*g:
        raise ValueError("sparse dimensions inconsistent")
    for name, labels in (("Wy.csv", ybasis), ("G.csv", gbasis)):
        counts[name] = write_csv(directory/name, MAP_HEADER,
                                 gram_rows(labels, law))
        clear_product_caches()
    counts["W0.csv"] = write_csv(directory/"W0.csv", MAP_HEADER,
                                 compact_gram_rows(pbasis, law))
    clear_product_caches()
    counts["my.csv"] = write_csv(directory/"my.csv", MAP_HEADER,
                                 mean_rows(ybasis, law))
    counts["mg.csv"] = write_csv(directory/"mg.csv", MAP_HEADER,
                                 mean_rows(gbasis, law))
    manifest = {
        "basis": BASIS_NAME,
        "pairing": "bilinear",
        "cap": CAP,
        "shared_cap": 4*CAP,
        "y": y,
        "g": g,
        "projected": projected,
        "projected_labels": list(map(list, pbasis)),
        "fixture": "rational",
        "subset": "12-13-23",
        "regime": "physical-grid20",
        "input_key": [[str(value) for value in q] for q in qs],
        "coefficients": list(map(str, law)),
        "nonzero_rows": counts,
        "sha256": {name: sha256((directory/name).read_bytes()).hexdigest()
                   for name in counts},
    }
    with (directory/"manifest.json").open("x") as fp:
        json.dump(manifest, fp, indent=2, sort_keys=True)
        fp.write("\n")
    print(f"sealed cap2 y={y}, g={g}, projected={projected}, counts={counts}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: export_common_frame_cap2_streamed.py NEW_OUTPUT_DIRECTORY")
    export(Path(sys.argv[1]))
