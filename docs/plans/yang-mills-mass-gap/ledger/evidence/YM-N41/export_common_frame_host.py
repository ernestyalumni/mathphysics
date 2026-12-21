"""Exact sparse host bundle for the N41 modular axis-moment consumer.

The exporter uses the validated irreducible spin recoupling and compact
common-singlet projection. It only writes exact coefficients; the GPU
consumer and independent moment comparison are separate.
"""
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path
import csv
import json
import sys

from common_frame_recoupled import (
    open_corner, compact_projection, basis, integral_pair, color_inverse,
    singlet_vector,
)
from common_frame_cap1 import Q, P, Q0
from common_frame_three_rim_cap1 import RV
from common_frame_three_rim_physical import series_bounds, GRID, DELTA
from su2_rational_recoupling import channels


BASIS_NAME = "N41-E0-averaged-sym-forward"
H_HEADER = ("flat", "re_num", "re_den", "im_num", "im_den")
MAP_HEADER = ("row", "col", "re_num", "re_den", "im_num", "im_den")


def coefficients(cap):
    d_lo, d_hi = series_bounds(0)
    values = [F(1)]
    for n in range(1, 8*cap+1):
        lo, hi = series_bounds(n)
        lower, upper = lo/d_hi, hi/d_lo
        scaled = lower*GRID
        rounded = F(scaled.numerator//scaled.denominator, GRID)
        if not (0 <= rounded <= lower <= upper <= rounded+DELTA):
            raise ValueError("central coefficient grid bound failure")
        if not upper-lower < F(1, GRID):
            raise ValueError("central coefficient width failure")
        values.append(rounded)
    return tuple(values)


def rational_fields(value):
    re, im = value
    return re.numerator, re.denominator, im.numerator, im.denominator


def write_csv(path, header, rows):
    count = 0
    with path.open("x", newline="") as fp:
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            writer.writerow(row)
            count += 1
    return count


def projected_basis(cap):
    result = []
    for n1, n2, n3 in product(range(cap+1), repeat=3):
        for r1, r2, r3 in product(range(0, 2*n1+1, 2),
                                   range(0, 2*n2+1, 2),
                                   range(0, 2*n3+1, 2)):
            if r3 in channels(r1, r2):
                result.append((n1, n2, n3, r1, r2, r3))
    return tuple(result)


@cache
def local_color_gram(c1, c2, spatial):
    _, r1, a1 = c1
    _, r2, a2 = c2
    if r1 != r2 or a1+a2 != r1:
        return F(0)
    return sum(w1*w2*integral_pair(x, y, spatial)
               for x, w1 in color_inverse(c1)
               for y, w2 in color_inverse(c2))


def projected_gram(a, b, spatial):
    n1, n2, n3, r1, r2, r3 = a
    m1, m2, m3, s1, s2, s3 = b
    if (r1, r2, r3) != (s1, s2, s3):
        return F(0)
    _, dual = singlet_vector(r1, r2, r3)
    dual_map = dict(dual)
    result = F(0)
    for (a1, a2, a3), wa in dual:
        b1, b2, b3 = r1-a1, r2-a2, r3-a3
        wb = dual_map.get((b1, b2, b3), F(0))
        if wb:
            result += (wa*wb
                       * local_color_gram((n1, r1, a1), (m1, r1, b1), spatial)
                       * local_color_gram((n2, r2, a2), (m2, r2, b2), spatial)
                       * local_color_gram((n3, r3, a3), (m3, r3, b3), spatial))
    return result


def gram_rows(labels, coefficients):
    by_weight = {}
    for j, label in enumerate(labels):
        by_weight.setdefault(label[1]-label[2], []).append((j, label))
    for i, a in enumerate(labels):
        for j, b in by_weight.get(a[2]-a[1], ()):
            value = integral_pair(a, b, coefficients)
            if value:
                yield (i, j, *rational_fields((value, F(0))))


def compact_gram_rows(labels, spatial):
    by_colors = {}
    for j, label in enumerate(labels):
        by_colors.setdefault(label[3:], []).append((j, label))
    for i, a in enumerate(labels):
        for j, b in by_colors[a[3:]]:
            value = projected_gram(a, b, spatial)
            if value:
                yield (i, j, *rational_fields((value, F(0))))


def mean_rows(labels, coefficients):
    for i, (n, j, k) in enumerate(labels):
        if j == k and coefficients[n]:
            yield (i, 0, *rational_fields((coefficients[n], F(0))))


def export(directory, cap):
    if cap not in (1, 2):
        raise ValueError("exporter currently limited to cap-one/two prototypes")
    directory.mkdir(parents=True, exist_ok=False)
    law = coefficients(cap)
    qs = Q, P, RV
    h = open_corner(qs, cap, law)
    ph = compact_projection(h)
    ybasis, gbasis = basis(cap), basis(4*cap)
    pbasis = projected_basis(cap)
    yi = {label: i for i, label in enumerate(ybasis)}
    gi = {label: i for i, label in enumerate(gbasis)}
    pi = {label: i for i, label in enumerate(pbasis)}
    y, g, projected = len(ybasis), len(gbasis), len(pbasis)
    h_sparse = []
    for (a, b, c, d), coeff in h.items():
        if coeff != Q0:
            index = ((yi[a]*y+yi[b])*y+yi[c])*g+gi[d]
            h_sparse.append((index, *rational_fields(coeff)))
    ph_sparse = []
    for key, coeff in ph.items():
        if coeff != Q0:
            index = pi[key[:6]]*g+gi[key[6]]
            ph_sparse.append((index, *rational_fields(coeff)))
    h_sparse.sort()
    ph_sparse.sort()
    counts = {
        "H.csv": write_csv(directory/"H.csv", H_HEADER, h_sparse),
        "PH.csv": write_csv(directory/"PH.csv", H_HEADER, ph_sparse),
        "Wy.csv": write_csv(directory/"Wy.csv", MAP_HEADER,
                            gram_rows(ybasis, law)),
        "G.csv": write_csv(directory/"G.csv", MAP_HEADER,
                           gram_rows(gbasis, law)),
        "W0.csv": write_csv(directory/"W0.csv", MAP_HEADER,
                            compact_gram_rows(pbasis, law)),
        "my.csv": write_csv(directory/"my.csv", MAP_HEADER,
                            mean_rows(ybasis, law)),
        "mg.csv": write_csv(directory/"mg.csv", MAP_HEADER,
                            mean_rows(gbasis, law)),
    }
    hashes = {name: sha256((directory/name).read_bytes()).hexdigest()
              for name in counts}
    manifest = {
        "basis": BASIS_NAME,
        "pairing": "bilinear",
        "cap": cap,
        "shared_cap": 4*cap,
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
        "sha256": hashes,
    }
    with (directory/"manifest.json").open("x") as fp:
        json.dump(manifest, fp, indent=2, sort_keys=True)
        fp.write("\n")
    if cap == 1 and (y, g, projected) != (5, 55, 15):
        raise ValueError("unexpected cap-one basis dimensions")
    print(f"K={cap}, y={y}, g={g}, projected={projected}, counts={counts}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: export_common_frame_host.py CAP NEW_OUTPUT_DIRECTORY")
    export(Path(sys.argv[2]), int(sys.argv[1]))
