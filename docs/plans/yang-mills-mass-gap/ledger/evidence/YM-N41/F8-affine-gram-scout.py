#!/usr/bin/env python3
"""Bounded F8 cap-one invariant Gram scout with strict exact affine repair."""
import argparse
import csv
import hashlib
import io
import itertools
import json
import math
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

SEALS = {
    "pair_map": "cff95c89450bfd490e3c1eb9dfa584348685bf62591c897d9f7a2ad6389efc5a",
    "inverse": "e863f084614daed3d84e63e544a51399bc4bf8580626ac55c4d462748d5f863a",
    "mean": "c059f6d96f1bde44aae8c0ed7c12dbf4edc946c3d62c2854833fa84568f50489",
    "pairs": "175e214999a1320422979601390ce1821beba0e8f03229b3f2afb6f40ba13fd8",
}
FOURIER_SHA = "011f6d4ced470b6a2e2e210ea834aae438e50e158d0154d4298058d4f4f88e2b"
MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
TOTAL_FIELDS = ("n1", "n2", "n3", "r1", "r2", "r3", "ell", "R", "A")
TARGET_FIELDS = ("j1", "j2", "j3", "R1", "R2", "R3")
GAUSS_FIELDS = ("re_num", "re_den", "im_num", "im_den")
PAIRED_FIELDS = (*(f"l_{key}" for key in TOTAL_FIELDS),
                 *(f"r_{key}" for key in TOTAL_FIELDS))
INVERSE_FIELDS = (
    "n1", "p1", "q1", "n2", "p2", "q2", "n3", "p3", "q3",
    "tn1", "tn2", "tn3", "r1", "r2", "r3", "ell", "R", "A", "num", "den"
)
TESTS = (
    ("closed", F(3, 100), "U0"), ("open", F(1, 25), "U"),
    ("u", F(3, 50), "Z"), ("w0", F(1, 40), "U0"), ("w", F(11, 50), "U"),
    ("negative_w", F(1, 10), "U"), ("negative_u", F(1, 20), "Z"),
)
DELTA = F(2, 10**20)
EPS = 6*8*DELTA*5**5 + 5**6*((1+285*DELTA)**11-1)
LABELS = (0, 2, 4, 6)
DIMENSIONS = (15, 21, 8, 1)
MAX_ITER = 12
LP_TIME = 1.5
ROUND_GRIDS = (10**6, 10**9, 10**12, 10**15)
CUT_GRID = 10**8
TOL = 1e-9


def require(condition, message):
    if not condition:
        raise ValueError(message)


def file_sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def rational(numerator, denominator):
    value = F(int(numerator), int(denominator))
    require(str(value.numerator) == numerator and str(value.denominator) == denominator,
            "noncanonical rational source")
    return value


def real_gaussian(row):
    require(len(row) == 4 and rational(*row[2:]) == 0, "nonreal cap-one coefficient")
    return rational(*row[:2])


def csv_rows(path, header):
    with path.open(newline="", encoding="ascii") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == tuple(header), f"header: {path.name}")
        for row in reader:
            require(len(row) == len(header), "row width")
            yield row


def enumerate_centers():
    groups = {R: [] for R in LABELS}
    for n in itertools.product(range(2), repeat=3):
        for r in itertools.product(*(range(0, 2*j+1, 2) for j in n)):
            for ell in range(abs(r[0]-r[1]), r[0]+r[1]+1, 2):
                for R in range(abs(ell-r[2]), ell+r[2]+1, 2):
                    groups[R].append((*n, *r, ell, R, R//2))
    return {R: tuple(sorted(group)) for R, group in groups.items()}


CENTERS = enumerate_centers()
TARGETS = tuple((*n, *r)
                for n in itertools.product(range(3), repeat=3)
                for r in itertools.product(*(range(0, 2*j+1, 2) for j in n))
                if abs(r[0]-r[1]) <= r[2] <= r[0]+r[1])
TARGET_INDEX = {key: i for i, key in enumerate(TARGETS)}
CONSTANT = TARGET_INDEX[(0, 0, 0, 0, 0, 0)]
CONSTANT_CENTER = (0,)*9
PAIRS = tuple((left, right) for R in LABELS
              for left, right in itertools.product(CENTERS[R], repeat=2))
PAIR_INDEX = {pair: i for i, pair in enumerate(PAIRS)}
VARIABLES = tuple((R, i, j) for R in LABELS for i in range(len(CENTERS[R]))
                  for j in range(i, len(CENTERS[R])))
VAR_INDEX = {key: i for i, key in enumerate(VARIABLES)}


def add_scaled(dst, src, factor):
    if factor:
        for key, item in src.items():
            value = dst.get(key, F(0)) + factor*item
            if value:
                dst[key] = value
            else:
                dst.pop(key, None)


def linear_combination(terms):
    result = {}
    for factor, column in terms:
        add_scaled(result, column, factor)
    return result


def dot(row, vector):
    return sum((value*vector[j] for j, value in row.items()), F(0))


def load_pair_map(path):
    result = {pair: {} for pair in PAIRS}
    order = None
    count = 0
    for row in csv_rows(path, PAIRED_FIELDS+TARGET_FIELDS+("num", "den")):
        pair = (tuple(map(int, row[:9])), tuple(map(int, row[9:18])))
        target = tuple(map(int, row[18:24]))
        require(pair in PAIR_INDEX and target in TARGET_INDEX, "unknown F7 key")
        index = TARGET_INDEX[target]
        item = (PAIR_INDEX[pair], index)
        require(order is None or item > order, "F7 order")
        order = item
        value = rational(*row[24:])
        require(value != 0, "sparse map zero")
        result[pair][index] = value
        count += 1
    require(count == 1370 and sum(bool(x) for x in result.values()) == 609,
            "F7 map support")
    require(all(entries == result[pair[::-1]] for pair, entries in result.items()),
            "F7 product symmetry")
    return result


def gram_rows(pair_map):
    rows = [{} for _ in TARGETS]
    for col, (R, i, j) in enumerate(VARIABLES):
        left, right = CENTERS[R][i], CENTERS[R][j]
        sign = (-1)**(R//2)
        entries = [(sign, pair_map[left, right])]
        if i != j:
            entries.append((sign, pair_map[right, left]))
        for row, value in linear_combination(entries).items():
            rows[row][col] = value
    return rows


def strict_pd(matrix):
    n = len(matrix)
    work = [row[:] for row in matrix]
    require(all(len(row) == n for row in work), "matrix shape")
    require(all(work[i][j] == work[j][i] for i in range(n) for j in range(i)),
            "matrix symmetry")
    for k in range(n):
        pivot = work[k][k]
        if pivot <= 0:
            return False
        for i in range(k+1, n):
            factor = work[i][k]/pivot
            for j in range(i, n):
                value = work[i][j] - factor*work[k][j]
                work[i][j] = work[j][i] = value
    return True


def inverse_norm(matrix):
    n = len(matrix)
    aug = [row[:] + [F(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for k in range(n):
        pivot_pos = next((i for i in range(k, n) if aug[i][k]), None)
        require(pivot_pos is not None, "singular Haar Gram")
        aug[k], aug[pivot_pos] = aug[pivot_pos], aug[k]
        pivot = aug[k][k]
        aug[k] = [x/pivot for x in aug[k]]
        for i in range(n):
            if i != k and aug[i][k]:
                factor = aug[i][k]
                aug[i] = [x-factor*y for x, y in zip(aug[i], aug[k])]
    inverse = [row[n:] for row in aug]
    require(all(sum((matrix[i][k]*inverse[k][j] for k in range(n)), F(0)) == F(i == j)
                for i in range(n) for j in range(n)), "inverse multiplication")
    return max(sum(map(abs, row)) for row in inverse)


def haar_grams(path):
    inverse = {key: {} for group in CENTERS.values() for key in group}
    order = None
    count = 0
    for row in csv_rows(path, INVERSE_FIELDS):
        raw, total = tuple(map(int, row[:9])), tuple(map(int, row[9:18]))
        item = (raw, total)
        require(order is None or item > order, "inverse order")
        order = item
        require(all(raw[k] in (0, 1) and 0 <= raw[k+1] <= raw[k]
                    and 0 <= raw[k+2] <= raw[k] for k in (0, 3, 6)), "raw label")
        value = rational(*row[18:])
        require(value != 0, "inverse zero")
        if total in inverse:
            inverse[total][raw] = value
        count += 1
    require(count == 691 and all(inverse.values()), "inverse support")
    grams = {}
    for R, group in CENTERS.items():
        G = [[sum((x*inverse[right].get(key, F(0)) /
                   math.prod(key[j]+1 for j in (0, 3, 6))
                   for key, x in inverse[left].items()), F(0))
              for right in group] for left in group]
        require(strict_pd(G), "Haar center Gram not SPD")
        grams[R] = G
    return grams


def check_haar_trace(rows, grams):
    for col, (R, i, j) in enumerate(VARIABLES):
        expected = (R+1)*grams[R][i][j]*(1 if i == j else 2)
        require(rows[CONSTANT].get(col, F(0)) == expected, "Haar trace identity")


def load_moments(mean_path, pairs_path, pair_map):
    mean = {}
    source = csv_rows(mean_path, TOTAL_FIELDS+GAUSS_FIELDS)
    for key, row in zip(CENTERS[0], source, strict=True):
        require(tuple(map(int, row[:9])) == key, "reduced mean order")
        mean[key] = real_gaussian(row[9:])
    moments = {name: {} for name in MOMENTS}
    moments["M"] = {TARGET_INDEX[key[:6]]: value for key, value in mean.items() if value}
    expected = ((name, left, right) for name in MOMENTS[1:] for left, right in PAIRS)
    source = csv_rows(pairs_path, ("moment",)+PAIRED_FIELDS+GAUSS_FIELDS)
    for (name, left, right), row in zip(expected, source, strict=True):
        require(row[0] == name and tuple(map(int, row[1:10])) == left
                and tuple(map(int, row[10:19])) == right, "reduced pair order")
        add_scaled(moments[name], pair_map[left, right], real_gaussian(row[19:]))
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow((*TARGET_FIELDS, "moment", *GAUSS_FIELDS))
    for key in TARGETS:
        for name in MOMENTS:
            value = moments[name].get(TARGET_INDEX[key], F(0))
            writer.writerow((*key, name, value.numerator, value.denominator, 0, 1))
    require(hashlib.sha256(stream.getvalue().encode("ascii")).hexdigest() == FOURIER_SHA,
            "full known-target moments Fourier hash")
    return mean, moments


def signed_target(name, bound, moment, mean, moments, pair_map):
    w_test = name in ("w0", "w", "negative_w")
    shifted = dict(mean)
    shifted[CONSTANT_CENTER] += EPS if w_test else -EPS
    square = {}
    for left, x in shifted.items():
        for right, y in shifted.items():
            add_scaled(square, pair_map[left, right], x*y)
    if w_test:
        terms = [(-(1-bound), square), (1, moments[moment]), (1, moments["Z"]),
                 (-1, moments["V0" if moment == "U0" else "V"]), (-3*EPS, {CONSTANT: F(1)})]
    else:
        terms = [(1+bound, square), (-1, moments[moment]), (-EPS, {CONSTANT: F(1)})]
    result = linear_combination(terms)
    return [result.get(i, F(0)) for i in range(len(TARGETS))]


class AffineSystem:
    """Exact rational row reduction and fixed pivot repair."""
    def __init__(self, rows):
        self.rows = rows
        self.reduced = [dict(row) for row in rows]
        self.transform = [{i: F(1)} for i in range(len(rows))]
        order = list(range(len(rows)))
        self.pivots = []
        rank = 0
        for col in range(len(VARIABLES)):
            if rank == len(rows):
                break
            pivot_row = next((i for i in range(rank, len(rows)) if self.reduced[i].get(col)), None)
            if pivot_row is None:
                continue
            self.reduced[rank], self.reduced[pivot_row] = self.reduced[pivot_row], self.reduced[rank]
            self.transform[rank], self.transform[pivot_row] = self.transform[pivot_row], self.transform[rank]
            order[rank], order[pivot_row] = order[pivot_row], order[rank]
            pivot = self.reduced[rank][col]
            self.reduced[rank] = {k: v/pivot for k, v in self.reduced[rank].items()}
            self.transform[rank] = {k: v/pivot for k, v in self.transform[rank].items()}
            for i in range(len(rows)):
                if i != rank:
                    factor = self.reduced[i].get(col, F(0))
                    if factor:
                        add_scaled(self.reduced[i], self.reduced[rank], -factor)
                        add_scaled(self.transform[i], self.transform[rank], -factor)
            self.pivots.append(col)
            rank += 1
        self.rank = rank
        self.independent_rows = order[:rank]
        self.free = [i for i in range(len(VARIABLES)) if i not in self.pivots]
        require(all(not row for row in self.reduced[rank:]), "RREF nonzero residual")
        for r, transform in enumerate(self.transform):
            require(linear_combination((factor, rows[i]) for i, factor in transform.items())
                    == self.reduced[r], "RREF row transform")
        require(all(self.reduced[r][self.pivots[r]] == 1 and
                    all(not self.reduced[s].get(self.pivots[r], 0)
                        for s in range(rank) if s != r) for r in range(rank)),
                "RREF pivot identity")

    def target(self, p):
        transformed = [dot(row, p) for row in self.transform]
        require(not any(transformed[self.rank:]), "exact affine image mismatch")
        return transformed

    def image(self, q):
        return [dot(row, q) for row in self.rows]

    def repair(self, q, p, transformed):
        corrected = list(q)
        for r, pivot in enumerate(self.pivots):
            corrected[pivot] = transformed[r] - sum(
                (value*corrected[j] for j, value in self.reduced[r].items() if j != pivot), F(0))
        require(self.image(corrected) == p, "all-row exact repair")
        return corrected


def blocks(q):
    matrices = {R: [[F(0) for _ in group] for _ in group] for R, group in CENTERS.items()}
    for value, (R, i, j) in zip(q, VARIABLES, strict=True):
        matrices[R][i][j] = matrices[R][j][i] = value
    return matrices


def serialize(q):
    matrices = blocks(q)
    return [{"R": R, "upper": [[i, j, str(matrices[R][i][j].numerator),
                                str(matrices[R][i][j].denominator)]
                               for i in range(len(CENTERS[R]))
                               for j in range(i, len(CENTERS[R]))]} for R in LABELS]


def all_pd(q):
    return all(strict_pd(matrix) for matrix in blocks(q).values())


def exact_controls(system, pair_map):
    identity = [F(i == j) for _, i, j in VARIABLES]
    p = system.image(identity)
    require(all_pd(identity) and system.free, "known identity Gram/free coordinates")
    index = system.free[0]
    high = max([F(1)] + [abs(row.get(index, F(0))) for row in system.reduced])
    perturbed = list(identity)
    perturbed[index] += F(1, 100*max(DIMENSIONS))/high
    repaired = system.repair(perturbed, p, system.target(p))
    require(repaired != identity and all_pd(repaired), "strict synthetic affine repair")
    odd = (CENTERS[2][0], CENTERS[2][0])
    wrong = pair_map[odd]
    require(wrong.get(CONSTANT, 0) < 0 and
            system.rows[CONSTANT][VAR_INDEX[(2, 0, 0)]] == -wrong[CONSTANT],
            "odd-center identity mutation")
    odd_left = (1, 1, 0, 2, 2, 0, 2, 2, 1)
    odd_right = (0, 0, 1, 0, 0, 2, 0, 2, 1)
    i, j = sorted((CENTERS[2].index(odd_left), CENTERS[2].index(odd_right)))
    require(system.rows[TARGET_INDEX[(1, 1, 1, 2, 2, 2)]].get(VAR_INDEX[(2, i, j)], 0),
            "orientation-odd symmetric column")
    return p, repaired


def cut_row(R, vector):
    row = np.zeros(len(VARIABLES)+1, dtype=float)
    nonzero = [(i, v) for i, v in enumerate(vector) if v]
    for i, x in nonzero:
        for j, y in nonzero:
            if i <= j:
                row[VAR_INDEX[(R, i, j)]] = -float(x*y*(1 if i == j else 2))
    row[-1] = float(sum(x*x for x in vector))
    return row


def initial_cuts():
    cuts = []
    known = set()
    def insert(R, vector):
        known.add((R, tuple(vector)))
        cuts.append(cut_row(R, vector))
    for R, group in CENTERS.items():
        n = len(group)
        for i in range(n):
            v = [0]*n
            v[i] = 1
            insert(R, v)
            for j in range(i+1, n):
                for sign in (-1, 1):
                    v = [0]*n
                    v[i], v[j] = 1, sign
                    insert(R, v)
    return cuts, known


def scaled_equalities(system, p, scales):
    lhs = []
    rhs = []
    for i in system.independent_rows:
        sparse = {j: value*scales[VARIABLES[j][0]] for j, value in system.rows[i].items()}
        row_scale = max([abs(p[i])] + [abs(value) for value in sparse.values()])
        require(row_scale > 0, "independent equality zero")
        row = np.zeros(len(VARIABLES)+1, dtype=float)
        for j, value in sparse.items():
            row[j] = float(value/row_scale)
        lhs.append(row)
        rhs.append(float(p[i]/row_scale))
    return np.asarray(lhs), np.asarray(rhs)


def numeric_blocks(x):
    result = {R: np.zeros((len(group), len(group))) for R, group in CENTERS.items()}
    for value, (R, i, j) in zip(x, VARIABLES, strict=True):
        result[R][i, j] = result[R][j, i] = value
    return result


def exact_candidate(system, p, target, x, scales):
    for grid in ROUND_GRIDS:
        q = [F(0)]*len(VARIABLES)
        for j in system.free:
            q[j] = F(round(float(x[j])*grid), grid)*scales[VARIABLES[j][0]]
        candidate = system.repair(q, p, target)
        if all_pd(candidate):
            return candidate, grid
    return None, None


def search(system, name, bound, p, inverse_norms):
    target = system.target(p)
    record = {"target": name, "bound": str(bound), "decision": "UNRESOLVED",
              "blocks": None, "rank": system.rank, "iterations": 0, "history": []}
    if p[CONSTANT] <= 0:
        record["reason"] = "nonpositive integral; no strict certificate searched"
        return record
    scales = {R: p[CONSTANT]*inverse_norms[R]/(R+1) for R in LABELS}
    lhs, rhs = scaled_equalities(system, p, scales)
    cuts, known = initial_cuts()
    objective = np.zeros(len(VARIABLES)+1)
    objective[-1] = -1
    for iteration in range(1, MAX_ITER+1):
        record["iterations"] = iteration
        result = linprog(objective, A_ub=np.asarray(cuts), b_ub=np.zeros(len(cuts)),
                         A_eq=lhs, b_eq=rhs, bounds=(-1, 1), method="highs",
                         options={"time_limit": LP_TIME})
        diagnostic = {"iteration": iteration, "cuts": len(cuts), "status": int(result.status)}
        record["history"].append(diagnostic)
        if not result.success or result.x is None or not np.all(np.isfinite(result.x)):
            record["reason"] = "LP did not return finite optimum"
            return record
        x, margin = result.x[:-1], float(result.x[-1])
        diagnostic["margin"] = margin
        eigenpairs = {R: np.linalg.eigh(matrix) for R, matrix in numeric_blocks(x).items()}
        diagnostic["min_eigenvalues"] = [float(eigenpairs[R][0][0]) for R in LABELS]
        if margin > TOL:
            candidate, grid = exact_candidate(system, p, target, x, scales)
            if candidate is not None:
                require(not name.startswith("negative_"), "negative control exactly certified")
                record.update(decision="CERTIFIED", blocks=serialize(candidate),
                              free_grid=grid, reason="exact equality and strict rational LDL")
                return record
        extra = 0
        for R, (eigenvalues, eigenvectors) in eigenpairs.items():
            eligible = [i for i, value in enumerate(eigenvalues) if value < margin-TOL][:4]
            for i in eligible:
                v = [F(round(float(z)*CUT_GRID), CUT_GRID) for z in eigenvectors[:, i]]
                key = (R, tuple(v))
                if any(v) and key not in known:
                    known.add(key)
                    cuts.append(cut_row(R, v))
                    extra += 1
        if not extra:
            record["reason"] = "no further eligible cut or exact repaired strict candidate"
            return record
    record["reason"] = "fixed LP iteration cap"
    return record


def run(args):
    require(tuple(map(len, CENTERS.values())) == DIMENSIONS and len(PAIRS) == 731
            and len(TARGETS) == 99 and len(VARIABLES) == 388, "representation dimensions")
    for label, expected in SEALS.items():
        require(file_sha(getattr(args, label)) == expected, f"{label} sealed hash mismatch")
    pair_map = load_pair_map(args.pair_map)
    rows = gram_rows(pair_map)
    grams = haar_grams(args.inverse)
    check_haar_trace(rows, grams)
    inverse_norms = {R: inverse_norm(matrix) for R, matrix in grams.items()}
    system = AffineSystem(rows)
    synthetic_target, synthetic_repair = exact_controls(system, pair_map)
    mean, moments = load_moments(args.mean, args.pairs, pair_map)
    all_targets = [(name, bound, signed_target(name, bound, moment, mean, moments, pair_map))
                   for name, bound, moment in TESTS]
    for _, _, p in all_targets:
        system.target(p)
    print(f"PASS exact rank {system.rank}, Haar trace, synthetic repair and Fourier hash", flush=True)
    report = {"inputs": SEALS, "fourier_sha256": FOURIER_SHA,
              "rank": system.rank, "independent_rows": system.independent_rows,
              "pivot_columns": system.pivots, "synthetic_exact_controls": True,
              "synthetic": None, "tests": []}
    with (args.output_dir/"progress.jsonl").open("x", encoding="ascii") as progress:
        for name, bound, p in [("identity", F(0), synthetic_target), *all_targets]:
            started = time.monotonic()
            record = search(system, name, bound, p, inverse_norms)
            if name == "identity":
                # The separately verified repaired identity is a guaranteed exact
                # positive control, even if the heuristic LP fails to find one.
                record["heuristic_decision"] = record["decision"]
                if record["decision"] != "CERTIFIED":
                    record.update(decision="CERTIFIED", blocks=serialize(synthetic_repair),
                                  reason="exact perturbed identity repair; heuristic unresolved")
                report["synthetic"] = record
            else:
                report["tests"].append(record)
            record["elapsed_seconds"] = time.monotonic()-started
            progress.write(json.dumps(record, sort_keys=True, allow_nan=False)+"\n")
            progress.flush()
            print(f"{name}: {record['decision']} ({record['iterations']} LPs)", flush=True)
    return report


def main():
    parser = argparse.ArgumentParser(__doc__)
    for label in SEALS:
        parser.add_argument("--"+label.replace("_", "-"), dest=label, type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(exist_ok=False)
    report = run(args)
    with (args.output_dir/"candidates.json").open("x", encoding="ascii") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
