#!/usr/bin/env python3
"""Exploratory six-feature NA1r matrix replay, using the pre-data contract.

Standard library only. The independent reader must use separately written
parsing and arithmetic/spectral code.
"""
import argparse
import hashlib
import importlib.util
import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

SEALED_SHA256 = "02048a9ead49ee0228db8e9f9a28c654bc9de45c17084c77157ede39b869ac8d"
COMPONENTS = ("center", "broad", "half_wave_0", "half_wave_1", "half_wave_2", "half_wave_3")
ENERGIES = ("L", "U", "G", "D")
MATRIX_NAMES = (*ENERGIES, "Gamma")
PENCIL_NAMES = (*ENERGIES, "M_delta")
STAT_NAMES = ("variance", *ENERGIES, *(name + "_ratio" for name in ENERGIES))
BLOCKS = 25
RANK_TOL = 1e-10
AGREEMENT = 1e-9
WHITE_TOL = 1e-6


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            sha.update(chunk)
    return sha.hexdigest()


def close(a, b):
    if a is None or b is None:
        return a is b
    return (math.isfinite(a) and math.isfinite(b)
            and abs(a - b) <= AGREEMENT * max(1, abs(a), abs(b)))


def check_close(a, b, where):
    require(close(a, b), f"{where}: {a!r} differs from {b!r}")


def symmetric(values, dimension):
    """Mirror a packed upper triangle, including diagonal."""
    result = [[0] * dimension for _ in range(dimension)]
    entries = iter(values)
    for i in range(dimension):
        for j in range(i, dimension):
            result[i][j] = result[j][i] = next(entries)
    require(next(entries, None) is None, "extra upper-triangle entries")
    return result


def identity(n):
    return [[float(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return [list(row) for row in zip(*a)]


def multiply(a, b):
    bt = transpose(b)
    return [[math.fsum(x * y for x, y in zip(row, col)) for col in bt] for row in a]


def congruence(a, columns):
    """Compute columns^T A columns, mirroring numerical off-diagonals."""
    intermediate = multiply(a, columns)
    result = multiply(transpose(columns), intermediate)
    return symmetric(((result[i][j] + result[j][i]) / 2
                      for i in range(len(result)) for j in range(i, len(result))), len(result))


def quadratic(a, direction):
    return math.fsum(direction[i] * a[i][j] * direction[j]
                     for i in range(len(direction)) for j in range(len(direction)))


def eigen_symmetric(matrix):
    """Max-pivot Jacobi rotations. Return ascending eigenvalues and eigenvectors as columns."""
    n = len(matrix)
    a = [list(map(float, row)) for row in matrix]
    vectors = identity(n)
    scale = max((abs(x) for row in a for x in row), default=0.0)
    if n < 2 or scale == 0.0:
        return [a[i][i] for i in range(n)], vectors
    for _ in range(100 * n * n):
        p, q = max(((i, j) for i in range(n) for j in range(i + 1, n)),
                   key=lambda ij: abs(a[ij[0]][ij[1]]))
        apq = a[p][q]
        if abs(apq) <= 1e-14 * scale:
            break
        tau = (a[q][q] - a[p][p]) / (2 * apq)
        t = math.copysign(1 / (abs(tau) + math.hypot(1, tau)), tau)
        c = 1 / math.hypot(1, t)
        s = t * c
        a[p][p] -= t * apq
        a[q][q] += t * apq
        a[p][q] = a[q][p] = 0.0
        for k in range(n):
            if k != p and k != q:
                akp, akq = a[k][p], a[k][q]
                a[k][p] = a[p][k] = c * akp - s * akq
                a[k][q] = a[q][k] = s * akp + c * akq
            vkp, vkq = vectors[k][p], vectors[k][q]
            vectors[k][p] = c * vkp - s * vkq
            vectors[k][q] = s * vkp + c * vkq
    else:
        raise ValueError("Jacobi eigensolver did not converge")
    order = sorted(range(n), key=lambda i: a[i][i])
    return [a[i][i] for i in order], [[row[i] for i in order] for row in vectors]


def covariance(observations):
    n, d = len(observations), len(observations[0])
    require(n >= 2, "need two observed configurations")
    means = [math.fsum(row[k] for row in observations) / n for k in range(d)]
    centered = [[x - m for x, m in zip(row, means)] for row in observations]
    gram = symmetric((math.fsum(row[i] * row[j] for row in centered) / (n - 1)
                      for i in range(d) for j in range(i, d)), d)
    return means, gram


def cube_packed(o, forks, w):
    """Packed lower, symmetric upper, signed gap and old-redraw terms."""
    f1, f2, g1, g2 = forks
    difference = lambda a, b: [x - y for x, y in zip(a, b)]
    a, b, c = difference(f1, f2), difference(o, g1), difference(o, g2)
    d, e = difference(o, f1), difference(o, f2)
    entries = [(i, j) for i in range(len(o)) for j in range(i, len(o))]
    lower = [w * a[i] * a[j] / 2 for i, j in entries]
    upper = [w * (b[i] * c[j] + c[i] * b[j]) / 2 for i, j in entries]
    old = [w * (d[i] * d[j] + e[i] * e[j]) / 4 for i, j in entries]
    return lower, upper, [u - l for l, u in zip(lower, upper)], old


def scalar_terms(o, f1, f2, g1, g2, w):
    lower = w * (f1 - f2)**2 / 2
    upper = w * (o - g1) * (o - g2)
    return lower, upper, upper - lower, w * ((o - f1)**2 + (o - f2)**2) / 4


def direction_specs(dimension):
    """Name, explicit coefficients, first index, optional second index, and sign."""
    for i in range(dimension):
        yield f"e{i}", [float(k == i) for k in range(dimension)], i, None, 0
    scale = 1 / math.sqrt(2)
    for i in range(dimension):
        for j in range(i + 1, dimension):
            for sign, token in [(1, "+"), (-1, "-")]:
                coefficients = [0.0] * dimension
                coefficients[i], coefficients[j] = scale, sign * scale
                yield f"e{i}{token}e{j}", coefficients, i, j, sign


def project(vector, specs):
    """Direct projection for the fixed coordinate and mixed directions."""
    scale = 1 / math.sqrt(2)
    return [vector[i] if j is None else scale * (vector[i] + sign * vector[j])
            for _, _, i, j, sign in specs]


def direction_ranges(w, specs):
    bounds = [[0.0, 0.0] for _ in specs]
    for x in itertools.product(range(w), repeat=4):
        phase = [math.pi * (c + 0.5) / w for c in x]
        broad = math.prod(math.sin(t)**2 for t in phase)
        center = float(all(c in (w // 2 - 1, w // 2) for c in x))
        weights = [center, broad, *(broad * math.cos(t) for t in phase)]
        projected = project(weights, specs)
        positive_directions = sum(c + 1 < w for c in x)
        twice_plaquettes = positive_directions * (positive_directions - 1)
        for bound, a in zip(bounds, projected):
            bound[0] += twice_plaquettes * min(a, 0.0)
            bound[1] += twice_plaquettes * max(a, 0.0)
    return bounds


def load_producer():
    source = Path(__file__).resolve().parent.parent / "YM-NA1rp" / "reduce.py"
    spec = importlib.util.spec_from_file_location("na1rp_producer", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read(path, specs):
    require(digest(path) == SEALED_SHA256, "raw seal mismatch")
    producer = load_producer()
    meta, steps, observations, scalar_energies = producer.read(path)
    count, cubes = int(meta["configs"]), int(meta["cubes"])
    require(count == 1775 and cubes == 64 and steps == [5] and int(meta["tests"]) == 6,
            "unexpected registered confirmation sample")
    require(meta["group"] == "su2" and meta["beta"] == "2.3235"
            and meta["n"] == "2" and meta["window"] == "8" and meta["side"] == "24"
            and meta["inner"] == "80" and meta["seed"] == "7311001300"
            and meta["inner_seed"] == "7311001301", "unexpected confirmation parameters")

    records = []
    with path.open() as stream:
        for _ in range(7):
            next(stream)
        for i in range(count):
            o = [float(v) for v in next(stream).split()[8:]]
            require(o == observations[i], "observed configuration changed")
            op = project(o, specs)
            d = len(o)
            packed_size = d * (d + 1) // 2
            packed = [[0.0] * packed_size for _ in ENERGIES]
            direct = [[0.0] * len(ENERGIES) for _ in specs]
            for _ in range(cubes):
                rows = [next(stream).split() for _ in range(4)]
                w = float(rows[0][8])
                forks = [[float(v) for v in row[11:]] for row in rows]
                for values, sums in zip(cube_packed(o, forks, w), packed):
                    for k, value in enumerate(values):
                        sums[k] += value
                projected_forks = [project(f, specs) for f in forks]
                for direction, (x, f1, f2, g1, g2) in enumerate(zip(op, *projected_forks)):
                    for h, value in enumerate(scalar_terms(x, f1, f2, g1, g2, w)):
                        direct[direction][h] += value
            packed = [[v / cubes for v in entries] for entries in packed]
            direct = [[v / cubes for v in entries] for entries in direct]
            # Confirm the source-reader axis behavior before accumulating matrices.
            for k in range(d):
                for h, scalar_index in enumerate((0, 1, 2, 3)):
                    check_close(direct[k][h], scalar_energies[i][k][scalar_index], "axis contribution")
            records.append((o, op, packed, direct))
        require(next(stream) == "# END\n" and not stream.read(), "bad end marker in second read")
    require(digest(path) == SEALED_SHA256, "input changed during replay")
    legacy = [producer.reduce_component(column, [config[k] for config in scalar_energies])
              for k, column in enumerate(zip(*observations))]
    return meta, records, legacy


def summarize(records, specs):
    n, d = len(records), len(records[0][0])
    means, gram = covariance([row[0] for row in records])
    packed_size = d * (d + 1) // 2
    matrices = {
        name: symmetric((math.fsum(row[2][h][k] for row in records) / n
                         for k in range(packed_size)), d)
        for h, name in enumerate(ENERGIES)
    }
    matrices["Gamma"] = gram
    directions = []
    for k, (_, v, _, _, _) in enumerate(specs):
        observed = [row[1][k] for row in records]
        observed_mean = math.fsum(observed) / n
        var = math.fsum((x - observed_mean)**2 for x in observed) / (n - 1)
        direct = {"variance": var}
        for h, name in enumerate(ENERGIES):
            direct[name] = math.fsum(row[3][k][h] for row in records) / n
        matrix = {"variance": quadratic(gram, v)}
        matrix.update({name: quadratic(matrices[name], v) for name in ENERGIES})
        for name in ("variance", *ENERGIES):
            check_close(direct[name], matrix[name], f"direction {k} {name}")
        for name in ENERGIES:
            direct[name + "_ratio"] = direct[name] / var if var > 0 else None
            mv = matrix["variance"]
            matrix[name + "_ratio"] = matrix[name] / mv if mv > 0 else None
            check_close(direct[name + "_ratio"], matrix[name + "_ratio"], f"direction {k} {name}_ratio")
        directions.append((direct, matrix))
    return means, matrices, directions


def jackknife(full, deleted):
    """A nonfinite/undefined replicate makes the error undefined."""
    if full is None or any(x is None for x in deleted):
        return None
    count = len(deleted)
    center = math.fsum(deleted) / count
    return math.sqrt((count - 1) / count * math.fsum((x - center)**2 for x in deleted))


def stats(full, deleted):
    return {"estimate": full, "se": jackknife(full, deleted)}


def rank_basis(gram):
    eigenvalues, vectors = eigen_symmetric(gram)
    largest = max(eigenvalues)
    threshold = RANK_TOL * max(largest, 0.0)
    require(min(eigenvalues) >= -threshold, "centered covariance has a substantial negative eigenvalue")
    indices = [i for i, x in enumerate(eigenvalues) if x > threshold]
    rank = len(indices)
    mode = "FULL_SPAN" if rank == len(gram) else ("RANGE_RESTRICTED" if rank else "ZERO_METRIC")
    basis = (identity(len(gram)) if rank == len(gram)
             else [[row[i] for i in indices] for row in vectors])
    return {
        "eigenvalues": eigenvalues,
        "relative_threshold": RANK_TOL,
        "threshold": threshold,
        "retained_rank": rank,
        "condition_number": largest / eigenvalues[indices[0]] if rank else None,
        "mode": mode,
    }, basis


def whiten(metric, basis):
    """Form Q times the symmetric inverse square root of Q^T metric Q."""
    if not basis or not basis[0]:
        return None, None
    reduced = congruence(metric, basis)
    values, vectors = eigen_symmetric(reduced)
    largest = max(values)
    if largest <= 0 or min(values) <= RANK_TOL * largest:
        return None, None
    scaled = [[x / math.sqrt(values[j]) for j, x in enumerate(row)] for row in vectors]
    inverse_sqrt = multiply(scaled, transpose(vectors))
    columns = multiply(basis, inverse_sqrt)
    white = congruence(metric, columns)
    error = max(abs(x - float(i == j)) for i, row in enumerate(white) for j, x in enumerate(row))
    return (columns if error <= WHITE_TOL else None), error


def spectra(matrices, basis):
    transform, error = whiten(matrices["Gamma"], basis)
    result = {name: None for name in PENCIL_NAMES}
    if transform is not None:
        delta_matrix = [[0.10 * l - g for l, g in zip(lrow, grow)]
                        for lrow, grow in zip(matrices["L"], matrices["G"])]
        for name in PENCIL_NAMES:
            a = delta_matrix if name == "M_delta" else matrices[name]
            result[name], _ = eigen_symmetric(congruence(a, transform))
    gap_transform, _ = whiten(matrices["L"], basis)
    relative = None
    if gap_transform is not None and transform is not None:
        values, _ = eigen_symmetric(congruence(matrices["G"], gap_transform))
        relative = values[-1]
    return result, error, relative


def spectral_stats(full, deleted):
    if full is None or any(row is None for row in deleted):
        return {"estimate": full, "se": None}
    errors = [jackknife(value, [row[k] for row in deleted]) for k, value in enumerate(full)]
    return {"estimate": full, "se": errors}


def diagnostic_value(stat, sign):
    if stat["estimate"] is None or stat["se"] is None:
        return None
    return stat["estimate"][0] + sign * 3 * stat["se"][0]


def spectral_diagnostics(results):
    l = diagnostic_value(results["L"], -1)
    m = diagnostic_value(results["M_delta"], -1)
    g = diagnostic_value(results["G"], 1)
    return {
        "lower_min_minus_3se": l,
        "margin_min_minus_3se": m,
        "gap_min_plus_3se": g,
        "positive_lower": None if l is None else l > 0,
        "nonnegative_margin": None if m is None else m >= 0,
        "negative_gap_review": None if g is None else g < 0,
    }


def calculate(path):
    specs = list(direction_specs(len(COMPONENTS)))
    meta, records, legacy = read(path, specs)
    n = len(records)
    full = summarize(records, specs)
    deleted = [summarize([row for i, row in enumerate(records) if i * BLOCKS // n != b], specs)
               for b in range(BLOCKS)]
    means, matrices, direction_values = full
    outer = {
        "estimate": means,
        "se": [jackknife(x, [row[0][k] for row in deleted]) for k, x in enumerate(means)],
    }
    matrix_results = {}
    for name in MATRIX_NAMES:
        a = matrices[name]
        matrix_results[name] = {
            "estimate": a,
            "se": symmetric((jackknife(a[i][j], [row[1][name][i][j] for row in deleted])
                             for i in range(len(a)) for j in range(i, len(a))), len(a)),
        }
    results = []
    ranges = direction_ranges(int(meta["window"]), specs)
    for k, ((name, v, _, _, _), bounds) in enumerate(zip(specs, ranges)):
        direct, via_matrix = direction_values[k]
        directional_stats = {}
        for statistic in STAT_NAMES:
            estimate = stats(direct[statistic], [row[2][k][0][statistic] for row in deleted])
            matrix_estimate = stats(via_matrix[statistic], [row[2][k][1][statistic] for row in deleted])
            check_close(estimate["se"], matrix_estimate["se"], f"{name} {statistic} jackknife")
            if k < len(COMPONENTS):
                names = {"L": "lower", "U": "upper", "G": "gap", "D": "old"}
                legacy_key = (names[statistic[0]] + "_ratio" if statistic.endswith("_ratio")
                              else names.get(statistic, statistic))
                check_close(estimate["estimate"], legacy[k][legacy_key]["mean"],
                            f"{name} {statistic} legacy mean")
                check_close(estimate["se"], legacy[k][legacy_key]["se"],
                            f"{name} {statistic} legacy se")
            directional_stats[statistic] = estimate
        results.append({"name": name, "coefficients": v, "range_lower": bounds[0],
                        "range_upper": bounds[1], "statistics": directional_stats})

    rank, basis = rank_basis(matrices["Gamma"])
    eigen, error, relative = spectra(matrices, basis)
    replicate_spectra = [spectra(row[1], basis) for row in deleted]
    rank["whitening_error"] = error
    rank["defined_replicates"] = sum(row[0]["L"] is not None for row in replicate_spectra)
    pencils = {name: spectral_stats(eigen[name], [row[0][name] for row in replicate_spectra])
               for name in PENCIL_NAMES}
    return {
        "raw_sha256": SEALED_SHA256,
        "header": meta,
        "level": 0,
        "steps": 5,
        "components": list(COMPONENTS),
        "blocks": BLOCKS,
        "outer_mean": outer,
        "matrices": matrix_results,
        "directions": results,
        "rank": rank,
        "pencils": pencils,
        "relative_gap_max": stats(relative, [row[2] for row in replicate_spectra]),
        "spectral_diagnostics": spectral_diagnostics(pencils),
    }


def rational_expectation():
    """Enumerate exact unconditional five-state fork products."""
    f = Fraction
    states = [(f(1), f(0)), (f(-1), f(0)), (f(0), f(1)), (f(0), f(-1))]
    transition = [[f(1, 8) + (f(1, 2) if i == j else f(0))
                   for j in range(4)] for i in range(4)]
    total = [[f(0)] * 3 for _ in ENERGIES]
    probability = f(0)
    for i, j, k, r, s in itertools.product(range(4), repeat=5):
        p = f(1, 4) * transition[i][j] * transition[i][k] * transition[0][r] * transition[0][s]
        probability += p
        values = cube_packed(states[i], [states[j], states[k], states[r], states[s]], f(1))
        for h, vector in enumerate(values):
            for z, x in enumerate(vector):
                total[h][z] += p * x
    require(probability == 1, "finite-state joint probabilities")
    expected = [[f(3, 8), 0, f(3, 8)], [f(3, 4), 0, f(1, 2)],
                [f(3, 8), 0, f(1, 8)]]
    require(total[:3] == expected, "finite-state L/U/G")
    q = [[f(3, 5), f(-4, 5)], [f(4, 5), f(3, 5)]]
    def rotate(packed):
        a = symmetric(packed, 2)
        return [[sum(q[i][k] * a[k][l] * q[j][l] for k in range(2) for l in range(2))
                 for j in range(2)] for i in range(2)]
    require(rotate(total[0]) == [[f(3, 8), 0], [0, f(3, 8)]], "rotated lower")
    require(rotate(total[1]) == [[f(59, 100), f(3, 25)], [f(3, 25), f(33, 50)]], "rotated upper")
    require(rotate(total[2]) == [[f(43, 200), f(3, 25)], [f(3, 25), f(57, 200)]], "rotated gap")
    gamma = [[0.5, 0.0], [0.0, 0.5]]
    transform, error = whiten(gamma, identity(2))
    require(error <= WHITE_TOL, "finite-state whitening")
    for matrix, values in zip([rotate(total[h]) for h in range(3)] + [gamma],
                              [(0.75, 0.75), (1, 1.5), (0.25, 0.75), (1, 1)]):
        # Cast Fraction entries before floating-point whitening.
        result, _ = eigen_symmetric(congruence(matrix, transform))
        for actual, expected_value in zip(result, values):
            check_close(actual, expected_value, "finite-state generalized spectrum")


def signed_control():
    f = Fraction
    _, upper, _, _ = cube_packed((f(0), f(0)),
                                  [(f(0), f(0)), (f(0), f(0)),
                                   (f(-1), f(0)), (f(0), f(-1))], f(1))
    require(upper == [0, f(1, 2), 0], "indefinite upper sample")
    matrix = symmetric(upper, 2)
    eigenvalues, _ = eigen_symmetric(matrix)
    check_close(eigenvalues[0], -0.5, "negative signed eigenvalue")
    check_close(eigenvalues[1], 0.5, "positive signed eigenvalue")
    direction = [1 / math.sqrt(2), -1 / math.sqrt(2)]
    check_close(quadratic(matrix, direction), -0.5, "signed direction")


def rank_control():
    mean, gram = covariance([(1, 2), (2, 4), (3, 6)])
    require(mean == [2, 4] and gram == [[1, 2], [2, 4]], "centered rank-one covariance")
    rank, basis = rank_basis(gram)
    require(rank["retained_rank"] == 1 and rank["mode"] == "RANGE_RESTRICTED", "rank-one mode")
    check_close(rank["eigenvalues"][0], 0.0, "rank-one null")
    check_close(rank["eigenvalues"][1], 5.0, "rank-one positive")
    transform, error = whiten(gram, basis)
    require(transform is not None and error <= WHITE_TOL, "rank-one whitening")
    _, zero = covariance([(1, 2)] * 3)
    rank, basis = rank_basis(zero)
    require(rank["retained_rank"] == 0 and rank["mode"] == "ZERO_METRIC", "zero metric")
    require(whiten(zero, basis) == (None, None), "zero metric must be undefined")


def weighted_control():
    f = Fraction
    o = (f(2), f(1))
    cubes = [(f(2), [(1, 3), (3, 0), (1, 2), (4, -1)]),
             (f(1), [(1, 1), (2, 3), (0, 1), (1, 0)])]
    packed = [cube_packed(o, forks, weight) for weight, forks in cubes]
    results = [[(x + y) / 2 for x, y in zip(a, b)] for a, b in zip(*packed)]
    expected = [[f(9, 4), f(-5, 2), f(11, 2)], [f(-1), f(5, 2), f(-2)],
                [f(-13, 4), f(5), f(-15, 2)], [f(5, 8), f(-3, 4), f(7, 4)]]
    require(results == expected, "weighted mixed entries")
    projected = []
    for sign in (1, -1):
        dot = lambda a: a[0] + sign * a[1]
        values = [scalar_terms(dot(o), *(dot(x) for x in forks), weight)
                  for weight, forks in cubes]
        # One factor 1/2 for averaging, one for the unit direction.
        projected.append([(x + y) / 4 for x, y in zip(*values)])
    expected_dirs = [[f(11, 8), f(1), f(-3, 8), f(7, 16)],
                     [f(51, 8), f(-4), f(-83, 8), f(31, 16)]]
    require(projected == expected_dirs, "weighted direct mixed directions")
    for h, packed_matrix in enumerate(results):
        for sign, direct in zip((1, -1), projected):
            vec = [1 / math.sqrt(2), sign / math.sqrt(2)]
            check_close(quadratic(symmetric(packed_matrix, 2), vec), direct[h], "weighted quadratic")
        require(projected[0][h] - projected[1][h] == 2 * packed_matrix[1],
                "polarization fixture")


def block_control():
    values = list(range(50))
    retained_means = [math.fsum(v for i, v in enumerate(values) if i * BLOCKS // len(values) != b)
                      / 48 for b in range(BLOCKS)]
    check_close(math.fsum(values) / len(values), 24.5, "fixture mean")
    check_close(jackknife(24.5, retained_means), math.sqrt(26 / 3), "25-block SE")


def controls():
    for fixture in (rational_expectation, signed_control, rank_control, weighted_control, block_control):
        fixture()
        print("PASS", fixture.__name__)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    command = parser.add_mutually_exclusive_group(required=True)
    command.add_argument("--controls", action="store_true")
    command.add_argument("--raw", type=Path)
    args = parser.parse_args()
    if args.controls:
        controls()
    else:
        print(json.dumps(calculate(args.raw), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
