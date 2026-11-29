#!/usr/bin/env python3
"""Paired block bootstrap for exploratory YM-N06 same-energy crossing analyses.

Manifest schema (paths are relative to the manifest)::

  {"data_kind": "production", "seed": 20261128, "replicates": 200,
   "ensembles": [
     {"name": "n4-b2.00", "n": 4, "beta": 2.00,
      "bins_per_replica": 20,
      "replicas": [{"plaquette": "x-plaq.tsv", "torelon": "x-tor.tsv"}]},
     {"name": "n4-b2.10", "n": 4, "beta": 2.10,
      "bins_per_replica": 20, "bootstrap_group": "aligned-group-A",
      "replicas": [{"plaquette": "y-plaq.tsv", "torelon": "y-tor.tsv"}]}
   ]}

Each stream contains four rows (smearing level, then T operator values) per
measurement.  Torelon and plaquette measurements must be paired and have equal
counts in each replica.  Blocks are contiguous and equal-size within an
ensemble.  A shared ``bootstrap_group`` is an explicit assertion that equal-
numbered blocks are aligned across those ensembles; grouped ensembles must have
the same number of pooled blocks.  Otherwise ensembles are resampled
independently.  This is the same-energy leading-Nambu-Goto scale analysis, not
an independent Teper-scale comparison.

The output is a percentile bootstrap of conditional spectral-formula values and
sampled-range crossings.  Estimated energies are NOT deterministic upper
bounds, so the result is not a certified lower bound on kappa and neither
certifies nor excludes a seed.  A momentum model
is optional and remains heuristic.  Failure of a resampled GEVP/correlator is
fatal rather than silently discarded.  No crossing in a replicate or sampled
range is recorded as such, never as seed nonexistence.
"""
import argparse
import hashlib
import itertools
import json
import math
import random
from pathlib import Path

LEVELS = 4


def primaries(operator, nt, tmax=2):
    """Means entering C_ij(t), for 0<=t<=2, followed by the vacuum means B_i."""
    values = []
    for i in range(LEVELS):
        for j in range(i, LEVELS):
            for t in range(tmax + 1):
                total = sum(operator[i][t0] * operator[j][(t0 + t) % nt]
                            + operator[j][t0] * operator[i][(t0 + t) % nt]
                            for t0 in range(nt))
                values.append(total / (2 * nt))
    values.extend(sum(row) / nt for row in operator)
    return values


def matrices(primary, tmax=2):
    b = primary[-LEVELS:]
    result = [[[0.0] * LEVELS for _ in range(LEVELS)] for _ in range(tmax + 1)]
    k = 0
    for i in range(LEVELS):
        for j in range(i, LEVELS):
            for t in range(tmax + 1):
                value = primary[k] - b[i] * b[j]
                result[t][i][j] = value
                result[t][j][i] = value
                k += 1
    return result


def cholesky(a):
    L = [[0.0] * LEVELS for _ in range(LEVELS)]
    for i in range(LEVELS):
        for j in range(i + 1):
            value = a[i][j] - sum(L[i][k] * L[j][k] for k in range(j))
            if i == j:
                if not math.isfinite(value) or value <= 0:
                    raise ValueError("C(0) is not finite positive definite")
                L[i][i] = math.sqrt(value)
            else:
                L[i][j] = value / L[j][j]
    return L


def jacobi(a):
    if not all(math.isfinite(x) for row in a for x in row):
        raise ValueError("non-finite reduced generalized eigenproblem")
    a = [row[:] for row in a]
    vectors = [[float(i == j) for j in range(LEVELS)] for i in range(LEVELS)]
    for _ in range(100):
        off = sum(a[i][j] ** 2 for i in range(LEVELS) for j in range(LEVELS) if i != j)
        if off < 1e-30:
            break
        for p in range(LEVELS):
            for q in range(p + 1, LEVELS):
                if abs(a[p][q]) < 1e-300:
                    continue
                theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = (1.0 if theta == 0 else math.copysign(1.0, theta)
                     / (abs(theta) + math.sqrt(theta * theta + 1)))
                c = 1 / math.sqrt(t * t + 1)
                s = t * c
                for k in range(LEVELS):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p], a[k][q] = c * akp - s * akq, s * akp + c * akq
                for k in range(LEVELS):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k], a[q][k] = c * apk - s * aqk, s * apk + c * aqk
                for k in range(LEVELS):
                    vkp, vkq = vectors[k][p], vectors[k][q]
                    vectors[k][p], vectors[k][q] = c * vkp - s * vkq, s * vkp + c * vkq
    off = sum(a[i][j] ** 2 for i in range(LEVELS) for j in range(LEVELS) if i != j)
    if not math.isfinite(off) or off >= 1e-30:
        raise ValueError("generalized eigensolver did not converge")
    return [a[i][i] for i in range(LEVELS)], vectors


def variational_vector(c0, c1):
    L = cholesky(c0)

    def solve_lower(b):
        x = [0.0] * LEVELS
        for i in range(LEVELS):
            x[i] = (b[i] - sum(L[i][k] * x[k] for k in range(i))) / L[i][i]
        return x

    y = [[0.0] * LEVELS for _ in range(LEVELS)]
    for j in range(LEVELS):
        column = solve_lower([c1[i][j] for i in range(LEVELS)])
        for i in range(LEVELS):
            y[i][j] = column[i]
    reduced = [[0.0] * LEVELS for _ in range(LEVELS)]
    for i in range(LEVELS):
        row = solve_lower(y[i])
        for j in range(LEVELS):
            reduced[i][j] = row[j]
    for i in range(LEVELS):
        for j in range(i + 1, LEVELS):
            reduced[i][j] = reduced[j][i] = (reduced[i][j] + reduced[j][i]) / 2
    eigenvalues, eigenvectors = jacobi(reduced)
    if not all(math.isfinite(x) for x in eigenvalues):
        raise ValueError("non-finite generalized eigenvalue")
    k = max(range(LEVELS), key=lambda i: eigenvalues[i])
    vector = [0.0] * LEVELS
    for i in reversed(range(LEVELS)):
        vector[i] = (eigenvectors[i][k]
                     - sum(L[r][i] * vector[r] for r in range(i + 1, LEVELS))) / L[i][i]
    if not all(math.isfinite(x) for x in vector):
        raise ValueError("non-finite generalized eigenvector")
    return vector


def project(matrix, vector):
    return sum(vector[i] * matrix[i][j] * vector[j]
               for i in range(LEVELS) for j in range(LEVELS))


def effective_energy(blocks, indices, channel):
    size = blocks[0]["size"]
    dimension = len(blocks[0][channel])
    mean = [0.0] * dimension
    for index in indices:
        block = blocks[index]
        if block["size"] != size:
            raise ValueError("unequal block sizes")
        for k in range(dimension):
            mean[k] += block[channel][k]
    mean = [x / (len(indices) * size) for x in mean]
    correlator = matrices(mean)
    vector = variational_vector(correlator[0], correlator[1])
    c1, c2 = project(correlator[1], vector), project(correlator[2], vector)
    if not (math.isfinite(c1) and math.isfinite(c2) and c1 > 0 and c2 > 0):
        raise ValueError(f"invalid projected correlator C(1)={c1}, C(2)={c2}")
    energy = -math.log(c2 / c1)
    if not math.isfinite(energy) or energy <= 0:
        raise ValueError(f"non-positive or non-finite effective energy {energy}")
    return energy


def measurement_count(path):
    lines = 0
    final = b""
    with path.open("rb") as stream:
        while True:
            chunk = stream.read(1024 * 1024)
            if not chunk:
                break
            lines += chunk.count(b"\n")
            final = chunk[-1:]
    if final and final != b"\n":
        lines += 1
    if lines == 0 or lines % LEVELS:
        raise ValueError(f"{path}: line count {lines} is not a positive multiple of {LEVELS}")
    return lines // LEVELS


def measurements(path, expected_nt=None):
    current = []
    with path.open() as stream:
        for line_number, line in enumerate(stream, 1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                raise ValueError(f"{path}:{line_number}: missing operator row")
            try:
                level = int(fields[0])
                row = [float(x) for x in fields[1:]]
            except ValueError as error:
                raise ValueError(f"{path}:{line_number}: {error}") from error
            if level != len(current):
                raise ValueError(f"{path}:{line_number}: level {level} out of order")
            if not all(math.isfinite(x) for x in row):
                raise ValueError(f"{path}:{line_number}: non-finite sample")
            if expected_nt is not None and len(row) != expected_nt:
                raise ValueError(f"{path}:{line_number}: T={len(row)} does not match the paired stream")
            expected_nt = len(row)
            current.append(row)
            if len(current) == LEVELS:
                yield expected_nt, current
                current = []
    if current:
        raise ValueError(f"{path}: incomplete final measurement")


def load_ensemble(spec, manifest_dir):
    name = spec["name"]
    n, beta = int(spec["n"]), float(spec["beta"])
    bins_per = int(spec["bins_per_replica"])
    L = int(spec.get("L", 2 * n))
    replicas = spec["replicas"]
    if n < 1 or L < 1 or bins_per < 3 or not math.isfinite(beta):
        raise ValueError(f"{name}: invalid n, L, beta, or bins_per_replica (at least three bins required)")
    if not replicas:
        raise ValueError(f"{name}: at least one paired replica is required")
    blocks = []
    provenance = []
    common_size = None
    nt_expected = None
    for replica in replicas:
        plaq_path = (manifest_dir / replica["plaquette"]).resolve()
        tor_path = (manifest_dir / replica["torelon"]).resolve()
        plaq_count, tor_count = measurement_count(plaq_path), measurement_count(tor_path)
        if plaq_count != tor_count:
            raise ValueError(f"{name}: unpaired measurement counts {plaq_count} and {tor_count}")
        size = plaq_count // bins_per
        if size == 0:
            raise ValueError(f"{name}: fewer measurements than requested bins")
        if common_size is None:
            common_size = size
        elif size != common_size:
            raise ValueError(f"{name}: equal-size blocks are required across pooled replicas")
        used = size * bins_per
        plaq_sum = tor_sum = None
        plaq_iter = measurements(plaq_path, nt_expected)
        tor_iter = measurements(tor_path, nt_expected)
        for index, (plaq_item, tor_item) in enumerate(zip(plaq_iter, tor_iter)):
            nt_p, plaq = plaq_item
            nt_t, tor = tor_item
            if nt_p != nt_t:
                raise ValueError(f"{name}: paired streams have different T")
            if nt_expected is None:
                nt_expected = nt_p
            if index < used:
                if index % size == 0:
                    plaq_sum = [0.0] * len(primaries(plaq, nt_p))
                    tor_sum = [0.0] * len(primaries(tor, nt_t))
                pp, tp = primaries(plaq, nt_p), primaries(tor, nt_t)
                plaq_sum = [x + y for x, y in zip(plaq_sum, pp)]
                tor_sum = [x + y for x, y in zip(tor_sum, tp)]
                if (index + 1) % size == 0:
                    blocks.append({"size": size, "plaquette": plaq_sum, "torelon": tor_sum})
        if len(blocks) != bins_per * len(provenance) + bins_per:
            raise ValueError(f"{name}: incomplete pooled block construction")
        provenance.append({
            "plaquette": str(plaq_path), "torelon": str(tor_path),
            "measurements_per_file": plaq_count, "used_measurements": used,
            "dropped_trailing": plaq_count - used, "blocks": bins_per, "block_size": size,
            "T": nt_expected,
        })
    return {"name": name, "n": n, "L": L, "beta": beta,
            "group": spec.get("bootstrap_group"), "blocks": blocks, "provenance": provenance}


def F(s):
    return math.log((1 + s) ** 2 / (1 + s * s))


def disp_sum(mass, n, L, dims):
    total = 0.0
    for momenta in itertools.product(range(L), repeat=dims):
        cosh_energy = math.cosh(mass) + sum(1 - math.cos(2 * math.pi * k / L) for k in momenta)
        total += math.exp(-n * math.acosh(cosh_energy))
    return total


def estimate(ensemble, indices, momentum_model=False):
    ET = effective_energy(ensemble["blocks"], indices, "torelon")
    mass = effective_energy(ensemble["blocks"], indices, "plaquette")
    n, L = ensemble["n"], ensemble["L"]
    sigma = (ET + math.pi / (3 * L)) / L
    if not math.isfinite(sigma) or sigma <= 0:
        raise ValueError("leading Nambu-Goto inversion gave a non-positive scale")
    s = 3 * math.exp(-n * ET) + math.exp(-n * mass)
    result = {"n": n, "beta": ensemble["beta"], "ET": ET, "m0": mass,
              "x": n * math.sqrt(sigma), "conditional_F": F(min(s, 1))}
    if momentum_model:
        sg = 3 * math.exp(-n * ET) + disp_sum(mass, n, L, 3)
        sgt = 3 * disp_sum(ET, n, L, 2) + disp_sum(mass, n, L, 3)
        result["F_glueball_momentum_model"] = F(min(sg, 1))
        result["F_transverse_momentum_model"] = F(min(sgt, 1))
    return result


def crossing(records, n, key, threshold=1 / 80):
    # Pair adjacent sampled couplings, even if resampling reorders the derived scale.
    points = sorted(
        ((r["x"], r[key], r["beta"]) for r in records if r["n"] == n),
        key=lambda point: point[2],
    )
    for (x1, v1, b1), (x2, v2, b2) in zip(points, points[1:]):
        if v1 <= 0 or v2 <= 0:
            continue
        if v1 == threshold:
            return [x1, b1]
        if v2 == threshold:
            return [x2, b2]
        if (v1 - threshold) * (v2 - threshold) < 0:
            fraction = (math.log(threshold) - math.log(v1)) / (math.log(v2) - math.log(v1))
            return [x1 + fraction * (x2 - x1), b1 + fraction * (b2 - b1)]
    return None


def quantile(values, probability):
    if not values:
        return None
    values = sorted(values)
    position = probability * (len(values) - 1)
    lo = int(math.floor(position))
    hi = int(math.ceil(position))
    return values[lo] + (values[hi] - values[lo]) * (position - lo)


def crossing_summary(full, bootstrap, n, key):
    samples = [crossing(record, n, key) for record in bootstrap]
    found = [sample for sample in samples if sample is not None]
    return {
        "central": crossing(full, n, key),
        "successful_replicates": len(samples), "crossings_found": len(found),
        "no_crossing_in_sampled_range": len(samples) - len(found),
        "crossing_fraction": len(found) / len(samples) if samples else None,
        "x_percentile_2.5_50_97.5": [quantile([v[0] for v in found], p) for p in (0.025, 0.5, 0.975)],
        "beta_percentile_2.5_50_97.5": [quantile([v[1] for v in found], p) for p in (0.025, 0.5, 0.975)],
        "interpretation": "sampled-range statistic only; no crossing is not nonexistence and a crossing is not seed existence",
    }


def correlation(xs, ys):
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    covariance = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    vx = sum((x - mx) ** 2 for x in xs)
    vy = sum((y - my) ** 2 for y in ys)
    return covariance / math.sqrt(vx * vy) if vx > 0 and vy > 0 else None


def run(manifest_path, replicates=None, momentum_model=False):
    manifest_path = manifest_path.resolve()
    manifest_bytes = manifest_path.read_bytes()
    manifest_sha256 = hashlib.sha256(manifest_bytes).hexdigest()
    manifest = json.loads(manifest_bytes)
    data_kind = manifest.get("data_kind")
    if data_kind not in {"synthetic", "production"}:
        raise ValueError("manifest data_kind must be explicitly 'synthetic' or 'production'")
    ensembles = [load_ensemble(spec, manifest_path.parent) for spec in manifest["ensembles"]]
    if not ensembles:
        raise ValueError("manifest has no ensembles")
    group_sizes = {}
    for ensemble in ensembles:
        if ensemble["group"]:
            group = ensemble["group"]
            size = len(ensemble["blocks"])
            if group in group_sizes and group_sizes[group] != size:
                raise ValueError(f"bootstrap group {group} has unaligned block counts")
            group_sizes[group] = size
    count = int(replicates if replicates is not None else manifest["replicates"])
    if count < 2:
        raise ValueError("at least two bootstrap replicates are required")
    rng = random.Random(int(manifest["seed"]))
    full = [estimate(ensemble, list(range(len(ensemble["blocks"]))), momentum_model)
            for ensemble in ensembles]
    bootstrap = []
    for replicate in range(count):
        indices_by_group = {}
        record = []
        for ensemble_index, ensemble in enumerate(ensembles):
            group = ("shared", ensemble["group"]) if ensemble["group"] else ("independent", ensemble_index)
            if group not in indices_by_group:
                size = len(ensemble["blocks"])
                indices_by_group[group] = [rng.randrange(size) for _ in range(size)]
            try:
                record.append(estimate(ensemble, indices_by_group[group], momentum_model))
            except (ValueError, OverflowError) as error:
                raise RuntimeError(f"bootstrap {replicate}, ensemble {ensemble['name']}: {error}") from error
        bootstrap.append(record)
    ns = sorted({ensemble["n"] for ensemble in ensembles})
    keys = ["conditional_F"]
    if momentum_model:
        keys += ["F_glueball_momentum_model", "F_transverse_momentum_model"]
    summaries = []
    for index, ensemble in enumerate(ensembles):
        ET = [record[index]["ET"] for record in bootstrap]
        mass = [record[index]["m0"] for record in bootstrap]
        summaries.append({"name": ensemble["name"], "bootstrap_group": ensemble["group"],
                          "provenance": ensemble["provenance"],
                          "ET_mean": sum(ET) / count, "m0_mean": sum(mass) / count,
                          "paired_ET_m0_correlation": correlation(ET, mass)})
    return {
        "status": f"{data_kind} data; conditional statistical analysis, not certified bounds",
        "data_kind": data_kind,
        "manifest_sha256": manifest_sha256,
        "method": "paired equal-size block bootstrap; variational vector recomputed in every replicate; percentile intervals",
        "scale": "same-energy leading Nambu-Goto inversion; no independent Teper-scale uncertainty is included",
        "external_scale_comparison": "not performed",
        "seed": int(manifest["seed"]), "replicates": count,
        "ensembles": summaries, "central_estimates": full,
        "crossings": {f"{key}-n{n}": crossing_summary(full, bootstrap, n, key)
                      for key in keys for n in ns},
        "limitations": [
            "Finite-period effective masses and bootstrap estimates are not deterministic energy upper bounds.",
            "The conditional F value becomes a lower bound on kappa only with separately certified energy upper bounds and justified multiplicities for the included distinct states; exhaustiveness is not required.",
            "A certified lower bound strictly above 1/80 excludes a seed; at or below the threshold it does not decide, while certifying existence requires an upper bound on kappa.",
            "No block alignment or cross-group correlation is inferred; shared groups must be justified independently.",
            "Autocorrelation, block-length sensitivity, fit-window/model systematics, and Nambu-Goto truncation systematics remain separate.",
            "Percentile crossing intervals condition on the sampled coupling grid and do not establish seed existence or nonexistence.",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--replicates", type=int)
    parser.add_argument("--momentum-model", action="store_true")
    args = parser.parse_args()
    if args.output.exists():
        parser.error(f"refusing to overwrite {args.output}")
    result = run(args.manifest, args.replicates, args.momentum_model)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    # Exclusive creation closes the check/write race and never replaces an existing report.
    with args.output.open("x") as stream:
        stream.write(json.dumps(result, indent=1) + "\n")
    print(f"wrote {args.output}; {result['replicates']} paired bootstrap replicates")


if __name__ == "__main__":
    main()
