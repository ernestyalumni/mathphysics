#!/usr/bin/env python3
"""Independent high-precision signed outer-product reader of the raw CSR."""

import argparse
from decimal import Decimal, getcontext
import hashlib
import json
import math
from pathlib import Path
import struct

getcontext().prec = 70
D = Decimal
TEMPERATURES = (D("0.25"), D(1), D(2), D("2.3898"), D("2.5"),
                D(3), D(4), D(8), D(64))
MODES = ("full", "mag", "elec")
MANIFEST_HASH = (
    "a1fc1e8bb56fd2268b58d06de55963cb371adb5d110603c627996f2cf7ade8a6",
    "464ed145f444ff1d4ca079c65f55d78414e3de43777842b0c299fc53f4a2631b",
)
ORACLE_HASH = "d88b2d44b4363e0ee08779bd5f87f040a602fe427cc0ffbe8bf129911cad8e9a"
CPU_TOL = D("5e-13")
GPU_TOL = D("5e-11")
RATIO_TOL = D("5e-15")
EIG_TOL = D("1e-9")


def demand(condition, message):
    if not condition:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_verified(directory, entry):
    name = entry["file"]
    demand(name == Path(name).name, "unsafe input filename")
    raw = (directory / name).read_bytes()
    demand(len(raw) == entry["bytes"] and sha(raw) == entry["sha256"],
           f"untrusted raw file {name}")
    return raw


def values_from_raw(directory, entry, binary_type, declared_type):
    demand(entry["dtype"] == declared_type, "manifest type mismatch")
    raw = read_verified(directory, entry)
    values = tuple(item[0] for item in struct.iter_unpack("<" + binary_type, raw))
    demand(len(values) == entry["count"], "manifest count mismatch")
    return values


def sparse_rows(pointers, indices, values, rows, cols):
    demand(len(pointers) == rows + 1, "pointer length")
    demand(pointers[0] == 0 and pointers[-1] == len(indices)
           and len(indices) == len(values), "pointer boundary")
    demand(all(math.isfinite(value) for value in values), "nonfinite value")
    result = []
    for lo, hi in zip(pointers, pointers[1:]):
        demand(0 <= lo <= hi <= len(indices), "pointer order")
        row = []
        previous = -1
        for i in range(lo, hi):
            c = indices[i]
            demand(previous < c < cols, "bad column index or sorting")
            previous = c
            row.append((c, D.from_float(values[i])))
        result.append(row)
    return result


def decode_matrix(directory, matrix):
    arrays = matrix["arrays"]
    pointers = values_from_raw(directory, arrays["rowptr"], "Q", "uint64")
    indices = values_from_raw(directory, arrays["colind"], "I", "uint32")
    values = values_from_raw(directory, arrays["values"], "d", "float64")
    electric = values_from_raw(directory, arrays["electric"], "d", "float64")
    rows, cols = matrix["rows"], matrix["columns"]
    demand(len(indices) == matrix["stored_entries"], "CSR entry count")
    demand(len(electric) == rows and all(math.isfinite(e) for e in electric),
           "invalid electric diagonal")
    return sparse_rows(pointers, indices, values, rows, cols), electric


def physical_counts(states, electric, nedge, maximum):
    demand(len(states) == len(electric), "basis row count")
    one, two = [], []
    seen = set()
    for state, energy in zip(states, electric):
        labels = tuple(state["labels"])
        address = (labels, tuple(state["intertwiners"]))
        demand(address not in seen, "duplicate physical label")
        seen.add(address)
        demand(len(labels) == nedge, "incorrect physical label length")
        demand(all(type(v) is int and 0 <= v <= maximum for v in labels),
               "unexpected physical label")
        k2 = sum(n * (n + 2) for n in labels)
        demand(2 * energy == k2 and 2 * state["K"] == k2, "electric label mismatch")
        demand(sum(labels) % 2 == 0, "odd spin sum")
        one.append(labels.count(1))
        two.append(labels.count(2))
    return list(zip(one, two))


def validate_sectors(sparse, counts):
    for entries, (one, two) in zip(sparse, counts):
        for col, amp in entries:
            if amp:
                demand((col == 0) == (one == 4 and two == 0),
                       "unexpected occupied vacuum or band column")


def face_graph(basis):
    edges = [tuple(sorted(edge)) for edge in basis["edges"]]
    demand(len(edges) == len(set(edges)), "duplicate physical edge")
    support = []
    for face in basis["faces"]:
        cyclic_edges = [tuple(sorted((face[i], face[(i + 1) % 4])))
                        for i in range(4)]
        demand(len(set(face)) == 4 and len(set(cyclic_edges)) == 4,
               "not a physical square")
        support.append({edges.index(e) for e in cyclic_edges})
    n = len(support)
    graph = [[0] * n for _ in range(n)]
    for i in range(n):
        labels = basis["states"][basis["band_indices"][i]]["labels"]
        demand({index for index, value in enumerate(labels) if value == 1}
               == support[i] and set(labels) <= {0, 1}, "band face mismatch")
        for j in range(i):
            shared = len(support[i] & support[j])
            demand(shared in (0, 1), "unexpected edge-sharing pair")
            graph[i][j] = graph[j][i] = shared
            graph[i][i] += shared
            graph[j][j] += shared
    return graph


def original_graph(directory, index):
    manifest_data = (directory / "manifest.json").read_bytes()
    demand(sha(manifest_data) == MANIFEST_HASH[index], "wrong manifest pin")
    manifest = json.loads(manifest_data)
    demand(manifest["schema"] == "N30A-signed-CSR-v1"
           and manifest["byte_order"] == "little", "unsupported CSR manifest")
    basis = json.loads(read_verified(directory, manifest["metadata"]))
    primary, primary_electric = decode_matrix(directory, manifest["primary"])
    images, image_electric = decode_matrix(directory, manifest["band_images"])
    demand(manifest["primary"]["rows"] == manifest["primary"]["columns"],
           "primary CSR is not square")
    physical_counts(basis["states"], primary_electric, len(basis["edges"]), 1)
    counts = physical_counts(basis["image_row_states"], image_electric,
                             len(basis["edges"]), 2)
    demand(len(primary) == len(basis["states"]), "primary dimension")
    n = len(basis["faces"])
    demand(basis["image_columns"] == ["vacuum"] + list(range(n)),
           "unexpected image columns")
    demand(manifest["band_images"]["columns"] == n + 1, "image dimension")
    demand(len(basis["band_phases"]) == n and len(basis["band_indices"]) == n
           and all(v in (-1, 1) for v in basis["band_phases"]), "band phase metadata")
    demand(not any(basis["states"][basis["vacuum_index"]]["labels"]),
           "bad vacuum metadata")
    validate_sectors(images, counts)
    return images, counts, face_graph(basis)


def packet_rows(path):
    """Independent packet-validation control for the CUDA interchange."""
    raw = path.read_bytes()
    demand(len(raw) >= 24, "short packet")
    magic, nrow, ncol, nnz = struct.unpack_from("<8sIIQ", raw, 0)
    demand(magic == b"N31Bv001", "wrong magic")
    demand(0 < nrow <= 1000000 and 2 <= ncol <= 10000 and 0 < nnz <= 10000000,
           "invalid dimensions")
    demand(len(raw) == 24 + 8 * (nrow + 1) + 12 * nnz + 12 * nrow,
           "packet length mismatch")
    offset = 24

    def take(count, dtype, width):
        nonlocal offset
        result = struct.unpack_from(f"<{count}{dtype}", raw, offset)
        offset += count * width
        return result

    ptr = take(nrow + 1, "Q", 8)
    col = take(nnz, "I", 4)
    val = take(nnz, "d", 8)
    one = take(nrow, "I", 4)
    two = take(nrow, "I", 4)
    k2 = take(nrow, "I", 4)
    demand(all(a <= 10000 and b <= 10000 and a % 2 == 0
               and 3 * a + 8 * b == c for a, b, c in zip(one, two, k2)),
           "bad packet electric count")
    rows = sparse_rows(ptr, col, val, nrow, ncol)
    counts = list(zip(one, two))
    validate_sectors(rows, counts)
    return rows, counts, ncol - 1


def bessel_ratios(temporal):
    # Numerical high-precision continued fraction, checked separately against
    # the frozen directed exact-endpoint oracle.
    estimate = D(0)
    recorded = {}
    for j in range(1024 - 1, 0, -1):
        estimate = temporal / (2 * (j + 1) + temporal * estimate)
        if j <= 2:
            recorded[j] = estimate
    return recorded[1], recorded[2]


def zero_matrix(n):
    return [[D(0) for _ in range(n)] for _ in range(n)]


def reconstruct(rows, counts, n, x, w):
    """Accumulate each nonzero sparse row as a signed outer product."""
    z = x ** 4
    vacuum = D(0)
    gram = {mode: zero_matrix(n) for mode in MODES}
    for entries, (one, two) in zip(rows, counts):
        electric = x ** one * (x * w) ** two
        if entries and entries[0][0] == 0:
            vacuum_amplitude = entries[0][1]
            if vacuum_amplitude:
                vacuum += vacuum_amplitude ** 2 * (
                    D("0.5") + electric / (1 - electric)
                )
        band = [(i - 1, a) for i, a in entries if i > 0 and a]
        if not band:
            continue
        denominator = z - electric
        demand(denominator != 0, "resolvent pole on a nonzero band row")
        return_weight = electric / denominator
        direct = D("0.5")
        weights = {"full": direct + return_weight}
        if two == 0:
            weights["mag"] = direct + return_weight
            weights["elec"] = direct + return_weight
        else:
            weights["mag"] = D(0)
            weights["elec"] = direct
        for i, a in band:
            for j, b in band:
                product = a * b
                for mode in MODES:
                    gram[mode][i][j] += weights[mode] * product
    return {
        mode: [[(vacuum if i == j else D(0)) - matrix[i][j]
                for j in range(n)] for i in range(n)]
        for mode, matrix in gram.items()
    }


def synthetic_expected(x, w, mutate):
    z = x ** 4
    half = D("0.5")
    phi0 = half + 1 / (z - 1)
    phiin = half + z / (1 - z)
    outside_weight = half + w ** 4 / (1 - w ** 4)
    vacuum = phiin / 4
    vacuum_row = [D("0.5"), D("-0.5")]
    inside_row = [D("-0.25"), D("-0.5")]
    outside_row = [D("0.5"), D("-0.25" if mutate else "0.25")]
    result = {}
    for mode, oweight in (("full", outside_weight), ("mag", D(0)), ("elec", half)):
        result[mode] = [
            [(vacuum if i == j else D(0))
             - phi0 * vacuum_row[i] * vacuum_row[j]
             - phiin * inside_row[i] * inside_row[j]
             - oweight * outside_row[i] * outside_row[j]
             for j in range(2)] for i in range(2)
        ]
    return result


def distance_to_interval(value, interval):
    lo, hi = map(D, interval)
    demand(lo <= hi, "invalid oracle interval")
    return max(lo - value, value - hi, D(0))


def jacobi_lowest(matrix):
    """Scalar symmetric Jacobi rotation solver for the tiny matrix."""
    a = [[float(v) for v in row] for row in matrix]
    n = len(a)
    for _ in range(100 * n * n):
        magnitude, p, q = max(
            (abs(a[i][j]), i, j) for i in range(n) for j in range(i + 1, n)
        )
        scale = max(abs(a[i][i]) for i in range(n))
        if magnitude <= 1.0e-14 * (1 + scale):
            return D(str(min(a[i][i] for i in range(n))))
        apq = a[p][q]
        tau = (a[q][q] - a[p][p]) / (2 * apq)
        t = math.copysign(1.0 / (abs(tau) + math.hypot(1.0, tau)), tau)
        c = 1.0 / math.sqrt(1 + t * t)
        s = t * c
        a[p][p] -= t * apq
        a[q][q] += t * apq
        a[p][q] = a[q][p] = 0.0
        for k in range(n):
            if k != p and k != q:
                v, w = a[k][p], a[k][q]
                a[k][p] = a[p][k] = c * v - s * w
                a[k][q] = a[q][k] = s * v + c * w
    raise ArithmeticError("Jacobi eigensolver did not converge")


def update_max(stats, key, residual):
    stats[key] = max(stats.get(key, D(0)), abs(residual))


def check_graph(matrices, graph, x, w, oracle_row, graph_name, tolerance, stats):
    for value, key in ((x, "x"), (w, "w")):
        error = distance_to_interval(value, oracle_row[key])
        update_max(stats, "ratio_oracle", error)
        demand(error <= RATIO_TOL, f"{key} directed ratio disagreement")
    n = len(graph)
    for mode in MODES:
        mat = matrices[mode]
        ai, bi = oracle_row["coefficients"][mode]
        al, ah = map(D, ai)
        bl, bh = map(D, bi)
        for i in range(n):
            for j in range(n):
                identity = int(i == j)
                q = graph[i][j]
                lo = al * identity + bl * q
                hi = ah * identity + bh * q
                value = mat[i][j]
                error = distance_to_interval(value, (lo, hi))
                update_max(stats, "matrix_oracle", error)
                demand(value.is_finite() and error <= tolerance * (1 + max(abs(lo), abs(hi))),
                       f"{graph_name} {mode} matrix oracle failure ({i},{j})")
                symmetry = abs(value - mat[j][i])
                update_max(stats, "symmetry", symmetry)
                demand(symmetry <= tolerance * (1 + abs(value)), "asymmetric Gram")
        low = jacobi_lowest(mat)
        if mode == "full":
            interval = oracle_row["graphs"][graph_name][mode]["interval"]
            residual = distance_to_interval(low, interval)
            update_max(stats, "full_lowest_oracle", residual)
            demand(residual <= EIG_TOL, "full lowest gap coefficient disagrees")
            sign = oracle_row["graphs"][graph_name][mode]["sign"]
            demand((low > 0 and sign == "positive") or (low < 0 and sign == "negative"),
                   "wrong full coefficient sign")
        else:
            lower = D(oracle_row["truncation_all_modes"][mode]["interval"][0])
            demand(low > 0 and low >= lower - EIG_TOL, "truncated coefficient sign/lower")

    y = w ** 4 / (1 - w ** 4)
    r = x ** 3 * w
    h = r / (1 - r)
    for i in range(n):
        for j in range(n):
            delta = D(int(i == j))
            expected_direct = delta / 8 + D(3) * graph[i][j] / 32
            actual_direct = matrices["mag"][i][j] - matrices["elec"][i][j]
            direct_error = abs(actual_direct - expected_direct)
            update_max(stats, "mag_minus_elec", direct_error)
            demand(direct_error <= D("5e-11"), "magnetic/electric direct difference")
            expected_return = y * delta / 4 + 3 * h * graph[i][j] / 16
            actual_return = matrices["elec"][i][j] - matrices["full"][i][j]
            return_error = abs(actual_return - expected_return)
            update_max(stats, "elec_minus_full", return_error)
            demand(return_error <= tolerance * (1 + abs(expected_return)),
                   "electric/full return difference")


def numeric_json(data):
    if isinstance(data, D):
        return str(data)
    if isinstance(data, list):
        return [numeric_json(item) for item in data]
    if isinstance(data, dict):
        return {key: numeric_json(value) for key, value in data.items()}
    return data


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--packet-dir", type=Path, required=True)
    parser.add_argument("--oracle", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    oracle_raw = args.oracle.read_bytes()
    demand(sha(oracle_raw) == ORACLE_HASH, "unexpected directed oracle")
    oracle = json.loads(oracle_raw)["results"]
    demand(len(oracle) == len(TEMPERATURES), "oracle fixture count")
    rejected = []
    for path in sorted(args.packet_dir.glob("bad-*.bin")):
        try:
            packet_rows(path)
        except (ValueError, struct.error):
            rejected.append(path.name)
        else:
            raise AssertionError(f"invalid packet was accepted: {path.name}")
    demand(len(rejected) == 12, "malformed packet control count")
    stats, graphs, controls = {}, {}, {}
    primary_count = 0
    for index, case in enumerate(("cube1", "cube2")):
        raw_rows, raw_counts, graph = original_graph(args.input_dir / case, index)
        packet_sparse, packet_counts, columns = packet_rows(args.packet_dir / (case + ".bin"))
        demand((raw_rows, raw_counts, len(graph)) ==
               (packet_sparse, packet_counts, columns), "packet not lossless")
        records = []
        for fixture, temporal in enumerate(TEMPERATURES):
            x, w = bessel_ratios(temporal)
            matrices = reconstruct(raw_rows, raw_counts, len(graph), x, w)
            check_graph(matrices, graph, x, w, oracle[fixture],
                        ("one", "two")[index], CPU_TOL, stats)
            primary_count += 3 * len(graph) ** 2
            records.append({"x": x, "w": w, "matrices": matrices,
                            "lowest": {mode: jacobi_lowest(matrices[mode]) for mode in MODES}})
        graphs[case] = {"Q": graph, "records": records}
    demand(primary_count == 4239, "wrong primary matrix entry count")

    for name, mutate in (("signed-control", False), ("sign-mutation", True)):
        rows, counts, n = packet_rows(args.packet_dir / (name + ".bin"))
        records = []
        for temporal in TEMPERATURES:
            x, w = bessel_ratios(temporal)
            values = reconstruct(rows, counts, n, x, w)
            predicted = synthetic_expected(x, w, mutate)
            for mode in MODES:
                for i in range(n):
                    for j in range(n):
                        error = abs(values[mode][i][j] - predicted[mode][i][j])
                        update_max(stats, "synthetic", error)
                        demand(error <= D("1e-60"), "synthetic signed Gram mismatch")
            records.append({"x": x, "w": w, "matrices": predicted})
        controls[name] = records
    for k, base in enumerate(controls["signed-control"]):
        flipped = controls["sign-mutation"][k]
        w = base["w"]
        weight = D("0.5") + w ** 4 / (1 - w ** 4)
        for mode, expected in (("full", weight / 4), ("mag", D(0)), ("elec", D("0.125"))):
            for i in range(2):
                for j in range(2):
                    delta = flipped["matrices"][mode][i][j] - base["matrices"][mode][i][j]
                    demand(abs(delta - (expected if i != j else D(0))) <= D("1e-60"),
                           "sign mutation did not affect expected entries")
    result = numeric_json({"graphs": graphs, "controls": controls,
                           "primary_count": primary_count, "malformed_rejected": rejected,
                           "max_errors": stats})
    args.output_dir.mkdir(parents=True, exist_ok=True)
    result_path = args.output_dir / "cpu-results.json"
    demand(not result_path.exists(), "refusing to overwrite CPU results")
    result_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(numeric_json({"primary_count": primary_count,
                                  "malformed_rejected": rejected,
                                  "max_errors": stats,
                                  "sha256": sha(result_path.read_bytes())}), sort_keys=True))


if __name__ == "__main__":
    main()
