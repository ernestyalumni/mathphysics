"""Check N24A JSONL against the sealed CPU oracle and direct compression.

CLI: compare.py <oracle-source.py> <sealed-reference.jsonl> <producer.jsonl>
The independent oracle source is pinned separately. No producer code is used.
"""
import argparse
import importlib.util
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

GRAM_TOL = 1e-10
TRACE_TOL = 1e-9


def read_rows(path):
    def invalid_constant(value):
        raise ValueError(f"nonfinite JSON constant {value}")

    def finite(value):
        if isinstance(value, float):
            return math.isfinite(value)
        if isinstance(value, dict):
            return all(finite(x) for x in value.values())
        if isinstance(value, list):
            return all(finite(x) for x in value)
        return True

    rows = []
    for line in Path(path).read_text().splitlines():
        row = json.loads(line, parse_constant=invalid_constant)
        if not finite(row):
            raise ValueError("record contains nonfinite data")
        rows.append(row)
    return rows


def load_oracle(path):
    spec = importlib.util.spec_from_file_location("sealed_cpu_oracle", path)
    oracle = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(oracle)
    return oracle


def insert_unique(destination, key, row):
    if key in destination:
        raise ValueError(f"duplicate record {key}")
    destination[key] = row


class Producer:
    def __init__(self, rows):
        self.header = {}
        self.singleton = {}
        self.merges = {}
        self.multiplets = defaultdict(dict)
        self.arrays = {}
        self.traces = {}
        self.ratios = {}
        self.allocations = {}
        self.skips = {}
        for row in rows:
            kind = row["type"]
            if kind in {"header", "initial", "decision"}:
                insert_unique(self.singleton, kind, row)
            elif kind == "merge":
                insert_unique(self.merges, row["case"], row)
            elif kind == "multiplet":
                insert_unique(self.multiplets[row["case"]], row["item"], row)
            elif kind == "array":
                values = np.asarray(row["values"], dtype=np.float64)
                if values.size != row["rows"] * row["cols"]:
                    raise ValueError("array payload size mismatch")
                insert_unique(self.arrays, (row["case"], row["field"]),
                              values.reshape(row["rows"], row["cols"]))
            elif kind == "trace":
                insert_unique(self.traces, (row["case"], row["physical_y"]), row)
            elif kind == "trace_ratio":
                insert_unique(self.ratios, row["case"], row)
            elif kind == "allocation":
                insert_unique(self.allocations, row["case"], row)
            elif kind == "skip":
                insert_unique(self.skips, row["case"], row)
            else:
                raise ValueError(f"unknown record type {kind}")
        if not self.singleton["decision"]["pass"]:
            raise ValueError("producer decision failed")
        self.header = self.singleton["header"]
        self.ell = self.header["ell"]
        self.beta = self.header["beta"]
        self.cap = self.header["cap"]
        self.dim = (self.ell + 1) ** 2
        self.full = self.cap >= self.dim ** 2
        if self.dim != self.header["D"]:
            raise ValueError("wrong header dimension")
        if self.ell not in (1, 2) or self.beta not in (0.1, 0.3, 0.8, 1.2):
            raise ValueError("unregistered character cutoff or coupling")
        if self.cap not in (8, 16, 24, self.dim ** 2):
            raise ValueError("unregistered rank cap")
        expected = {"v", "h"}
        if not (self.full and self.ell == 2):
            expected |= {"vh", "hv"}
        wanted_skips = {"v-alternate", "h-alternate"} if self.full and self.ell == 2 else set()
        if set(self.skips) != wanted_skips:
            raise ValueError("skipped cases differ from registration")
        if set(self.merges) != expected or set(self.ratios) != expected:
            raise ValueError("merge or ratio records do not cover expected cases")
        if set(self.allocations) != expected or set(self.multiplets) != expected:
            raise ValueError("allocation or multiplet records incomplete")
        wanted_traces = {(case, p) for case in expected | {"initial"} for p in (2, 4)}
        if set(self.traces) != wanted_traces:
            raise ValueError("trace records incomplete")

    def labels(self, name):
        data = self.multiplets[name]
        if sorted(data) != list(range(len(data))):
            raise ValueError(f"noncontiguous multiplet item indices in {name}")
        return [data[i] for i in range(len(data))]

    def arr(self, case, field, rows, cols):
        result = self.arrays[case, field]
        if result.shape != (rows, cols):
            raise ValueError(f"array shape mismatch in {case}, {field}")
        return result


class Checks:
    def __init__(self):
        self.records = []

    def check(self, name, value, tolerance):
        value = float(value)
        ok = math.isfinite(value) and abs(value) <= tolerance
        self.records.append((name, value, tolerance, ok))

    def relative(self, name, observed, expected, tolerance):
        self.check(name, np.linalg.norm(observed - expected)
                   / max(1e-300, np.linalg.norm(expected)), tolerance)

    def spectral(self, name, observed, expected, scale):
        if observed.shape != expected.shape:
            raise ValueError(f"spectral shape mismatch in {name}")
        self.check(name, np.max(np.abs(np.sort(observed) - np.sort(expected)))
                   / max(1e-300, scale), GRAM_TOL)

    def result(self):
        bad = [dict(name=n, error=x, tolerance=t) for n, x, t, ok in self.records if not ok]
        scaled = [abs(x)/t for _, x, t, _ in self.records if t > 0]
        exact_failures = [name for name, x, t, ok in self.records if t == 0 and not ok]
        return {
            "checks": len(self.records),
            "failures": bad,
            "exact_failures": exact_failures,
            "max_scaled_error": max(scaled, default=0.0),
            "pass": not bad,
        }


def angular_control(oracle, checks, tensor, dim, generators, spins, prod, case, first, sealed):
    dx, _, dy, _ = tensor.shape
    if dx != dim:
        raise ValueError("pilot's paired leg must be the original character leg")
    n = dx ** 2
    raw = oracle.merge_vertical(tensor)
    flat = raw.reshape(n, -1)
    gram = flat @ flat.T
    scale = np.linalg.norm(gram)
    record = prod.merges[case]
    if not record["pass"] or record["dx"] != dx or record["dy"] != dy:
        raise ValueError(f"producer merge geometry/gate failed in {case}")
    checks.relative(case + "/gram", prod.arr(case, "gram", n, n), gram, GRAM_TOL)
    checks.relative(case + "/gram_norm", record["gram_norm"], scale, GRAM_TOL)

    expected, commutator, wrong, magnetic = oracle.coupled_spectrum(gram, spins, generators)
    checks.check(case + "/cpu_gram_commutator", commutator, GRAM_TOL)
    checks.check(case + "/cpu_magnetic", magnetic, GRAM_TOL)
    labels = prod.labels(case)
    rank = record["rank"]
    if rank > min(n, prod.cap) or rank < 1:
        raise ValueError(f"invalid kept rank in {case}")
    if sum(row["cost"] for row in labels) != n:
        raise ValueError("multiplet dimensions do not span paired space")
    if sum(row["cost"] for row in labels if row["kept"]) != rank:
        raise ValueError("selected multiplet dimensions do not equal rank")
    if any(row["cost"] != 2*row["J"]+1 or row["parity"] not in (-1, 1) for row in labels):
        raise ValueError("invalid representation label")

    observed_by_label = defaultdict(list)
    expected_by_label = defaultdict(list)
    for row in labels:
        observed_by_label[row["J"], row["parity"]].append(row["eig"])
    for j, parity, _, eig in expected:
        expected_by_label[j, parity].append(eig)
    if observed_by_label.keys() != expected_by_label.keys():
        raise ValueError("representation labels differ from independent Casimir")
    for key in expected_by_label:
        checks.spectral(f"{case}/multiplets/{key}", np.asarray(observed_by_label[key]),
                        np.asarray(expected_by_label[key]), scale)
    dense = np.linalg.eigvalsh((gram + gram.T) / 2)
    checks.spectral(case + "/dense_spectrum", prod.arr(case, "dense_gram_spectrum", 1, n)[0],
                    dense, scale)
    total = sum((2*j+1)*max(eig,0.0) for j, parity, copy, eig in expected)
    cpu_rank, value = oracle.optimal_weight(expected, min(prod.cap, n))
    if prod.cap >= n:
        cpu_rank, value = n, total
    checks.check(case + "/optimal_rank", rank-cpu_rank, 0)
    checks.relative(case + "/optimal_weight", record["retained_fraction"], value/total, TRACE_TOL)
    checks.relative(case + "/total_weight", record["total_weight"], total, TRACE_TOL)

    if first:
        sealed_multiplets = defaultdict(list)
        for j, parity, copy, eig in sealed["multiplets"]:
            sealed_multiplets[j, parity].append(eig)
        if sealed_multiplets.keys() != observed_by_label.keys():
            raise ValueError("sealed multiplet labels differ")
        for key in sealed_multiplets:
            checks.spectral(f"{case}/sealed/{key}", np.asarray(observed_by_label[key]),
                            np.asarray(sealed_multiplets[key]), scale)
        target = next((x for x in sealed["rank_rows"] if x["cap"] == min(prod.cap,n)), None)
        if target is None and prod.cap >= n:
            target = {"cap": n, "rank": n, "retained_fraction": 1.0}
        if target is None:
            raise ValueError("no sealed rank target")
        checks.check(case + "/sealed_rank", rank-target["rank"], 0)
        checks.relative(case + "/sealed_weight", record["retained_fraction"],
                        target["retained_fraction"], TRACE_TOL)

    coupling = prod.arr(case, "coupling", n, n)
    checks.relative(case + "/coupling_orth", coupling.T @ coupling, np.eye(n), GRAM_TOL)
    U = prod.arr(case, "isometry", n, rank)
    checks.relative(case + "/isometry_orth", U.T @ U, np.eye(rank), GRAM_TOL)
    identity = np.eye(dim)
    joint = [np.kron(g, identity) + np.kron(identity, g) for g in generators]
    casimir = -sum(g @ g for g in joint)
    parity = (-1) ** (np.repeat(spins, dim) + np.tile(spins, dim))

    # Full coupled basis label spaces and individual retained multiplet subspaces.
    # A projector commutator avoids dependence on arbitrary magnetic phases.
    base = 0
    for (j, sign), values in sorted(expected_by_label.items()):
        count = len(values) * (2*j+1)
        cols = coupling[:, base:base+count]
        checks.check(f"{case}/coupling_Casimir/{j},{sign}",
                     np.linalg.norm(casimir @ cols-j*(j+1)*cols)
                     / max(1.0, j*(j+1)*np.sqrt(count)), GRAM_TOL)
        checks.relative(f"{case}/coupling_parity/{j},{sign}", parity[:,None]*cols,
                        sign*cols, GRAM_TOL)
        base += count
    if base != n:
        raise ValueError("coupled basis label counts inconsistent")

    base = 0
    for row in labels:
        if not row["kept"]:
            continue
        j, sign, d, eig = row["J"], row["parity"], row["cost"], row["eig"]
        cols = U[:, base:base+d]
        subspace = cols @ cols.T
        checks.check(f"{case}/eig_equation/{base}",
                     np.linalg.norm(gram @ cols-eig*cols) / max(1e-300, scale), GRAM_TOL)
        checks.check(f"{case}/Casimir/{base}",
                     np.linalg.norm(casimir @ cols-j*(j+1)*cols)
                     / max(1.0,j*(j+1)*np.sqrt(d)), GRAM_TOL)
        checks.relative(f"{case}/parity/{base}", parity[:,None]*cols, sign*cols, GRAM_TOL)
        for i, gen in enumerate(joint):
            checks.check(f"{case}/projector_commutator/{base}/{i}",
                         np.linalg.norm(gen @ subspace-subspace @ gen)/np.sqrt(d), GRAM_TOL)
        base += d
    if base != rank:
        raise ValueError("isometry columns inconsistent with selected multiplets")

    # CPU contraction from actual six-index merged tensor and matching U.
    # It deliberately reconstructs both faces from U, rather than using the
    # CUDA producer's permutation/partial-projector implementation.
    left = (U.T @ flat).reshape(rank,n,dy,dy)
    compressed = np.tensordot(left, U, axes=(1,0)).transpose(0,3,1,2)
    return compressed


def traces(oracle, checks, prod, tensor, case, bx, by, orig=None):
    values = {}
    for p in (2,4):
        width,height = 2//bx,p//by
        if width == 1:
            matrix = np.einsum("iiyz->yz", tensor)
        elif width == 2:
            matrix = oracle.row_transfer(tensor)
        else:
            raise ValueError("unexpected block width")
        trace = float(np.trace(np.linalg.matrix_power(matrix, height)))
        spec = np.linalg.eigvalsh((matrix+matrix.T)/2)
        asym = np.linalg.norm(matrix-matrix.T)/max(1e-300,np.linalg.norm(matrix))
        output = prod.traces[case,p]
        if output["width_blocks"] != width or output["height_blocks"] != height:
            raise ValueError("physical trace geometry mismatch")
        if output["transfer_dim"] != matrix.shape[0] or output["scale"] != 1:
            raise ValueError("trace dimensions or scales mismatch")
        checks.relative(f"{case}/Z_{p}", output["Z"], trace, TRACE_TOL)
        checks.check(f"{case}/asym_{p}", output["asym"]-asym, GRAM_TOL)
        checks.spectral(f"{case}/transfer_spectrum_{p}",
                        prod.arr(f"{case}-2x{p}", "signed_transfer_spectrum",1,len(spec))[0],
                        spec, np.linalg.norm(matrix))
        values[p] = trace
        if orig is not None:
            if not prod.ratios[case]["pass"]:
                raise ValueError(f"producer trace gate failed in {case}")
            checks.relative(f"{case}/trace_ratio_{p}",
                            prod.ratios[case][f"ratio2{p}"], trace/orig[p], TRACE_TOL)
            if prod.full:
                checks.check(f"{case}/uncompressed_direct_{p}", trace/orig[p]-1, GRAM_TOL)
    return values


def compare(args):
    oracle = load_oracle(args.oracle_source)
    prod = Producer(read_rows(args.producer))
    sealed_rows = read_rows(args.sealed_reference)
    selected = [r for r in sealed_rows if r["beta"] == prod.beta and r["ell"] == prod.ell]
    if len(selected) != 1:
        raise ValueError("missing or duplicate sealed case")
    sealed = selected[0]
    checks = Checks()
    polys = oracle.real_harmonics(prod.ell)
    matrices = [oracle.generator(polys, a, b) for a,b in [(0,1),(1,2),(2,0)]]
    spins = np.repeat(np.arange(prod.ell+1),[2*j+1 for j in range(prod.ell+1)])
    tensor = oracle.initial_tensor(prod.beta,prod.ell,polys)
    dim=prod.dim
    checks.relative("initial/tensor",
                    prod.arr("initial","tensor",dim**2,dim**2).reshape([dim]*4),
                    tensor, GRAM_TOL)
    initial = traces(oracle,checks,prod,tensor,"initial",1,1)
    checks.relative("sealed/Z_2x2", initial[2], sealed["Z_2x2"], GRAM_TOL)
    checks.relative("sealed/Z_2x4", initial[4], sealed["Z_2x4"], GRAM_TOL)
    for case, swap in [("v",False),("h",True)]:
        start=tensor.transpose(2,3,0,1) if swap else tensor
        merged=angular_control(oracle,checks,start,dim,matrices,spins,prod,case,True,sealed)
        if swap:
            merged=merged.transpose(2,3,0,1)
        traces(oracle,checks,prod,merged,case,2 if swap else 1,1 if swap else 2,initial)
        alternate = "hv" if swap else "vh"
        if alternate not in prod.merges:
            continue
        start=merged if swap else merged.transpose(2,3,0,1)
        second=angular_control(oracle,checks,start,dim,matrices,spins,prod,
                               alternate,False,sealed)
        if not swap:
            second=second.transpose(2,3,0,1)
        traces(oracle,checks,prod,second,alternate,2,2,initial)
    result=checks.result()
    result.update(beta=prod.beta,ell=prod.ell,cap=prod.cap)
    return result


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("oracle_source")
    parser.add_argument("sealed_reference")
    parser.add_argument("producer")
    args=parser.parse_args()
    result=compare(args)
    print(json.dumps(result,sort_keys=True,allow_nan=False))
    return 0 if result["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
