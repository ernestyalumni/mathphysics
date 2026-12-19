#!/usr/bin/env python3
"""Lossless binary CSR export and stored magnetic-image correction check."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from math import fsum, isfinite
from pathlib import Path
import json
import struct


INPUT_HASHES = {
    "graph1.json": "8a6ead2817f3c6b440d06fbc76a0c8cc9a3f09f879359f1a3d97dc18a882e960",
    "graph2.json": "12250299fbd3e5269052c6d00d9b3f8b7cd54160cc2a61f4d94cb4305ed8e43e",
    "summary.json": "33ab5a10e0f02aa6ac260b4eac69c550a62d356557f9435ad36244d22a04530b",
}
FORMAT_CODES = {"uint64": "Q", "uint32": "I", "float64": "d"}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def json_file(path, value):
    with path.open("w") as handle:
        json.dump(value, handle, sort_keys=True, separators=(",", ":"))
        handle.write("\n")


def write_array(directory, name, dtype, values):
    path = directory / name
    fmt = FORMAT_CODES[dtype]
    data = struct.pack("<" + fmt * len(values), *values)
    path.write_bytes(data)
    return dict(file=name, dtype=dtype, count=len(values),
                bytes=len(data), sha256=sha256(data).hexdigest())


def read_array(directory, artifact):
    path = directory / artifact["file"]
    fmt = "<" + FORMAT_CODES[artifact["dtype"]]
    raw = path.read_bytes()
    assert len(raw) == artifact["bytes"] == artifact["count"] * struct.calcsize(fmt)
    assert sha256(raw).hexdigest() == artifact["sha256"]
    return [value for value, in struct.iter_unpack(fmt, raw)]


def build_csr(nrows, ncols, entries):
    rows = [[] for _ in range(nrows)]
    seen = set()
    for i, j, value in entries:
        assert 0 <= i < nrows and 0 <= j < ncols and isfinite(value)
        assert (i, j) not in seen
        seen.add((i, j))
        rows[i].append((j, value))
    pointer = [0]
    indices = []
    values = []
    for row in rows:
        for j, value in sorted(row):
            indices.append(j)
            values.append(value)
        pointer.append(len(indices))
    return pointer, indices, values


def export_csr(directory, prefix, nrows, ncols, entries, electric):
    assert len(electric) == nrows
    pointer, indices, values = build_csr(nrows, ncols, entries)
    return dict(rows=nrows, columns=ncols, stored_entries=len(values), arrays=dict(
        rowptr=write_array(directory, prefix + ".rowptr.u64le", "uint64", pointer),
        colind=write_array(directory, prefix + ".colind.u32le", "uint32", indices),
        values=write_array(directory, prefix + ".values.f64le", "float64", values),
        electric=write_array(directory, prefix + ".electric.f64le", "float64", electric)
    ))


def decode_csr(directory, matrix):
    p = read_array(directory,matrix["arrays"]["rowptr"])
    col = read_array(directory,matrix["arrays"]["colind"])
    val = read_array(directory,matrix["arrays"]["values"])
    electric = read_array(directory,matrix["arrays"]["electric"])
    assert len(p) == matrix["rows"] + 1 and p[0] == 0 and p[-1] == len(val)
    assert len(col) == len(val) == matrix["stored_entries"]
    assert len(electric) == matrix["rows"]
    decoded = {}
    for i, (start,end) in enumerate(zip(p,p[1:])):
        assert end >= start
        last = -1
        for k in range(start,end):
            assert last < col[k] < matrix["columns"]
            last = col[k]
            decoded[i,col[k]] = val[k]
    return decoded, electric, (p,col,val)


def floats_identical(a,b):
    return struct.pack("<d",a) == struct.pack("<d",b)


def exact_roundtrip(entries, decoded):
    source = {(i,j):v for i,j,v in entries}
    return (len(source) == len(entries) and source.keys() == decoded.keys()
            and all(floats_identical(v,decoded[k]) for k,v in source.items()))


def symmetry_residual(matrix):
    return max((abs(v-matrix.get((j,i),0.0)) for (i,j),v in matrix.items()),
               default=0.0)


def direct_product(n, entries, x):
    rows = [[] for _ in range(n)]
    for i,j,v in entries:
        rows[i].append(v*x[j])
    return [fsum(row) for row in rows]


def csr_product(data,x):
    p,col,val = data
    return [fsum(val[k]*x[col[k]] for k in range(start,end))
            for start,end in zip(p,p[1:])]


def max_vector_difference(a,b):
    assert len(a) == len(b)
    return max((abs(x-y) for x,y in zip(a,b)),default=0.0)


def state_key(s):
    return tuple(s["labels"]),tuple(s["intertwiners"])


def export_graph(input_dir, output_dir, nx, summary):
    graph = json.loads((input_dir/f"graph{nx}.json").read_text())
    directory = output_dir/f"cube{nx}"
    directory.mkdir(parents=True,exist_ok=True)
    n = len(graph["states"])
    primary = export_csr(directory,"magnetic",n,n,graph["matrix"],
                         [s["K"] for s in graph["states"]])
    raw_state_records = {}
    for image in graph["full_images"]:
        for item in image:
            state = item["state"]
            key = state_key(state)
            if key in raw_state_records:
                assert raw_state_records[key] == state
            raw_state_records[key] = state
    image_states = [raw_state_records[k] for k in sorted(raw_state_records)]
    row_ids = {state_key(s):i for i,s in enumerate(image_states)}
    image_entries = []
    for column,image in enumerate(graph["full_images"]):
        for item in image:
            i = row_ids[state_key(item["state"])]
            image_entries.append([i,column,item["amplitude"]])
    images = export_csr(directory,"band-images",len(image_states),
                        len(graph["full_images"]),image_entries,
                        [s["K"] for s in image_states])

    metadata = dict(nx=nx,vertices=graph["vertices"],edges=graph["edges"],
                    faces=graph["faces"],states=graph["states"],
                    vacuum_index=graph["vacuum_index"],band_indices=graph["band_indices"],
                    band_phases=graph["band_phases"],image_row_states=image_states,
                    image_columns=["vacuum"]+list(range(len(graph["band_indices"]))))
    metadata_path = directory/"basis.json"
    json_file(metadata_path,metadata)

    decoded,electric,csr = decode_csr(directory,primary)
    bdecoded,electric_b,bcsr = decode_csr(directory,images)
    magnetic_roundtrip = exact_roundtrip(graph["matrix"],decoded)
    images_roundtrip = exact_roundtrip(image_entries,bdecoded)
    electric_roundtrip = (all(floats_identical(s["K"],e) for s,e in zip(graph["states"],electric))
                          and all(floats_identical(s["K"],e) for s,e in zip(image_states,electric_b)))
    source_symmetry = symmetry_residual({(i,j):v for i,j,v in graph["matrix"]})
    decoded_symmetry = symmetry_residual(decoded)
    vector = [((i % 13)-6)/7 for i in range(n)]
    direct = direct_product(n,graph["matrix"],vector)
    product_csr = csr_product(csr,vector)
    spmv_error = max_vector_difference(direct,product_csr)
    h_direct = [k*x - 0.1*y for k,x,y in zip(electric,vector,direct)]
    h_csr = [k*x - 0.1*y for k,x,y in zip(electric,vector,product_csr)]
    h_error = max_vector_difference(h_direct,h_csr)

    by_image_row = defaultdict(dict)
    for (i,j),value in bdecoded.items():
        by_image_row[i][j] = value
    resolved_rows = {i for i,row in by_image_row.items()
                     if any(abs(v)>1e-14 for v in row.values())}
    outside = {i for i,s in enumerate(image_states) if max(s["labels"])>1}
    outside_resolved = outside & resolved_rows
    number_band = len(graph["band_indices"])
    correction_terms = [[[] for _ in range(number_band)] for _ in range(number_band)]
    outside_vacuum = max((abs(bdecoded.get((i,0),0.0)) for i in outside), default=0.0)
    for i in sorted(outside):
        energy = electric_b[i]
        assert energy > 6
        row = by_image_row[i]
        for a,va in row.items():
            if a == 0:
                continue
            for b,vb in row.items():
                if b:
                    correction_terms[a-1][b-1].append(-va*vb/(energy-6))
    correction = [[fsum(terms) for terms in row] for row in correction_terms]
    adjacency = summary["adjacency"]
    exact = [[(-1/40 - 3*sum(adjacency[a])/112) if a==b else -3*adjacency[a][b]/112
              for b in range(number_band)] for a in range(number_band)]
    difference = [[full-base for full,base in zip(rf,r1)]
                  for rf,r1 in zip(summary["full_gap"],summary["j1_gap"])]
    correction_error = max(abs(v-w) for row,goal in zip(correction,exact)
                           for v,w in zip(row,goal))
    difference_error = max(abs(v-w) for row,goal in zip(correction,difference)
                           for v,w in zip(row,goal))

    results = dict(nx=nx, nrows=n, nonzero_entries=primary["stored_entries"],
                   raw_reachable=len(image_states), resolved_reachable=len(resolved_rows),
                   raw_outside=len(outside), resolved_outside=len(outside_resolved),
                   magnetic_roundtrip=magnetic_roundtrip,
                   images_roundtrip=images_roundtrip,electric_roundtrip=electric_roundtrip,
                   source_symmetry_residual=source_symmetry,
                   decoded_symmetry_residual=decoded_symmetry,spmv_residual=spmv_error,
                   hamiltonian_spmv_residual=h_error, correction=correction,
                   correction_exact_residual=correction_error,
                   correction_full_minus_j1_residual=difference_error,
                   outside_vacuum_max=outside_vacuum)
    results["passed"] = (
        magnetic_roundtrip and images_roundtrip and electric_roundtrip
        and n == {1:32,2:868}[nx] and primary["stored_entries"] == {1:192,2:9992}[nx]
        and len(resolved_rows) == {1:40,2:111}[nx]
        and len(outside_resolved) == {1:18,2:39}[nx]
        and decoded_symmetry == source_symmetry and spmv_error <= 1e-12 and h_error <= 1e-12
        and correction_error <= 1e-10 and difference_error <= 1e-10 and outside_vacuum <= 1e-10)
    manifest = dict(schema="N30A-signed-CSR-v1", generated_from=INPUT_HASHES[f"graph{nx}.json"],
                    byte_order="little", layout="row-major CSR with zero-based columns",
                    normalization="K=sum n(n+2)/2; H(u)=K-u*M",
                    primary=primary, band_images=images,
                    metadata=dict(file=metadata_path.name,bytes=metadata_path.stat().st_size,
                                  sha256=digest(metadata_path)),checks=results)
    path = directory/"manifest.json"
    json_file(path,manifest)
    return results,dict(nx=nx,manifest_sha256=digest(path))


def main():
    parser = ArgumentParser()
    parser.add_argument("--input-dir",type=Path,required=True)
    parser.add_argument("--output-dir",type=Path,required=True)
    args = parser.parse_args()
    assert all(digest(args.input_dir/name) == expected
               for name,expected in INPUT_HASHES.items())
    summary = json.loads((args.input_dir/"summary.json").read_text())
    args.output_dir.mkdir(parents=True,exist_ok=True)
    results = []
    manifests = []
    for nx,old_result in enumerate(summary["results"],1):
        result,manifest = export_graph(args.input_dir,args.output_dir,nx,old_result)
        results.append(result)
        manifests.append(manifest)
    overall = dict(schema="N30A-CSR-export-check-v1", manifests=manifests,
                   results=results, passed=all(r["passed"] for r in results))
    print(json.dumps(overall,sort_keys=True,indent=2))
    return 0 if overall["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
