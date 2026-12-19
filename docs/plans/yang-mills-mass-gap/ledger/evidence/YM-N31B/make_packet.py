#!/usr/bin/env python3
"""Authenticate N30A files and package the signed CSR for the CUDA reader."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import struct


MANIFESTS = {
    "cube1": "a1fc1e8bb56fd2268b58d06de55963cb371adb5d110603c627996f2cf7ade8a6",
    "cube2": "464ed145f444ff1d4ca079c65f55d78414e3de43777842b0c299fc53f4a2631b",
}
MAGIC = b"N31Bv001"
HEADER = struct.Struct("<8sIIQ")
FORMATS = {
    "rowptr": ("Q", "uint64"),
    "colind": ("I", "uint32"),
    "values": ("d", "float64"),
    "electric": ("d", "float64"),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_file(directory, spec):
    name = spec["file"]
    require(Path(name).name == name, "manifest filename must be local")
    data = (directory / name).read_bytes()
    require(len(data) == spec["bytes"], f"byte-length mismatch: {name}")
    require(digest(data) == spec["sha256"], f"digest mismatch: {name}")
    return data


def decode_csr(directory, spec):
    rows, cols, nnz = spec["rows"], spec["columns"], spec["stored_entries"]
    require(rows > 0 and cols > 0 and nnz > 0, "empty matrix")
    expected_counts = {
        "rowptr": rows + 1, "colind": nnz, "values": nnz, "electric": rows,
    }
    arrays = {}
    for key, (fmt, dtype) in FORMATS.items():
        item = spec["arrays"][key]
        require(item["dtype"] == dtype and item["count"] == expected_counts[key],
                f"array type or count: {key}")
        arrays[key] = struct.unpack(
            f"<{expected_counts[key]}{fmt}", read_file(directory, item)
        )
    pointers, columns, values = (
        arrays["rowptr"], arrays["colind"], arrays["values"]
    )
    require(pointers[0] == 0 and pointers[-1] == nnz, "bad CSR boundary")
    require(all(a <= b <= nnz for a, b in zip(pointers, pointers[1:])),
            "bad CSR pointer sequence")
    for begin, end in zip(pointers, pointers[1:]):
        indices = columns[begin:end]
        require(all(0 <= col < cols for col in indices), "column out of bounds")
        require(all(a < b for a, b in zip(indices, indices[1:])),
                "duplicate or nonascending column")
    require(all(math.isfinite(v) for v in values), "nonfinite coefficient")
    require(all(math.isfinite(v) for v in arrays["electric"]),
            "nonfinite electric diagonal")
    return rows, cols, arrays


def label_data(states, electric, edges, max_spin):
    require(len(states) == len(electric), "state count")
    keys, one, two, energy2 = [], [], [], []
    for state, energy in zip(states, electric):
        labels = state["labels"]
        require(len(labels) == len(edges), "label length")
        require(all(type(n) is int and 0 <= n <= max_spin for n in labels),
                "invalid twice-spin label")
        k2 = sum(n * (n + 2) for n in labels)
        require(2 * energy == k2 and 2 * state["K"] == k2, "inconsistent energy")
        require(sum(labels) % 2 == 0, "odd total twice-spin")
        keys.append((tuple(labels), tuple(state["intertwiners"])))
        one.append(labels.count(1))
        two.append(labels.count(2))
        energy2.append(k2)
    require(len(set(keys)) == len(keys), "duplicate physical state")
    return one, two, energy2


def packet(rows, cols, pointers, indices, amplitudes, one, two, energy2):
    parts = [HEADER.pack(MAGIC, rows, cols, len(indices))]
    for values, fmt in ((pointers, "Q"), (indices, "I"), (amplitudes, "d"),
                        (one, "I"), (two, "I"), (energy2, "I")):
        parts.append(struct.pack(f"<{len(values)}{fmt}", *values))
    return b"".join(parts)


def verify_graph(directory, expected):
    manifest_bytes = (directory / "manifest.json").read_bytes()
    require(digest(manifest_bytes) == expected, "unpinned manifest")
    manifest = json.loads(manifest_bytes)
    require(manifest["schema"] == "N30A-signed-CSR-v1"
            and manifest["byte_order"] == "little", "unsupported manifest")
    basis = json.loads(read_file(directory, manifest["metadata"]))
    primary_rows, primary_cols, primary = decode_csr(
        directory, manifest["primary"]
    )
    rows, cols, images = decode_csr(directory, manifest["band_images"])
    require(primary_rows == primary_cols, "primary magnetic matrix not square")
    require(len(basis["states"]) == primary_rows, "primary basis dimension")
    require(len(basis["image_row_states"]) == rows, "image basis dimension")
    faces, edges = basis["faces"], basis["edges"]
    require(cols == len(faces) + 1, "image column count")
    require(basis["image_columns"] == ["vacuum"] + list(range(len(faces))),
            "image columns do not have the pinned order")
    require(len(basis["band_indices"]) == len(faces)
            and len(basis["band_phases"]) == len(faces), "band metadata")
    require(all(phase in (-1, 1) for phase in basis["band_phases"]), "band phase")
    label_data(basis["states"], primary["electric"], edges, 1)
    one, two, energy2 = label_data(
        basis["image_row_states"], images["electric"], edges, 2
    )
    vacuum = basis["states"][basis["vacuum_index"]]
    require(not any(vacuum["labels"]), "vacuum label is not zero")
    edge_index = {frozenset(edge): i for i, edge in enumerate(edges)}
    require(len(edge_index) == len(edges), "duplicate physical edge")
    for face, index in zip(faces, basis["band_indices"]):
        require(len(face) == 4 and len(set(face)) == 4, "invalid face")
        support = {edge_index[frozenset(pair)] for pair in
                   zip(face, face[1:] + face[:1])}
        labels = basis["states"][index]["labels"]
        require(labels == [int(i in support) for i in range(len(edges))],
                "band state does not match physical face")
    for row, (begin, end) in enumerate(
        zip(images["rowptr"], images["rowptr"][1:])
    ):
        for col, value in zip(images["colind"][begin:end],
                              images["values"][begin:end]):
            if value == 0:
                continue
            if col == 0:
                require(one[row] == 4 and two[row] == 0,
                        "vacuum image outside fundamental band")
            else:
                require(not (one[row] == 4 and two[row] == 0),
                        "nonzero first-band self coefficient")
    return packet(rows, cols, images["rowptr"], images["colind"], images["values"],
                  one, two, energy2)


def signed_fixture():
    # Known outer products: vacuum, fundamental loop, outside row, inside row.
    return (
        4, 3, [0, 2, 3, 5, 7], [1, 2, 0, 1, 2, 1, 2],
        [0.5, -0.5, 0.5, 0.5, 0.25, -0.25, -0.5],
        [0, 4, 0, 8], [0, 0, 4, 0], [0, 12, 32, 24],
    )


def write_controls(output):
    args = signed_fixture()
    original = packet(*args)
    controls = {"signed-control.bin": original}
    mutated = bytearray(original)
    values_offset = HEADER.size + 5 * 8 + 7 * 4
    struct.pack_into("<d", mutated, values_offset + 4 * 8, -0.25)
    controls["sign-mutation.bin"] = bytes(mutated)

    def patch(name, offset, fmt, value):
        data = bytearray(original)
        struct.pack_into(fmt, data, offset, value)
        controls[name] = bytes(data)

    ptr_offset = HEADER.size
    col_offset = ptr_offset + 5 * 8
    count_offset = values_offset + 7 * 8
    controls["bad-magic.bin"] = b"X" + original[1:]
    controls["bad-truncated.bin"] = original[:-1]
    controls["bad-trailing.bin"] = original + b"x"
    patch("bad-pointer-start.bin", ptr_offset, "<Q", 1)
    patch("bad-pointer-order.bin", ptr_offset + 2 * 8, "<Q", 1)
    patch("bad-pointer-final.bin", ptr_offset + 4 * 8, "<Q", 6)
    patch("bad-duplicate.bin", col_offset + 4, "<I", 1)
    data = bytearray(original)
    struct.pack_into("<II", data, col_offset, 2, 1)
    controls["bad-unsorted.bin"] = bytes(data)
    patch("bad-column.bin", col_offset + 4, "<I", 3)
    patch("bad-nonfinite.bin", values_offset, "<d", float("nan"))
    patch("bad-energy.bin", count_offset, "<I", 2)
    patch("bad-self.bin", col_offset, "<I", 0)
    for name, data in controls.items():
        (output / name).write_bytes(data)
    return list(controls)


def verify_manifest_failures(source, output):
    # Both mutations are private scratch copies. The source stays untouched.
    target = output / "manifest-corrupt-control"
    shutil.copytree(source, target)
    value_file = target / "band-images.values.f64le"
    data = value_file.read_bytes()
    value_file.write_bytes(bytes([data[0] ^ 1]) + data[1:])
    try:
        verify_graph(target, MANIFESTS["cube1"])
    except ValueError as exc:
        require("digest mismatch" in str(exc), "unexpected corruption failure")
    else:
        raise AssertionError("corrupted array was accepted")

    target = output / "manifest-missing-control"
    shutil.copytree(source, target, ignore=shutil.ignore_patterns("band-images.values.f64le"))
    try:
        verify_graph(target, MANIFESTS["cube1"])
    except FileNotFoundError:
        pass
    else:
        raise AssertionError("missing array was accepted")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=False)
    names = []
    for name, expected in MANIFESTS.items():
        data = verify_graph(args.input_dir / name, expected)
        filename = name + ".bin"
        (args.output_dir / filename).write_bytes(data)
        names.append(filename)
    names += write_controls(args.output_dir)
    verify_manifest_failures(args.input_dir / "cube1", args.output_dir)
    summary = {
        "packets": {name: digest((args.output_dir / name).read_bytes())
                    for name in sorted(names)},
        "manifest_corruption_control": "rejected",
        "manifest_missing_control": "rejected",
    }
    (args.output_dir / "packet-manifest.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
