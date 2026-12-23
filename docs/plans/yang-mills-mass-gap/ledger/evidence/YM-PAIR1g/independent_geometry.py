"""Common-schema geometry receipt, using independently frozen corner-set core."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

from independent_geometry_core import build, gram, need


def screen(key):
    large, small, _ = key
    if large >= 427:
        return "max"
    if small >= 250:
        return "both"
    return "directed"


def write_csv(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def representative_key(vertex):
    p, q, w = vertex
    return p * p < q * q + w * w, p, q, w


def node_rows(keys, representative):
    for key in sorted(keys):
        yield (*key, *representative[key])


def raw_rows(vertices):
    for vertex in sorted(vertices):
        key = gram(vertex)
        yield (*vertex, *key, screen(key))


def flat_tet(tet):
    return tuple(component for vertex in tet for component in vertex)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    out = args.output
    out.mkdir(parents=False, exist_ok=False)
    geometry = build()
    raw_header = ["p", "q", "w", "m", "n", "t", "screen"]
    write_csv(out / "rect_raw.csv", raw_header, raw_rows(geometry["rectangle"]))
    write_csv(out / "raw_vertices.csv", raw_header, raw_rows(geometry["vertices"]))
    tet_header = [f"{axis}{i}" for i in range(4) for axis in ("p", "q", "w")]
    write_csv(out / "tetrahedra.csv", tet_header,
              (flat_tet(tet) for tet in sorted(geometry["kept_tets"])))

    # Preserve literal geometry even if a required containment test fails.
    if geometry["missing_rectangle"] or geometry["missing_keys"]:
        with (out / "containment_failure.json").open("x", encoding="utf-8") as fail:
            json.dump({
                "missing_rectangle": sorted(geometry["missing_rectangle"]),
                "missing_keys": sorted(geometry["missing_keys"]),
            }, fail, sort_keys=True, indent=2)
            fail.write("\n")
        raise ValueError("directed geometry containment")

    representative = {}
    for vertex in sorted(geometry["rectangle_live"], key=representative_key):
        representative.setdefault(gram(vertex), vertex)
    need(set(representative) == geometry["rectangle_keys"], "representative keys")
    node_header = ["m", "n", "t", "p", "q", "w"]
    write_csv(out / "rect_nodes.csv", node_header,
              node_rows(geometry["rectangle_keys"], representative))
    write_csv(out / "pruned_nodes.csv", node_header,
              node_rows(geometry["cover_keys"], representative))
    keys = {gram(vertex) for vertex in geometry["vertices"]}
    analytic_keys = keys - geometry["cover_keys"]
    write_csv(out / "analytic_keys.csv", ["m", "n", "t", "screen"],
              ((*key, screen(key)) for key in sorted(analytic_keys)))

    counts = {name: len(items) for name, items in geometry.items()}
    counts["analytic_keys"] = len(analytic_keys)
    hashes = {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
              for path in sorted(out.glob("*.csv"))}
    with (out / "summary.json").open("x", encoding="utf-8") as report:
        json.dump({"counts": counts, "sha256": hashes}, report, sort_keys=True, indent=2)
        report.write("\n")
    print(json.dumps({"counts": counts, "sha256": hashes}, sort_keys=True))


if __name__ == "__main__":
    main()
