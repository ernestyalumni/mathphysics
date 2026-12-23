#!/usr/bin/env python3
"""Generate the frozen PAIR1g geometry inventories using integer arithmetic."""

import argparse
import csv
import hashlib
import json
from pathlib import Path


Point = tuple[int, int, int]
GramKey = tuple[int, int, int]
Tetrahedron = tuple[Point, Point, Point, Point]
Face = tuple[int, int, int, int]

EXPECTED_COUNTS = {
    "rectangle_raw": 1708,
    "rectangle_max_screen": 24,
    "rectangle_both_screen": 108,
    "rectangle_directed_raw": 1576,
    "rectangle_directed_keys": 1551,
    "rectangle_degenerate_keys": 110,
    "candidate_cubes": 734,
    "candidate_faces": 2515,
    "candidate_tetrahedra": 10060,
    "retained_tetrahedra": 8266,
    "retained_raw_vertices": 1952,
    "pruned_directed_keys": 1391,
    "pruned_analytic_keys": 400,
    "all_analytic_tetrahedra": 167,
}
EXPECTED_EVEN_ROWS = (6, 15, 28, 45, 66, 91, 120, 147, 104, 104, 104)
EXPECTED_ODD_ROWS = (8, 18, 32, 50, 72, 98, 126, 150, 96, 96)
EXPECTED_CUBE_ROWS = (6, 12, 22, 34, 52, 70, 90, 112, 112, 112, 112)


def gram_key(point: Point) -> GramKey:
    p, q, w = point
    left = p * p
    right = q * q + w * w
    return max(left, right), min(left, right), p * q


def screen(key: GramKey) -> str:
    m, n, _ = key
    if m >= 427:
        return "max"
    if n >= 250:
        return "both"
    return "directed"


def fold(point: Point) -> Point:
    p, q, w = point
    return abs(p), -q if p < 0 else q, abs(w)


def rectangular_points() -> tuple[Point, ...]:
    points = []
    for parity, last_index in ((0, 10), (1, 9)):
        kept_rows = []
        for i in range(last_index + 1):
            p = 2 * i + parity
            if i < 8:
                limit = 2 * i + 2 + parity
            else:
                limit = 14 + parity
            row = [
                (p, q, w)
                for q in range(-limit, limit + 1, 2)
                for w in range(parity, limit + 1, 2)
            ]
            points.extend(row)
            kept_rows.append(
                sum(screen(gram_key(point)) == "directed" for point in row)
            )
        expected = EXPECTED_EVEN_ROWS if parity == 0 else EXPECTED_ODD_ROWS
        require_equal(tuple(kept_rows), expected, f"rectangle parity {parity}")
    return tuple(sorted(points))


def representative_order(point: Point) -> tuple[bool, Point]:
    p, q, w = point
    # Prefer a representative with the longer field first, when present.
    return p * p < q * q + w * w, point


def directed_representatives(points: tuple[Point, ...]) -> dict[GramKey, Point]:
    reps = {}
    for point in points:
        key = gram_key(point)
        if screen(key) != "directed":
            continue
        if key not in reps or representative_order(point) < representative_order(
            reps[key]
        ):
            reps[key] = point
    return reps


def candidate_cubes() -> tuple[Point, ...]:
    cubes = []
    row_counts = []
    for i in range(11):
        before = len(cubes)
        for j in range(-8, 8):
            a = max(j, -j - 1)
            for k in range(8):
                radius_squared = a * a + k * k
                if radius_squared <= (i + 1) ** 2 and (
                    3844 * radius_squared <= 240100
                ):
                    cubes.append((i, j, k))
        row_counts.append(len(cubes) - before)
    require_equal(tuple(row_counts), EXPECTED_CUBE_ROWS, "cube r layers")
    return tuple(cubes)


def candidate_faces(cubes: tuple[Point, ...]) -> tuple[Face, ...]:
    faces = set()
    for cube in cubes:
        for axis in range(3):
            for step in (0, 1):
                face = list(cube)
                face[axis] += step
                faces.add((axis, *face))
    return tuple(sorted(faces))


def tetrahedra_at_face(face: Face) -> tuple[Tetrahedron, ...]:
    axis, *lower = face
    transverse = [j for j in range(3) if j != axis]
    b, c = transverse
    face_base = [2 * value for value in lower]

    center = [2 * lower[j] + (j != axis) for j in range(3)]
    negative = center.copy()
    positive = center.copy()
    negative[axis] -= 1
    positive[axis] += 1
    centers = tuple(negative), tuple(positive)

    corners = []
    for db, dc in ((0, 0), (2, 0), (2, 2), (0, 2)):
        corner = face_base.copy()
        corner[b] += db
        corner[c] += dc
        corners.append(tuple(corner))

    return tuple(
        tuple(sorted((*centers, corners[j], corners[(j + 1) % 4])))
        for j in range(4)
    )


def bounding_box_may_meet_domain(tetrahedron: Tetrahedron) -> bool:
    lo = [min(point[j] for point in tetrahedron) for j in range(3)]
    hi = [max(point[j] for point in tetrahedron) for j in range(3)]
    if hi[0] < 0 or 31 * lo[0] > 640 or hi[2] < 0:
        return False
    min_abs_u = max(lo[1], -hi[1], 0)
    min_v = max(lo[2], 0)
    minimum_transverse_squared = 961 * (min_abs_u**2 + min_v**2)
    allowed_squared = min(961 * hi[0] ** 2, 409600, 240100)
    return minimum_transverse_squared <= allowed_squared


def require_equal(actual, expected, description: str) -> None:
    if actual != expected:
        raise ValueError(f"{description}: expected {expected!r}, got {actual!r}")


def write_csv(path: Path, header: tuple[str, ...], rows) -> dict:
    row_count = 0
    with path.open("x", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            writer.writerow(row)
            row_count += 1
    return {"rows": row_count, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def point_rows(points: tuple[Point, ...]):
    # Rows are sorted by the first three fields, the raw or folded vertex.
    for point in points:
        key = gram_key(point)
        yield (*point, *key, screen(key))


def run(out_dir: Path) -> None:
    # Reserve an empty output directory before any computation or writes.
    out_dir.mkdir(parents=False, exist_ok=False)

    rectangle = rectangular_points()
    rectangle_set = set(rectangle)
    require_equal(len(rectangle_set), len(rectangle), "unique rectangular points")
    reps = directed_representatives(rectangle)
    cubes = candidate_cubes()
    faces = candidate_faces(cubes)
    all_tetrahedra = tuple(
        sorted(tetra for face in faces for tetra in tetrahedra_at_face(face))
    )
    require_equal(
        len(set(all_tetrahedra)), len(all_tetrahedra), "unique candidate tetrahedra"
    )
    retained = tuple(
        tetra for tetra in all_tetrahedra if bounding_box_may_meet_domain(tetra)
    )
    raw_vertices = tuple(sorted({point for tetra in retained for point in tetra}))

    pruned_keys = set()
    analytic_keys = set()
    for point in raw_vertices:
        key = gram_key(point)
        if screen(key) == "directed":
            if fold(point) not in rectangle_set or key not in reps:
                raise ValueError(f"nonanalytic vertex outside rectangle: {point}")
            pruned_keys.add(key)
        else:
            analytic_keys.add(key)

    counts = {
        "rectangle_raw": len(rectangle),
        "rectangle_max_screen": sum(
            screen(gram_key(p)) == "max" for p in rectangle
        ),
        "rectangle_both_screen": sum(
            screen(gram_key(p)) == "both" for p in rectangle
        ),
        "rectangle_directed_raw": sum(
            screen(gram_key(p)) == "directed" for p in rectangle
        ),
        "rectangle_directed_keys": len(reps),
        "rectangle_degenerate_keys": sum(m * n == t * t for m, n, t in reps),
        "candidate_cubes": len(cubes),
        "candidate_faces": len(faces),
        "candidate_tetrahedra": len(all_tetrahedra),
        "retained_tetrahedra": len(retained),
        "retained_raw_vertices": len(raw_vertices),
        "pruned_directed_keys": len(pruned_keys),
        "pruned_analytic_keys": len(analytic_keys),
        "all_analytic_tetrahedra": sum(
            all(screen(gram_key(p)) != "directed" for p in tetra)
            for tetra in retained
        ),
    }
    require_equal(counts, EXPECTED_COUNTS, "registered geometry counts")
    vertex_header = ("p", "q", "w", "m", "n", "t", "screen")
    key_header = ("m", "n", "t", "p", "q", "w")
    tetra_header = tuple(f"{coordinate}{j}" for j in range(4) for coordinate in "pqw")

    inventories = {
        "rect_raw.csv": (vertex_header, point_rows(rectangle)),
        "raw_vertices.csv": (vertex_header, point_rows(raw_vertices)),
        "rect_nodes.csv": (
            key_header,
            ((*key, *reps[key]) for key in sorted(reps)),
        ),
        "pruned_nodes.csv": (
            key_header,
            ((*key, *reps[key]) for key in sorted(pruned_keys)),
        ),
        "analytic_keys.csv": (
            ("m", "n", "t", "screen"),
            ((*key, screen(key)) for key in sorted(analytic_keys)),
        ),
        "tetrahedra.csv": (
            tetra_header,
            (tuple(value for point in tetra for value in point) for tetra in retained),
        ),
    }
    files = {}
    expected_file_rows = {
        "rect_raw.csv": counts["rectangle_raw"],
        "raw_vertices.csv": counts["retained_raw_vertices"],
        "rect_nodes.csv": counts["rectangle_directed_keys"],
        "pruned_nodes.csv": counts["pruned_directed_keys"],
        "analytic_keys.csv": counts["pruned_analytic_keys"],
        "tetrahedra.csv": counts["retained_tetrahedra"],
    }
    for name, (header, rows) in inventories.items():
        files[name] = write_csv(out_dir / name, header, rows)
        require_equal(files[name]["rows"], expected_file_rows[name], name)

    summary = {
        "schema": "YM-PAIR1g-cover-geometry-v1",
        "step": [31, 50],
        "coordinate_scale": [31, 100],
        "beta": [11949, 5000],
        "vertex_upper_target": [1231, 2500],
        "counts": counts,
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "files": files,
    }
    with (out_dir / "summary.json").open("x", encoding="ascii") as stream:
        json.dump(summary, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print(json.dumps(counts, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", required=True, type=Path)
    run(parser.parse_args().out_dir)
