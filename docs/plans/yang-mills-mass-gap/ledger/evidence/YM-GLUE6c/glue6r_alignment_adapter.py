#!/usr/bin/env python3
"""Independent geometry gate and one held-out GLUE6r alignment replay."""

import argparse
import csv
import json
import math
from fractions import Fraction as F
from pathlib import Path

from glue6_continuous_alignment import (
    I, Edge, SNAPSHOT_HEADER, MAX_LINKS, chord_interval, conjugate, cost,
    digest, dot, edge_cost, encoded_interval, multiply, normalized_ratio,
    phase, require, sqrt_interval, stereo_unit, chord_interval_from_dot,
    encode_gauges,
)

ROOT = (1, 0, 0, 0, 3)
SEED = 7326060600
ROUND = 1
BETA = 2.3898
START_HEADER = (
    "trial", "round", "seed", "beta", "mode", "start", "initial_link",
    *(f"initial_x{k}" for k in range(4)), *(f"initial_y{k}" for k in range(4)),
    "initial_chord", "terminal_raw_hamming", "terminal_raw_chord",
)
VERTEX_HEADER = ("vertex", "x0", "x1", "x2", "x3", "gauge_free")
DIRECTIONS = tuple(range(4))


def shift(v, direction, step):
    result = list(v)
    result[direction] += step
    return tuple(result)


def ends(e):
    return e[:4], shift(e[:4], e[4], 1)


def plaquette(v, mu, nu):
    return {
        (*v, mu), (*v, nu), (*shift(v, mu, 1), nu), (*shift(v, nu, 1), mu)
    }


def adjacent_plaquettes(e):
    x, mu = e[:4], e[4]
    for nu in DIRECTIONS:
        if nu != mu:
            yield plaquette(x, mu, nu)
            yield plaquette(shift(x, nu, -1), mu, nu)


def neighbors(e):
    return set().union(*adjacent_plaquettes(e)) - {e}


def path_between(e, square):
    """Walk the other three sides of a square from the link tail."""
    current, target = ends(e)
    unused = square - {e}
    out = []
    while unused:
        next_edges = [edge for edge in unused if current in ends(edge)]
        require(len(next_edges) == 1, "plaquette path branching")
        edge = next_edges[0]
        tail, head = ends(edge)
        current = head if current == tail else tail
        out.append(edge)
        unused.remove(edge)
    require(current == target and len(out) == 3, "plaquette path endpoint")
    return out


def update_class(e):
    return 2*e[4]+sum(e[:4]) % 2


def independent_geometry():
    forward = [{ROOT}]
    for stage in range(8):
        old = forward[-1]
        next_set = {e for e in old if update_class(e) != stage}
        for e in old:
            next_set.update(edge for edge in neighbors(e) if update_class(edge) == stage)
        forward.append(next_set)
    require(len(forward[-1]) == 1549, "registered terminal structural count")
    free = {v for e in forward[-1] for v in ends(e)}
    collar = set()
    for v in free:
        for mu in DIRECTIONS:
            collar.add((*v, mu))
            collar.add((*shift(v, mu, -1), mu))

    events = [None]*8
    requested = set(collar)
    complete = collar | {ROOT}
    for stage in reversed(range(8)):
        requested |= forward[stage+1]
        event = {e for e in requested if update_class(e) == stage}
        events[stage] = event
        dependency = set()
        for edge in event:
            dependency.update(neighbors(edge))
        require(all(update_class(e) != stage for e in dependency), "same-stage interaction")
        complete |= event | dependency | forward[stage+1]
        requested = (requested-event) | dependency
    complete |= requested | forward[0]
    require(len(complete) <= 500000, "frozen full geometry cap")
    require(len(collar) <= MAX_LINKS, "frozen alignment collar cap")
    return sorted(complete), events, forward, free, sorted(collar)


def check_geometry(directory):
    files = {name: directory/name for name in (
        "geometry.txt", "geometry.json", "collar.txt", "vertices.csv"
    )}
    links, events, forward, free, collar = independent_geometry()
    ids = {e: i for i, e in enumerate(links)}
    root_id = ids[ROOT]
    with files["geometry.txt"].open() as stream:
        require(stream.readline().split() ==
                ["GLUE6R1", "1", "3", "1", str(len(links)), str(root_id)],
                "geometry header/root")
        for i, e in enumerate(links):
            require(tuple(map(int, stream.readline().split())) == (i, *e),
                    "complete global link inventory")
        for stage, event in enumerate(events):
            mu, parity = divmod(stage, 2)
            require(stream.readline().split() == ["STAGE", str(stage+1), str(mu),
                    str(parity), str(len(event)), str(len(forward[stage+1]))], "stage header")
            for e in sorted(event):
                paths = [path_between(e, square) for square in adjacent_plaquettes(e)]
                expected = (ids[e], *(ids[k] for path in paths for k in path))
                require(tuple(map(int, stream.readline().split())) == expected,
                        "complete ordered oriented-staple geometry")
            expected_forward = ["FORWARD", *(str(ids[e]) for e in sorted(forward[stage+1]))]
            require(stream.readline().split() == expected_forward, "forward mismatch support")
        require(stream.readline().strip() == "END" and not stream.read().strip(), "geometry end")

    vertices = sorted({v for e in collar for v in ends(e)})
    vertex_ids = {v: i for i, v in enumerate(vertices)}
    expected_collar = [(ids[e], *(vertex_ids[v] for v in ends(e))) for e in collar]
    with files["collar.txt"].open() as stream:
        require(stream.readline().split() ==
                ["GLUE6R_COLLAR1", str(len(collar)), str(len(vertices))], "collar header")
        for expected in expected_collar:
            require(tuple(map(int, stream.readline().split())) == expected, "full incident collar")
        require(stream.readline().strip() == "END" and not stream.read().strip(), "collar end")
    with files["vertices.csv"].open(newline="") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == VERTEX_HEADER, "vertex header")
        for i, v in enumerate(vertices):
            require(tuple(map(int, next(reader))) == (i, *v, int(v in free)),
                    "free vertex coordinates/flags")
        require(next(reader, None) is None, "extra vertex row")

    coordinates = [v for e in links for v in ends(e)]
    lo = [min(v[i] for v in coordinates) for i in DIRECTIONS]
    hi = [max(v[i] for v in coordinates) for i in DIRECTIONS]
    periods = [2*((b-a)//2+1) for a, b in zip(lo, hi)]
    facts = {
        "schema": "GLUE6R_COLLAR1", "rounds": ROUND, "mu": 3, "parity": 1,
        "links": len(links), "root_id": root_id, "initial_link": list(ROOT),
        "event_counts": [len(e) for e in events],
        "forward_counts": [len(e) for e in forward],
        "collar_links": len(collar), "vertices": len(vertices), "free_vertices": len(free),
        "endpoint_min": lo, "endpoint_max": hi, "even_period_min": periods,
    }
    require(json.loads(files["geometry.json"].read_text()) == facts, "geometry manifest facts")
    return {
        "facts": facts, "file_sha256": {name: digest(path) for name, path in files.items()},
        "collar_rows": expected_collar, "free_ids": sorted(vertex_ids[v] for v in free),
        "terminal_forward_ids": sorted(ids[e] for e in forward[-1]),
        "convention_control": noncommuting_control(),
    }


# Native GLUE3 CUDA Pauli coordinates use the negative cross product.
# This independent formula is used to check the Hamilton adapter and to
# re-evaluate the final gauge back in the original native convention.
def native_multiply(q, p):
    a, b, c, d = q
    e, f, g, h = p
    return (
        a*e-b*f-c*g-d*h,
        a*f+b*e-c*h+d*g,
        a*g+b*h+c*e-d*f,
        a*h-b*g+c*f+d*e,
    )


def to_hamilton(q):
    return conjugate(q)


def native_transform(u, gx, gy):
    return native_multiply(native_multiply(gx, u), conjugate(gy))


def noncommuting_control():
    i = (F(0), F(1), F(0), F(0))
    j = (F(0), F(0), F(1), F(0))
    k = (F(0), F(0), F(0), F(1))
    require(native_multiply(i, j) == tuple(-x for x in k), "native i*j orientation")
    require(native_multiply(j, i) == k, "native j*i orientation")
    require(to_hamilton(native_multiply(i, j)) ==
            multiply(to_hamilton(i), to_hamilton(j)), "native-to-Hamilton algebra map")
    q = stereo_unit(1, (F(1, 2), F(1, 4), F(-1, 8)))
    v_native = native_transform(q, conjugate(i), conjugate(j))
    correct = multiply(multiply(to_hamilton(i), to_hamilton(v_native)),
                       conjugate(to_hamilton(j)))
    incorrect = multiply(multiply(i, v_native), conjugate(j))
    require(correct == to_hamilton(q) and incorrect != q, "noncommuting gauge convention")
    return "native i*j=-k; converted noncommuting exact gauge aligns; unconverted Hamilton fails"


def binary_quaternion(tokens):
    floats = tuple(map(float, tokens))
    require(all(math.isfinite(x) for x in floats), "nonfinite serialized quaternion")
    computed_norm = sum(x*x for x in floats)
    q = tuple(F.from_float(x) for x in floats)
    require(abs(computed_norm-1) < 1e-12 and abs(dot(q, q)-1) < F(2, 10**12),
            "primary and exact binary norm checks")
    return q


def read_start(path, root_id):
    with path.open(newline="") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == START_HEADER, "start schema")
        row = next(reader)
        require(len(row) == len(START_HEADER) and next(reader, None) is None, "single start row")
    require(tuple(map(int, row[:3])) == (0, ROUND, SEED), "held-out trial/round/seed")
    require(float(row[3]) == BETA and row[4:6] == ["mixture", "haar"], "fixed beta/mode/start")
    require(int(row[6]) == root_id, "fixed initial changed link")
    x, y = binary_quaternion(row[7:11]), binary_quaternion(row[11:15])
    require(y == tuple(-a for a in x), "central-negative initial replacement")
    require(chord_interval(x, y) == (F(1), F(1)), "normalized initial chord")
    declared = F(row[15])
    actual = sqrt_interval(dot(tuple(a-b for a, b in zip(x, y)),
                               tuple(a-b for a, b in zip(x, y))))
    require(abs(declared-2) < F(2, 10**12), "primary initial chord approximately two")
    require(actual[0]-F(2, 10**12) <= declared <= actual[1]+F(2, 10**12),
            "initial declared Euclidean chord")
    return x, y, declared, int(row[16]), F(row[17])


class FixedCollar:
    def __init__(self, edges, sites, free):
        self.edges = tuple(edges)
        self.sites = sites
        self.incident = [[] for _ in range(sites)]
        for edge in edges:
            self.incident[edge.tail].append(edge)
            self.incident[edge.head].append(edge)
        require(all(len(self.incident[site]) == 8 for site in free), "free site complete incident set")

    def collar(self, active):
        return {edge.index for site in active for edge in self.incident[site]}


def replay(geometry, snapshot, start):
    facts = geometry["facts"]
    free = set(geometry["free_ids"])
    forward = set(geometry["terminal_forward_ids"])
    x, y, declared_initial, declared_hamming, declared_raw = read_start(start, facts["root_id"])
    native_edges = []
    edges = []
    raw_mismatch = set()
    raw_lo, raw_hi = F(0), F(0)
    max_norm_error = F(0)
    with snapshot.open(newline="") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == SNAPSHOT_HEADER, "terminal snapshot schema")
        for expected in geometry["collar_rows"]:
            row = next(reader)
            require(len(row) == len(SNAPSHOT_HEADER) and tuple(map(int, row[:2])) == (0, ROUND),
                    "fixed terminal trial/round")
            idx, tail, head = map(int, row[2:5])
            require([idx, tail, head] == expected, "exact ordered collider geometry")
            u, v = binary_quaternion(row[5:9]), binary_quaternion(row[9:13])
            max_norm_error = max(max_norm_error, abs(dot(u, u)-1), abs(dot(v, v)-1))
            if u != v:
                raw_mismatch.add(idx)
            diff = tuple(a-b for a, b in zip(u, v))
            lo, hi = sqrt_interval(dot(diff, diff))
            raw_lo += lo
            raw_hi += hi
            native_edges.append((idx, tail, head, u, v))
            edges.append(Edge.create(idx, tail, head, to_hamilton(u), to_hamilton(v)))
        require(next(reader, None) is None, "extra snapshot row")

    require(len(raw_mismatch) == declared_hamming and raw_mismatch <= forward,
            "complete Hamming and structural support equality")
    require(declared_raw >= 0, "negative declared Euclidean chord")
    tolerance = F(1, 10**9)*(1+declared_raw)
    require(raw_lo-tolerance <= declared_raw <= raw_hi+tolerance,
            "primary Euclidean chord declaration numerical replay")
    graph = FixedCollar(edges, facts["vertices"], free)
    require(graph.collar(free) == {e.index for e in edges}, "complete paid collar")
    gauge = [I]*graph.sites
    raw = cost(graph.edges, gauge)
    result, chosen = phase(graph, gauge, free)
    require(chosen[1] <= raw[1], "monotone collar upper")
    require(all(q == I for i, q in enumerate(gauge) if i not in free), "fixed exterior gauge")

    # Native negative-cross re-evaluation with the exact returned gauge.
    native_gauge = [to_hamilton(g) for g in gauge]
    lower, upper = F(0), F(0)
    for edge, (_, tail, head, u, v) in zip(edges, native_edges):
        transformed = native_transform(v, native_gauge[tail], native_gauge[head])
        interval = chord_interval_from_dot(dot(u, transformed), dot(u, u)*dot(v, v))
        require(interval == edge_cost(edge, gauge), "native/Hamilton exact edge cost equality")
        lower += interval[0]
        upper += interval[1]
    require((lower, upper) == chosen, "native exact cost equality")
    initial = chord_interval(to_hamilton(x), to_hamilton(y))
    result["chosen_native_gauge"] = encode_gauges(native_gauge)
    result["chosen_ratio_interval"] = encoded_interval(normalized_ratio(chosen, initial))
    return {
        "trial": 0, "round": ROUND, "seed": SEED, "beta": "2.3898",
        "mode": "mixture", "start": "haar", "root_id": facts["root_id"],
        "root": list(ROOT), "initial_normalized_chord_interval": encoded_interval(initial),
        "primary_initial_chord": str(declared_initial),
        "primary_raw_hamming": declared_hamming,
        "primary_raw_euclidean_chord": str(declared_raw),
        "independent_raw_unnormalized_euclidean_interval": encoded_interval((raw_lo, raw_hi)),
        "raw_chord_comparison_tolerance": str(tolerance),
        "max_serialized_binary_norm_error": str(max_norm_error),
        "raw_normalized_chord_interval": encoded_interval(raw),
        "raw_normalized_ratio_interval": encoded_interval(normalized_ratio(raw, initial)),
        "fixed_structural_collar": result,
        "quotient_ratio_upper": str(normalized_ratio(chosen, initial)[1]),
        "native_edge_cost_checks": len(edges), "convention_control": noncommuting_control(),
        "scope": "one held-out serialized pair; no contraction inference",
    }


def save(path, record):
    with path.open("x") as stream:
        json.dump(record, stream, sort_keys=True, indent=2)
        stream.write("\n")


def main():
    p = argparse.ArgumentParser(__doc__)
    sub = p.add_subparsers(dest="mode", required=True)
    g = sub.add_parser("geometry")
    g.add_argument("directory", type=Path)
    g.add_argument("output", type=Path)
    a = sub.add_parser("align")
    for name in ("geometry-receipt", "snapshot", "start"):
        a.add_argument("--"+name, type=Path, required=True)
        a.add_argument("--"+name+"-sha", required=True)
    a.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    noncommuting_control()
    if args.mode == "geometry":
        record = check_geometry(args.directory)
        save(args.output, record)
        print("PASS independent full geometry, support collar and native orientation", record["facts"])
    else:
        for name in ("geometry_receipt", "snapshot", "start"):
            require(digest(getattr(args, name)) == getattr(args, name+"_sha"), name+" seal")
        geometry = json.loads(args.geometry_receipt.read_text())
        record = replay(geometry, args.snapshot, args.start)
        record.update({name+"_sha256": getattr(args, name+"_sha")
                       for name in ("geometry_receipt", "snapshot", "start")})
        save(args.output, record)
        print("PASS one fixed held-out collar; quotient ratio upper", record["quotient_ratio_upper"])


if __name__ == "__main__":
    main()
