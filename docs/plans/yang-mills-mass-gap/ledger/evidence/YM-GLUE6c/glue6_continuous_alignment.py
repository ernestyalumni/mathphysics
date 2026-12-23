#!/usr/bin/env python3
"""Terminal SU(2) chord alignment, with exact intervals on serialized inputs."""

import argparse
import csv
import hashlib
import itertools
import json
import math
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from pathlib import Path

BITS = 100
GAUGE_BITS = 30
SWEEPS = 6
WEIGHT_FLOOR = 2.0**-20
PROPOSAL_FLOOR = 1.0e-12
MAX_SNAPSHOTS = 16
MAX_LINKS = 16384
I = (F(1), F(0), F(0), F(0))
NEG_I = tuple(-x for x in I)
COORDS = tuple(f"{side}{axis}" for side in ("u", "v") for axis in range(4))
SNAPSHOT_HEADER = ("trial", "round", "link", "tail", "head", *COORDS)
START_HEADER = ("trial", "initial_link", *COORDS)


def require(condition, description):
    if not condition:
        raise ValueError(description)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def conjugate(q):
    return q[0], -q[1], -q[2], -q[3]


def multiply(q, p):
    a, b, c, d = q
    e, f, g, h = p
    return (
        a*e-b*f-c*g-d*h,
        a*f+b*e+c*h-d*g,
        a*g-b*h+c*e+d*f,
        a*h+b*g-c*f+d*e,
    )


def normalize_float(q):
    norm = math.sqrt(dot(q, q))
    require(norm > 0 and math.isfinite(norm), "invalid quaternion")
    return tuple(float(x)/norm for x in q)


def sqrt_interval(value):
    """Outward dyadic bounds on the nonnegative square root of a rational."""
    require(value >= 0, "negative radicand")
    scale = 1 << BITS
    n = value.numerator * scale**2
    d = value.denominator
    lower_integer = math.isqrt(n//d)
    exact = lower_integer**2*d == n
    return F(lower_integer, scale), F(lower_integer + (not exact), scale)


def positive_ratio_interval(numerator, radicand):
    """Bounds on a signed rational divided by a positive square root."""
    low, high = sqrt_interval(radicand)
    require(low > 0, "normalization interval contains zero")
    first, second = numerator/low, numerator/high
    return min(first, second), max(first, second)


def chord_interval_from_dot(numerator, norm_product):
    """b(q,p)=||q-p||/2 on the exact normalized rational directions."""
    require(norm_product > 0 and numerator**2 <= norm_product,
            "exact quaternion Cauchy-Schwarz check")
    if numerator**2 == norm_product:
        value = F(int(numerator < 0))
        return value, value
    low, high = positive_ratio_interval(numerator, norm_product)
    low, high = max(F(-1), low), min(F(1), high)
    return sqrt_interval((1-high)/2)[0], sqrt_interval((1-low)/2)[1]


def chord_interval(q, p):
    return chord_interval_from_dot(dot(q, p), dot(q, q)*dot(p, p))


def stereo_unit(sign, coordinates):
    radius = dot(coordinates, coordinates)
    denominator = 1+radius
    q = (sign*(1-radius)/denominator, *(2*x/denominator for x in coordinates))
    require(dot(q, q) == 1, "rational stereographic gauge is not unit")
    return q


def rational_gauge(proposal):
    q = normalize_float(proposal)
    sign = 1 if q[0] >= 0 else -1
    denominator = 1+sign*q[0]
    scale = 1 << GAUGE_BITS
    coordinates = tuple(F(round(scale*x/denominator), scale) for x in q[1:])
    return stereo_unit(sign, coordinates)


def parse_quaternion(values):
    q = tuple(F(value) for value in values)
    norm = dot(q, q)
    require(norm > 0 and abs(norm-1) <= F(1, 10**6), "snapshot quaternion not near unit")
    return q


@dataclass(frozen=True)
class Edge:
    index: int
    tail: int
    head: int
    u: tuple
    v: tuple
    u_float: tuple
    v_float: tuple
    norms: F

    @classmethod
    def create(cls, index, tail, head, u, v):
        require(tail != head, "site-self-loop is not supported")
        return cls(index, tail, head, u, v, normalize_float(u), normalize_float(v),
                   dot(u, u)*dot(v, v))


class Graph:
    def __init__(self, edges, sites):
        self.edges = tuple(edges)
        self.sites = sites
        require(len(edges) == 4*sites <= MAX_LINKS, "complete four-dimensional link count")
        require(tuple(e.index for e in edges) == tuple(range(len(edges))), "complete link order")
        self.incident = [[] for _ in range(sites)]
        outgoing = [0]*sites
        incoming = [0]*sites
        for edge in edges:
            require(0 <= edge.tail < sites and 0 <= edge.head < sites, "link endpoint range")
            self.incident[edge.tail].append(edge)
            self.incident[edge.head].append(edge)
            outgoing[edge.tail] += 1
            incoming[edge.head] += 1
        require(all(x == 4 for x in outgoing+incoming), "full torus endpoint incidence")
        self.changed = tuple(edge for edge in edges if edge.u != edge.v)
        self.endpoints = {x for edge in self.changed for x in (edge.tail, edge.head)}

    def expand(self, active):
        return active | {x for site in active for edge in self.incident[site]
                         for x in (edge.tail, edge.head)}

    def collar(self, active):
        return {edge.index for site in active for edge in self.incident[site]}


def edge_cost(edge, gauges):
    left, right = gauges[edge.tail], gauges[edge.head]
    if left == I and right == I and edge.u == edge.v:
        return F(0), F(0)
    transformed = multiply(multiply(left, edge.v), conjugate(right))
    numerator = dot(edge.u, transformed)
    return chord_interval_from_dot(numerator, edge.norms)


def cost(edges, gauges):
    lower, upper = F(0), F(0)
    for edge in edges:
        lo, hi = edge_cost(edge, gauges)
        lower += lo
        upper += hi
    return lower, upper


def mean_proposal(targets, weights):
    q = tuple(sum(weight*a[i] for a, weight in zip(targets, weights)) for i in range(4))
    if dot(q, q) <= 1.0e-28:
        return None
    return normalize_float(q)


def site_targets(graph, gauges, site):
    out = []
    for edge in graph.incident[site]:
        if edge.tail == site:
            target = multiply(multiply(edge.u_float, gauges[edge.head]),
                              conjugate(edge.v_float))
        else:
            target = multiply(multiply(conjugate(edge.u_float), gauges[edge.tail]),
                              edge.v_float)
        out.append(normalize_float(target))
    return out


def approximate_site_cost(candidate, targets):
    return sum(math.dist(candidate, target) for target in targets)/2


def move_site(graph, gauge, floating, site):
    targets = site_targets(graph, floating, site)
    current = floating[site]
    weights = [1/max(math.dist(current, target), WEIGHT_FLOOR) for target in targets]
    candidates = [
        mean_proposal(targets, [1.0]*len(targets)),
        mean_proposal(targets, weights),
        min(targets, key=lambda q: approximate_site_cost(q, targets)),
    ]
    incumbent = gauge[site]
    exact_old = cost(graph.incident[site], gauge)
    approximate_old = approximate_site_cost(current, targets)
    tested = {incumbent}
    best, best_upper = incumbent, exact_old[1]
    for proposal in candidates:
        if proposal is None:
            continue
        candidate = rational_gauge(proposal)
        if candidate in tested:
            continue
        tested.add(candidate)
        candidate_float = normalize_float(candidate)
        if approximate_site_cost(candidate_float, targets) >= approximate_old-PROPOSAL_FLOOR:
            continue
        gauge[site] = candidate
        _, upper = cost(graph.incident[site], gauge)
        # A move is accepted only by a strict, exact comparison. Using the
        # lower incumbent cost prevents accepting an ambiguous rounded move.
        if upper < exact_old[0] and upper < best_upper:
            best, best_upper = candidate, upper
    gauge[site] = best
    floating[site] = normalize_float(best)
    return best != incumbent


def encoded_interval(interval):
    return [str(x) for x in interval]


def encode_gauges(gauges):
    return [[site, *map(str, q)] for site, q in enumerate(gauges) if q != I]


def phase(graph, gauge, active):
    floating = [normalize_float(q) for q in gauge]
    prior = cost(graph.edges, gauge)
    moves = []
    for _ in range(SWEEPS):
        accepted = sum(move_site(graph, gauge, floating, site) for site in sorted(active))
        after = cost(graph.edges, gauge)
        require(after[1] <= prior[1], "global directed cost upper increased")
        moves.append(accepted)
        prior = after
        if not accepted:
            break
    require(all(q == I for site, q in enumerate(gauge) if site not in active),
            "gauge escaped its registered support")
    return {
        "active_sites": len(active),
        "incident_collar_links": len(graph.collar(active)),
        "accepted_moves_per_sweep": moves,
        "chosen_cost_interval": encoded_interval(prior),
        "chosen_gauge": encode_gauges(gauge),
    }, prior


def normalized_ratio(cost_interval, initial):
    require(initial[0] > 0, "initial chord lower bound is zero")
    return cost_interval[0]/initial[1], cost_interval[1]/initial[0]


def align(graph, initial_u, initial_v):
    initial = chord_interval(initial_u, initial_v)
    require(initial[0] > 0, "single-link initial displacement must be positive")
    gauge = [I]*graph.sites
    raw = cost(graph.edges, gauge)
    active = graph.endpoints
    first, first_cost = phase(graph, gauge, active)
    second, second_cost = phase(graph, gauge, graph.expand(active))
    require(second_cost[1] <= first_cost[1] <= raw[1], "collar cost monotonicity")
    first["chosen_ratio_interval"] = encoded_interval(normalized_ratio(first_cost, initial))
    second["chosen_ratio_interval"] = encoded_interval(normalized_ratio(second_cost, initial))
    return {
        "initial_chord_interval": encoded_interval(initial),
        "terminal_raw_chord_interval": encoded_interval(raw),
        "terminal_raw_ratio_interval": encoded_interval(normalized_ratio(raw, initial)),
        "raw_differing_links": len(graph.changed),
        "endpoint_collar": first,
        "one_hop_site_collar": second,
        "quotient_ratio_upper": str(normalized_ratio(second_cost, initial)[1]),
    }


def torus(side, values):
    coordinates = tuple(itertools.product(range(side), repeat=4))
    indices = {coord: i for i, coord in enumerate(coordinates)}
    edges = []
    for tail, coord in enumerate(coordinates):
        for mu in range(4):
            destination = list(coord)
            destination[mu] = (destination[mu]+1) % side
            head = indices[tuple(destination)]
            idx = 4*tail+mu
            u, v = values(idx, tail, head)
            edges.append(Edge.create(idx, tail, head, u, v))
    return Graph(edges, len(coordinates))


def synthetic_controls():
    # Fixed exact rational unit gauge, stereographic coordinates are
    # representable on the registered dyadic grid.
    h = stereo_unit(1, (F(1, 2), F(-1, 4), F(1, 8)))

    def transformed_star(_, tail, head):
        q, p = (h if tail == 0 else I), (h if head == 0 else I)
        return I, multiply(conjugate(q), p)

    star = torus(3, transformed_star)
    star_result = align(star, I, NEG_I)
    require(star_result["raw_differing_links"] == 8, "star changed-link count")
    require(star_result["quotient_ratio_upper"] == "0", "gauge-equivalent star control")

    # One nontrivial center link. A plaquette containing it has -I
    # holonomy while every U holonomy is I.
    defect = torus(3, lambda idx, _tail, _head: (I, NEG_I if idx == 0 else I))
    defect_result = align(defect, I, NEG_I)
    require(defect_result["quotient_ratio_upper"] == "1", "non-equivalent defect cost")
    e0 = defect.edges[0]
    e1 = defect.edges[4*e0.head+1]
    other = defect.edges[1]
    parallel = defect.edges[4*other.head]
    require(e1.head == parallel.head, "plaquette geometry")
    loop = multiply(multiply(multiply(e0.v, e1.v), conjugate(parallel.v)), conjugate(other.v))
    require(loop == NEG_I and chord_interval(I, loop) == (F(1), F(1)), "holonomy lower control")

    # Align just the changed link by g_tail=-I. The omitted incident
    # collar would falsely report zero, but seven unchanged edges pay.
    trap = [I]*defect.sites
    trap[e0.tail] = NEG_I
    require(edge_cost(e0, trap) == (F(0), F(0)), "changed-only trap link")
    require(cost(defect.edges, trap) == (F(7), F(7)), "full collar incidence control")

    identical = torus(3, lambda *_: (I, I))
    identical_result = align(identical, I, NEG_I)
    require(identical_result["quotient_ratio_upper"] == "0", "identical terminal control")

    interval = chord_interval(I, h)
    exact_square = (1-h[0])/2
    require(interval[0]**2 <= exact_square <= interval[1]**2, "outward sqrt control")
    require(interval[1]-interval[0] <= F(1, 1 << BITS), "unit-input sqrt interval width")

    return {"mode": "synthetic", "controls_passed": 5, "star": star_result,
            "single_link_center_defect": defect_result, "identical": identical_result,
            "changed_only_trap_cost": "0", "complete_trap_cost": "7",
            "holonomy_lower": "1", "exact_chord_interval_control": encoded_interval(interval)}


def read_starts(path):
    out = {}
    with path.open(newline="") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == START_HEADER, "start CSV header")
        for row in reader:
            require(len(row) == len(START_HEADER) and row[0] not in out, "start CSV key/width")
            out[row[0]] = (int(row[1]), parse_quaternion(row[2:6]), parse_quaternion(row[6:10]))
    require(out, "empty start CSV")
    return out


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(65536), b""):
            h.update(block)
    return h.hexdigest()


def snapshots(rows_path, starts_path, sites):
    starts = read_starts(starts_path)
    results = []
    observed = set()
    reference_geometry = None
    with rows_path.open(newline="") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == SNAPSHOT_HEADER, "snapshot CSV header")
        for key, group in itertools.groupby(reader, key=lambda row: (row[0], int(row[1]))):
            trial, round_index = key
            require(key not in observed and trial in starts and round_index >= 0,
                    "snapshot key coverage")
            observed.add(key)
            require(len(observed) <= MAX_SNAPSHOTS, "snapshot cap")
            edges = []
            for row in group:
                require(len(row) == len(SNAPSHOT_HEADER), "snapshot row width")
                idx, tail, head = map(int, row[2:5])
                edges.append(Edge.create(idx, tail, head,
                                         parse_quaternion(row[5:9]), parse_quaternion(row[9:13])))
                require(len(edges) <= MAX_LINKS, "snapshot link cap")
            graph = Graph(edges, sites)
            geometry = tuple((e.tail, e.head) for e in edges)
            if reference_geometry is None:
                reference_geometry = geometry
            require(geometry == reference_geometry, "snapshot geometry changed")
            start_link, initial_u, initial_v = starts[trial]
            require(0 <= start_link < len(edges), "initial changed link out of range")
            result = align(graph, initial_u, initial_v)
            result.update({"trial": trial, "round": round_index, "initial_link": start_link})
            results.append(result)
            print(f"aligned {trial} round {round_index}", flush=True)
    require(results, "no terminal snapshots")
    return {"mode": "snapshots", "sites": sites, "results": results}


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--synthetic", action="store_true")
    parser.add_argument("--snapshots", type=Path)
    parser.add_argument("--starts", type=Path)
    parser.add_argument("--snapshot-sha")
    parser.add_argument("--start-sha")
    parser.add_argument("--sites", type=int)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.synthetic:
        require(args.snapshots is None and args.starts is None and args.sites is None
                and args.snapshot_sha is None and args.start_sha is None,
                "unexpected synthetic arguments")
        result = synthetic_controls()
    else:
        require(args.snapshots is not None and args.starts is not None and
                args.sites is not None and args.sites > 0 and
                args.snapshot_sha is not None and args.start_sha is not None,
                "missing snapshot arguments")
        require(digest(args.snapshots) == args.snapshot_sha, "terminal snapshot seal")
        require(digest(args.starts) == args.start_sha, "start snapshot seal")
        result = snapshots(args.snapshots, args.starts, args.sites)
        result.update({"snapshot_sha256": args.snapshot_sha, "start_sha256": args.start_sha})
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print("PASS", result["mode"], flush=True)


if __name__ == "__main__":
    main()
