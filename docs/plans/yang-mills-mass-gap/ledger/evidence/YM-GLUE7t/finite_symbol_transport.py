#!/usr/bin/env python3
"""Exact common-symbol-preserving transport with raw Hamming cost."""

import argparse
import json
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from math import lcm
from pathlib import Path


SCHEMA = "glue7-finite-transport-v1"


class CertificateError(ValueError):
    """An input law or claimed exact certificate is invalid."""


def require(condition, message):
    if not condition:
        raise CertificateError(message)


def fraction(value):
    require(isinstance(value, (str, int)) and not isinstance(value, bool),
            "mass and cost must be rational strings or integers")
    try:
        return Fraction(value)
    except (ValueError, ZeroDivisionError) as error:
        raise CertificateError(f"invalid rational: {value!r}") from error


def symbol(value):
    require(isinstance(value, str), "common and terminal symbols must be strings")
    return value


def terminal(value):
    require(isinstance(value, list), "terminal vector must be a JSON list")
    return tuple(symbol(item) for item in value)


def parse_law(rows):
    require(isinstance(rows, list), "law must be a JSON list")
    masses = defaultdict(Fraction)
    lengths = set()
    for row in rows:
        require(isinstance(row, dict) and {"common", "terminal", "mass"} <= row.keys(),
                "law row requires common, terminal, mass")
        c = symbol(row["common"])
        x = terminal(row["terminal"])
        mass = fraction(row["mass"])
        require(mass >= 0, "negative law mass")
        lengths.add(len(x))
        masses[c, x] += mass
    require(len(lengths) == 1, "each law must have one terminal vector length")
    require(sum(masses.values(), Fraction(0)) == 1, "each joint law must have total mass one")
    return {key: value for key, value in masses.items() if value}, lengths.pop()


def parse_problem(problem):
    require(isinstance(problem, dict) and {"left", "right"} <= problem.keys(),
            "problem requires left and right joint law tables")
    left, left_length = parse_law(problem["left"])
    right, right_length = parse_law(problem["right"])
    require(left_length == right_length, "terminal lengths differ between laws")
    return left, right, left_length


def common_marginal(law):
    result = defaultdict(Fraction)
    for (common, _), mass in law.items():
        result[common] += mass
    return dict(result)


def hamming(x, y):
    require(len(x) == len(y), "Hamming arguments have different lengths")
    return sum(a != b for a, b in zip(x, y))


@dataclass
class Edge:
    to: int
    reverse: int
    capacity: int
    cost: int


def add_edge(graph, source, target, capacity, cost):
    forward_index = len(graph[source])
    reverse_index = len(graph[target])
    graph[source].append(Edge(target, reverse_index, capacity, cost))
    graph[target].append(Edge(source, forward_index, 0, -cost))
    return forward_index


def shortest_residual_path(graph, source, sink):
    """Bellman-Ford on residual arcs, with deterministic strict relaxations."""
    size = len(graph)
    distance = [None] * size
    predecessor = [None] * size
    distance[source] = 0
    for _ in range(size - 1):
        changed = False
        for node, edges in enumerate(graph):
            if distance[node] is None:
                continue
            for index, edge in enumerate(edges):
                if not edge.capacity:
                    continue
                candidate = distance[node] + edge.cost
                if distance[edge.to] is None or candidate < distance[edge.to]:
                    distance[edge.to] = candidate
                    predecessor[edge.to] = (node, index)
                    changed = True
        if not changed:
            break
    for node, edges in enumerate(graph):
        if distance[node] is not None:
            for edge in edges:
                if edge.capacity and (distance[edge.to] is None
                                      or distance[node] + edge.cost < distance[edge.to]):
                    raise ArithmeticError("reachable negative residual cycle")
    if distance[sink] is None:
        raise ArithmeticError("transport network unexpectedly has no augmenting path")
    path = []
    seen = set()
    node = sink
    while node != source:
        if node in seen or predecessor[node] is None:
            raise ArithmeticError("invalid shortest path predecessor chain")
        seen.add(node)
        previous, edge_index = predecessor[node]
        path.append((previous, edge_index))
        node = previous
    return path


def transport_dual(costs, flows):
    """Integer dual from all-source shortest paths on bipartite residual arcs."""
    left_size, right_size = len(costs), len(costs[0])
    arcs = []
    for i, row in enumerate(costs):
        for j, cost in enumerate(row):
            target = left_size + j
            arcs.append((i, target, cost))
            if flows[i][j]:
                arcs.append((target, i, -cost))
    distance = [0] * (left_size + right_size)
    for _ in range(len(distance) - 1):
        changed = False
        for source, target, cost in arcs:
            candidate = distance[source] + cost
            if candidate < distance[target]:
                distance[target] = candidate
                changed = True
        if not changed:
            break
    if any(distance[source] + cost < distance[target] for source, target, cost in arcs):
        raise ArithmeticError("negative cycle prevents an optimal transport dual")
    return [-value for value in distance[:left_size]], distance[left_size:]


def solve_slice(supply, demand):
    """Solve a positive common-symbol slice in integer-cleared mass units."""
    left = sorted(supply)
    right = sorted(demand)
    scale = lcm(*(mass.denominator for mass in (*supply.values(), *demand.values())))
    left_mass = [int(supply[x] * scale) for x in left]
    right_mass = [int(demand[y] * scale) for y in right]
    require(all(Fraction(value, scale) == supply[x] for value, x in zip(left_mass, left)),
            "noninteger cleared supply")
    require(all(Fraction(value, scale) == demand[y] for value, y in zip(right_mass, right)),
            "noninteger cleared demand")
    total = sum(left_mass)
    require(total == sum(right_mass) and total > 0, "inconsistent slice masses")
    costs = [[hamming(x, y) for y in right] for x in left]
    source = 0
    left_start = 1
    right_start = left_start + len(left)
    sink = right_start + len(right)
    graph = [[] for _ in range(sink + 1)]
    for i, mass in enumerate(left_mass):
        add_edge(graph, source, left_start + i, mass, 0)
    bridge_indices = []
    for i, row in enumerate(costs):
        bridge_indices.append([add_edge(graph, left_start + i, right_start + j, total + 1, cost)
                               for j, cost in enumerate(row)])
    for j, mass in enumerate(right_mass):
        add_edge(graph, right_start + j, sink, mass, 0)
    sent = 0
    while sent < total:
        path = shortest_residual_path(graph, source, sink)
        amount = min(graph[node][index].capacity for node, index in path)
        require(amount > 0 and sent + amount <= total, "invalid augmenting mass")
        for node, index in path:
            edge = graph[node][index]
            edge.capacity -= amount
            graph[edge.to][edge.reverse].capacity += amount
        sent += amount
    flows = [[total + 1 - graph[left_start + i][index].capacity
              for index in row] for i, row in enumerate(bridge_indices)]
    left_dual, right_dual = transport_dual(costs, flows)
    return left, right, flows, scale, left_dual, right_dual


def solve(problem):
    left, right, length = parse_problem(problem)
    left_common, right_common = common_marginal(left), common_marginal(right)
    for common in sorted(left_common.keys() | right_common.keys()):
        first = left_common.get(common, Fraction(0))
        second = right_common.get(common, Fraction(0))
        if first != second:
            return {"schema": SCHEMA, "status": "impossible-common", "terminal_length": length,
                    "common_mismatch": {"common": common, "left_mass": str(first),
                                        "right_mass": str(second)}}
    coupling = []
    dual_left, dual_right = [], []
    cost = Fraction(0)
    objective = Fraction(0)
    for common in sorted(left_common):
        supply = {x: mass for (c, x), mass in left.items() if c == common}
        demand = {y: mass for (c, y), mass in right.items() if c == common}
        xs, ys, flows, scale, a, b = solve_slice(supply, demand)
        for i, x in enumerate(xs):
            dual_left.append({"common": common, "terminal": list(x), "potential": a[i]})
            objective += supply[x] * a[i]
            for j, y in enumerate(ys):
                if flows[i][j]:
                    mass = Fraction(flows[i][j], scale)
                    coupling.append({"common": common, "left": list(x), "right": list(y),
                                     "mass": str(mass)})
                    cost += mass * hamming(x, y)
        for j, y in enumerate(ys):
            dual_right.append({"common": common, "terminal": list(y), "potential": b[j]})
            objective += demand[y] * b[j]
    return {"schema": SCHEMA, "status": "optimal", "terminal_length": length,
            "raw_hamming_cost": str(cost), "coupling": coupling,
            "dual": {"left": dual_left, "right": dual_right, "objective": str(objective)}}


def dual_table(entries, support):
    require(isinstance(entries, list), "dual table must be a list")
    result = {}
    for row in entries:
        require(isinstance(row, dict) and {"common", "terminal", "potential"} <= row.keys(),
                "dual row missing fields")
        key = (symbol(row["common"]), terminal(row["terminal"]))
        require(key not in result, "duplicate dual row")
        result[key] = fraction(row["potential"])
    require(result.keys() == support.keys(), "dual support differs from law support")
    return result


def verify(problem, certificate):
    """Check exact feasibility and optimality without calling the flow solver."""
    left, right, length = parse_problem(problem)
    require(isinstance(certificate, dict) and certificate.get("schema") == SCHEMA,
            "unrecognized certificate schema")
    require(type(certificate.get("terminal_length")) is int and certificate["terminal_length"] == length,
            "wrong certificate terminal length")
    left_common, right_common = common_marginal(left), common_marginal(right)
    if certificate.get("status") == "impossible-common":
        witness = certificate.get("common_mismatch")
        require(isinstance(witness, dict) and {"common", "left_mass", "right_mass"} <= witness.keys(),
                "missing common marginal mismatch witness")
        c = symbol(witness["common"])
        first = left_common.get(c, Fraction(0))
        second = right_common.get(c, Fraction(0))
        require(first == fraction(witness["left_mass"]) and second == fraction(witness["right_mass"])
                and first != second, "common marginal witness is false")
        return {"verified": True, "status": "impossible-common", "common": c}
    require(certificate.get("status") == "optimal", "unrecognized certificate status")
    require(left_common == right_common, "common marginals differ")
    coupling = certificate.get("coupling")
    require(isinstance(coupling, list), "missing coupling table")
    row_mass, column_mass = defaultdict(Fraction), defaultdict(Fraction)
    flows = {}
    cost = Fraction(0)
    for row in coupling:
        require(isinstance(row, dict) and {"common", "left", "right", "mass"} <= row.keys(),
                "coupling row missing fields")
        c = symbol(row["common"])
        x, y = terminal(row["left"]), terminal(row["right"])
        mass = fraction(row["mass"])
        require(mass > 0, "coupling rows must have positive mass")
        require((c, x) in left and (c, y) in right, "flow crosses common symbol or unsupported terminal")
        require((c, x, y) not in flows, "duplicate coupling row")
        flows[c, x, y] = mass
        row_mass[c, x] += mass
        column_mass[c, y] += mass
        cost += mass * hamming(x, y)
    require(dict(row_mass) == left and dict(column_mass) == right, "coupling marginals are not exact")
    require(sum(flows.values(), Fraction(0)) == 1, "coupling mass is not one")
    require(cost == fraction(certificate.get("raw_hamming_cost")), "raw Hamming cost is false")
    dual = certificate.get("dual")
    require(isinstance(dual, dict) and {"left", "right", "objective"} <= dual.keys(), "missing dual")
    a, b = dual_table(dual["left"], left), dual_table(dual["right"], right)
    for (c, x), potential in a.items():
        for (other, y), other_potential in b.items():
            if c != other:
                continue
            gap = hamming(x, y) - potential - other_potential
            require(gap >= 0, "infeasible dual inequality")
            if (c, x, y) in flows:
                require(gap == 0, "positive flow violates complementary slackness")
    objective = (sum((mass * a[key] for key, mass in left.items()), Fraction(0))
                 + sum((mass * b[key] for key, mass in right.items()), Fraction(0)))
    require(objective == fraction(dual["objective"]) == cost, "primal and dual objectives differ")
    return {"verified": True, "status": "optimal", "raw_hamming_cost": str(cost),
            "coupling_rows": len(flows), "dual_inequalities": sum(
                sum(c == other for other, _ in b) for c, _ in a)}


def read_json(path):
    with path.open() as file:
        return json.load(file)


def write_json(path, content):
    with path.open("x") as file:
        json.dump(content, file, indent=2, sort_keys=True)
        file.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    make = commands.add_parser("solve")
    check = commands.add_parser("verify")
    for command in (make, check):
        command.add_argument("problem", type=Path)
        command.add_argument("certificate", type=Path)
    arguments = parser.parse_args()
    problem = read_json(arguments.problem)
    if arguments.command == "solve":
        certificate = solve(problem)
        write_json(arguments.certificate, certificate)
    else:
        certificate = read_json(arguments.certificate)
    print(json.dumps(verify(problem, certificate), sort_keys=True))


if __name__ == "__main__":
    main()
