#!/usr/bin/env python3
"""Exact rational GLUE6j harmonic-overlap bounds on positive finite tables."""

import argparse
import heapq
import json
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, islice
from pathlib import Path


SCHEMA = "glue6q-harmonic-overlap-v1"


class CertificateError(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise CertificateError(message)


def rational(value):
    require(isinstance(value, (int, str)) and not isinstance(value, bool), "expected exact rational")
    try:
        return F(value)
    except (ValueError, ZeroDivisionError) as error:
        raise CertificateError("invalid rational") from error


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F

    def __post_init__(self):
        require(self.lo <= self.hi, "reversed interval")

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Interval(min(products), max(products))

    def __truediv__(self, other):
        require(other.lo > 0, "interval divisor is not strictly positive")
        return self * Interval(1 / other.hi, 1 / other.lo)

    def as_json(self):
        return [str(self.lo), str(self.hi)]


def point(value):
    return Interval(F(value), F(value))


def positive_interval(value):
    if isinstance(value, list):
        require(len(value) == 2, "interval must have two endpoints")
        result = Interval(rational(value[0]), rational(value[1]))
    else:
        result = point(rational(value))
    require(result.lo > 0, "weight, table entry, or source factor is not strictly positive")
    return result


def nonnegative_integer(value, name):
    require(type(value) is int and value >= 0, f"{name} must be a nonnegative integer")
    return value


def parse_problem(problem):
    require(isinstance(problem, dict), "problem must be a JSON object")
    require(isinstance(problem.get("weights"), list) and problem["weights"], "missing positive weights")
    require(isinstance(problem.get("table"), list) and problem["table"], "missing table")
    weights = tuple(map(positive_interval, problem["weights"]))
    require(sum(w.lo for w in weights) <= 1 <= sum(w.hi for w in weights),
            "weight intervals must encompass normalized reference mass one")
    table = problem["table"]
    require(len(table) == len(weights), "table rows and weights differ")
    require(isinstance(table[0], list) and table[0], "table must have a positive column count")
    ncol = len(table[0])
    require(all(isinstance(row, list) and len(row) == ncol for row in table), "ragged table")
    entries = tuple(tuple(map(positive_interval, row)) for row in table)
    kind = problem.get("table_kind")
    require(kind in ("F", "K"), "table_kind must be F (complete) or K (source factor required)")
    if kind == "K":
        raw = problem.get("source_factor")
        require(isinstance(raw, list) and len(raw) == len(weights), "K requires one source factor per row")
        source = tuple(map(positive_interval, raw))
    else:
        require("source_factor" not in problem, "complete F must not multiply a source factor again")
        source = (point(1),) * len(weights)
    columns = []
    for j in range(ncol):
        masses = tuple(weights[i] * source[i] * entries[i][j] for i in range(len(weights)))
        sum_lo, sum_hi = sum(m.lo for m in masses), sum(m.hi for m in masses)
        # The same positive numerator occurs in its normalization denominator.
        # Complement bounds retain this elementary dependency exactly.
        columns.append(tuple(Interval(m.lo / (m.lo + sum_hi - m.hi),
                                      m.hi / (m.hi + sum_lo - m.lo)) for m in masses))
    tolerance = rational(problem.get("tolerance", "1/1000000"))
    relative_factor = rational(problem.get("relative_factor", "1"))
    require(tolerance >= 0 and relative_factor >= 1, "invalid tolerance or relative factor")
    max_pairs = nonnegative_integer(problem.get("max_pairs", 10000), "max_pairs")
    max_splits = nonnegative_integer(problem.get("max_splits", 10000), "max_splits")
    return tuple(columns), tolerance, relative_factor, max_pairs, max_splits


def harmonic(a, b, u):
    return a * b / ((1 - u) * a + u * b)


def overlap_at(a, b, u):
    """Monotonicity in each argument permits direct endpoint substitution."""
    require(0 <= u <= 1, "u outside [0,1]")
    if u == 0 or u == 1:
        return point(1)  # actual columns normalize exactly, even with enclosures
    return Interval(sum(harmonic(x.lo, y.lo, u) for x, y in zip(a, b)),
                    min(F(1), sum(harmonic(x.hi, y.hi, u) for x, y in zip(a, b))))


def endpoint_lower(a, b, lo, hi):
    # Each denominator is positive and affine in u, so its maximum is at
    # an endpoint. The summands attain their minima possibly at different ends.
    return sum(min(harmonic(x.lo, y.lo, lo), harmonic(x.lo, y.lo, hi))
               for x, y in zip(a, b))


def derivative_interval(a, b, u):
    result = point(0)
    for x, y in zip(a, b):
        denominator = point(1 - u) * x + point(u) * y
        result += -(x * y * (y - x)) / (denominator * denominator)
    return result


@dataclass(frozen=True)
class Leaf:
    lo: F
    hi: F
    lower: F
    proof: str = "endpoint"
    stationary: F | None = None

    def as_json(self):
        record = {"lo": str(self.lo), "hi": str(self.hi),
                  "lower": str(self.lower), "proof": self.proof}
        if self.stationary is not None:
            record["stationary"] = str(self.stationary)
        return record


def bounds_for_odds(h):
    require(0 < h.lo <= h.hi <= 1, "invalid positive harmonic enclosure")
    return Interval(1 / h.hi - 1, 1 / h.lo - 1)


def corrected_odds(q, relative_factor):
    factor = relative_factor ** 2
    return Interval(max(F(0), (1 + q.lo) / factor - 1), factor * (1 + q.hi) - 1)


def solve(problem):
    columns, tolerance, factor, max_pairs, max_splits = parse_problem(problem)
    ncol = len(columns)
    pair_count = ncol * (ncol - 1) // 2
    examined = tuple(islice(combinations(range(ncol), 2), max_pairs))
    floor = sum(min(column[i].lo for column in columns) for i in range(len(columns[0])))
    active = []
    finished = []
    finished_min = F(1)
    serial = 0
    witness = (0, 0, F(0), F(1))  # diagonal is exactly one

    def inspect(pair, u):
        nonlocal witness
        upper = overlap_at(columns[pair[0]], columns[pair[1]], u).hi
        if upper < witness[3]:
            witness = (*pair, u, upper)

    def add_active(pair, lo, hi):
        nonlocal serial
        algebraic_lower = endpoint_lower(columns[pair[0]], columns[pair[1]], lo, hi)
        leaf = Leaf(lo, hi, algebraic_lower)
        heapq.heappush(active, (leaf.lower, serial, pair, leaf))
        serial += 1
        inspect(pair, (lo + hi) / 2)

    def add_finished(pair, leaf):
        nonlocal finished_min
        finished.append((pair, leaf))
        finished_min = min(finished_min, leaf.lower)

    for pair in examined:
        add_active(pair, F(0), F(1))

    def h_interval():
        lower = min(active[0][0] if active else F(1), finished_min,
                    floor if len(examined) < pair_count else F(1))
        return Interval(max(floor, lower), witness[3])

    splits = 0
    while active and splits < max_splits:
        enclosure = h_interval()
        q = bounds_for_odds(enclosure)
        if q.hi - q.lo <= tolerance or active[0][0] >= enclosure.hi:
            break
        _, _, pair, leaf = heapq.heappop(active)
        lo, hi = leaf.lo, leaf.hi
        u = (lo + hi) / 2
        a, b = columns[pair[0]], columns[pair[1]]
        derivative = derivative_interval(a, b, u)
        h_mid = overlap_at(a, b, u)
        inspect(pair, u)
        if derivative.lo == 0 == derivative.hi:
            add_finished(pair, Leaf(lo, hi, h_mid.lo, "stationary", u))
        elif derivative.lo >= 0:
            add_active(pair, lo, u)
            add_finished(pair, Leaf(u, hi, h_mid.lo, "increasing"))
        elif derivative.hi <= 0:
            add_finished(pair, Leaf(lo, u, h_mid.lo, "decreasing"))
            add_active(pair, u, hi)
        else:
            add_active(pair, lo, u)
            add_active(pair, u, hi)
        splits += 1

    h = h_interval()
    q = bounds_for_odds(h)
    leaves = {pair: [] for pair in examined}
    for _, _, pair, leaf in active:
        leaves[pair].append(leaf)
    for pair, leaf in finished:
        leaves[pair].append(leaf)
    return {"schema": SCHEMA, "status": "CERTIFIED" if q.hi - q.lo <= tolerance else "UNRESOLVED",
            "column_count": ncol, "pair_count": pair_count, "examined_pairs": len(examined),
            "splits": splits, "all_pairs_floor": str(floor), "h_min": h.as_json(),
            "q_finite": q.as_json(), "relative_factor": str(factor),
            "q_corrected": corrected_odds(q, factor).as_json(),
            "witness": {"pair": list(witness[:2]), "u": str(witness[2]), "upper_h": str(witness[3])},
            "pairs": [{"pair": list(pair), "intervals": [leaf.as_json() for leaf in sorted(leaves[pair], key=lambda x: x.lo)]}
                      for pair in examined]}


def verified_leaf(a, b, item):
    lo, hi = rational(item["lo"]), rational(item["hi"])
    require(0 <= lo < hi <= 1, "invalid leaf interval")
    proof = item["proof"]
    if proof == "endpoint":
        value = endpoint_lower(a, b, lo, hi)
    elif proof == "increasing":
        require(derivative_interval(a, b, lo).lo >= 0, "false increasing certificate")
        value = overlap_at(a, b, lo).lo
    elif proof == "decreasing":
        require(derivative_interval(a, b, hi).hi <= 0, "false decreasing certificate")
        value = overlap_at(a, b, hi).lo
    elif proof == "stationary":
        u = rational(item["stationary"])
        require(lo <= u <= hi, "stationary point outside interval")
        derivative = derivative_interval(a, b, u)
        require(derivative.lo == 0 == derivative.hi, "false stationary certificate")
        value = overlap_at(a, b, u).lo
    else:
        raise CertificateError("unknown interval proof")
    require(rational(item["lower"]) == value, "false harmonic leaf lower")
    return lo, hi, value


def verify(problem, certificate):
    """Replay coverage, local bounds, witness and transfer error, not optimizer."""
    columns, tolerance, factor, max_pairs, max_splits = parse_problem(problem)
    require(certificate.get("schema") == SCHEMA, "wrong certificate schema")
    ncol = len(columns)
    total_pairs = ncol * (ncol - 1) // 2
    expected = tuple(islice(combinations(range(ncol), 2), max_pairs))
    require(certificate["column_count"] == ncol and certificate["pair_count"] == total_pairs
            and certificate["examined_pairs"] == len(expected), "wrong pair coverage counts")
    splits = nonnegative_integer(certificate["splits"], "splits")
    require(splits <= max_splits, "split cap exceeded")
    floor = sum(min(column[i].lo for column in columns) for i in range(len(columns[0])))
    require(rational(certificate["all_pairs_floor"]) == floor, "wrong all-pairs floor")
    require(tuple(tuple(record["pair"]) for record in certificate["pairs"]) == expected,
            "missing, extra, or unordered pair certificates")
    lower = floor if len(expected) < total_pairs else F(1)
    leaf_count = 0
    for pair, record in zip(expected, certificate["pairs"]):
        previous = F(0)
        for item in record["intervals"]:
            lo, hi, value = verified_leaf(columns[pair[0]], columns[pair[1]], item)
            require(lo == previous, "gap or overlap in interval coverage")
            previous = hi
            lower = min(lower, value)
            leaf_count += 1
        require(previous == 1, "pair interval coverage incomplete")
    require(leaf_count <= len(expected) + splits, "too many leaves for recorded splits")
    lower = max(floor, lower)
    witness = certificate["witness"]
    i, j = witness["pair"]
    u = rational(witness["u"])
    require(type(i) is int and type(j) is int and 0 <= i < ncol and 0 <= j < ncol and 0 <= u <= 1,
            "invalid harmonic witness")
    upper = F(1) if i == j else overlap_at(columns[i], columns[j], u).hi
    require(rational(witness["upper_h"]) == upper, "false witness bound")
    h = Interval(lower, upper)
    q = bounds_for_odds(h)
    require(certificate["h_min"] == h.as_json() and certificate["q_finite"] == q.as_json(),
            "false global harmonic or odds enclosure")
    require(rational(certificate["relative_factor"]) == factor
            and certificate["q_corrected"] == corrected_odds(q, factor).as_json(), "false relative error transfer")
    require(certificate["status"] == ("CERTIFIED" if q.hi - q.lo <= tolerance else "UNRESOLVED"),
            "false tolerance status")
    return {"verified": True, "status": certificate["status"], "q_finite": q.as_json(),
            "q_corrected": certificate["q_corrected"], "leaf_count": leaf_count}


def read_json(path):
    with path.open() as file:
        return json.load(file)


def write_json(path, value):
    with path.open("x") as file:
        json.dump(value, file, indent=2, sort_keys=True)
        file.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("solve", "verify"):
        command = commands.add_parser(name)
        command.add_argument("problem", type=Path)
        command.add_argument("certificate", type=Path)
    args = parser.parse_args()
    problem = read_json(args.problem)
    if args.command == "solve":
        certificate = solve(problem)
        write_json(args.certificate, certificate)
    else:
        certificate = read_json(args.certificate)
    print(json.dumps(verify(problem, certificate), sort_keys=True))


if __name__ == "__main__":
    main()
