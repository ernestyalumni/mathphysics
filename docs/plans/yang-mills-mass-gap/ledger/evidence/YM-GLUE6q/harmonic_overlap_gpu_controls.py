#!/usr/bin/env python3
"""Prepare frozen synthetic CUDA queries and exact binary64-endpoint oracle."""

import argparse
from copy import deepcopy
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from harmonic_overlap import read_json, require, write_json
from harmonic_overlap_gpu_export import export_masses


BLOCK_SIZES = (64, 128, 256)
INVALID = 1
NONPOSITIVE = 2
UPPER_DENOMINATOR = 4
INCONSISTENT = 8
ALL_FLAGS = INVALID | NONPOSITIVE | UPPER_DENOMINATOR | INCONSISTENT


def exact_float_hex(value):
    result = float(value)
    require(F.from_float(result) == value, "nonrepresentable dyadic query")
    return result.hex()


def query(first, second, lo, hi, witness, required=0, forbidden=ALL_FLAGS,
          positive=False, fail_closed=False, normal_precision=True):
    return {"first": first, "second": second,
            "lo": exact_float_hex(F(lo)), "hi": exact_float_hex(F(hi)),
            "witness": exact_float_hex(F(witness)), "required_flags": required,
            "forbidden_flags": forbidden, "positive_lower": positive,
            "fail_closed": fail_closed, "normal_precision": normal_precision}


def ordinary_queries(column_count):
    result = [query(0, 0, 0, 1, "1/2")]
    intervals = ((0, 1, "1/2"), (0, "1/2", "1/4"), ("1/2", 1, "3/4"),
                 ("1/8", "3/8", "1/4"), (0, "1/2", 0), ("1/2", 1, 1),
                 (0, F(1, 2**51), F(1, 2**52)),
                 (1 - F(1, 2**51), 1, 1 - F(1, 2**52)))
    for first, second in combinations(range(column_count), 2):
        result.extend(query(first, second, *interval) for interval in intervals)
    if column_count > 1:
        result.append(query(1, 0, "1/4", "3/4", "1/2"))
    return result


def case(name, problem, queries=None):
    exported = export_masses(problem)
    return {"name": name, "rows": exported["row_count"], "columns": exported["column_count"],
            "lower": exported["mass_lower_hex"], "upper": exported["mass_upper_hex"],
            "queries": ordinary_queries(exported["column_count"]) if queries is None else queries}


def tiny_problem(power):
    tiny = str(F(1, 2**power))
    return {"table_kind": "F", "weights": ["1/2", "1/2"], "table": [[tiny, tiny], [1, 1]]}


def build_cases(fixture_table):
    require(fixture_table["schema"] == "glue6q-harmonic-controls-v1", "wrong CPU fixture table")
    result = [case(item["name"], item["problem"]) for item in fixture_table["cases"]]
    large = {"table_kind": "F", "weights": ["1/513"] * 513,
             "table": [[1 + i % 7, 1 + i % 5, 1 + i % 3] for i in range(513)]}
    result.append(case("strided-513", large))
    result.append(case("positive-product-underflow", tiny_problem(600), [
        query(0, 1, 0, 1, "1/2", required=NONPOSITIVE,
              forbidden=INVALID | UPPER_DENOMINATOR | INCONSISTENT,
              positive=True, normal_precision=False)]))
    result.append(case("lower-endpoint-underflow", tiny_problem(1100), [
        query(0, 1, 0, 1, "1/2", required=NONPOSITIVE | UPPER_DENOMINATOR,
              forbidden=INVALID | INCONSISTENT, positive=True, normal_precision=False)]))
    symmetric = next(item for item in result if item["name"] == "symmetric")
    invalid = deepcopy(symmetric)
    invalid["name"] = "invalid-mass"
    invalid["lower"][0] = (-1.0).hex()
    invalid["queries"] = [query(0, 1, 0, 1, "1/2", required=INVALID | NONPOSITIVE,
                                forbidden=0, fail_closed=True, normal_precision=False)]
    result.append(invalid)
    invalid = deepcopy(symmetric)
    invalid["name"] = "invalid-query"
    invalid["queries"] = [query(0, 2, 0, 1, "1/2", required=INVALID,
                                forbidden=NONPOSITIVE | UPPER_DENOMINATOR | INCONSISTENT,
                                fail_closed=True, normal_precision=False),
                          query(0, 1, "3/4", "1/4", "1/2", required=INVALID,
                                forbidden=NONPOSITIVE | UPPER_DENOMINATOR | INCONSISTENT,
                                fail_closed=True, normal_precision=False)]
    result.append(invalid)
    return result


def exact_hex(value):
    return F.from_float(float.fromhex(value))


def harmonic(a, b, u):
    # Zero directed lower endpoints can arise despite a positive true mass.
    if not a or not b:
        return F(0)
    return a * b / ((1 - u) * a + u * b)


def oracle_bounds(item, record):
    if record["fail_closed"]:
        return F(0), F(1)
    first, second = record["first"], record["second"]
    if first == second:
        return F(1), F(1)
    lo, hi, u = (exact_hex(record[name]) for name in ("lo", "hi", "witness"))
    rows = item["rows"]
    lower, upper = F(0), F(0)
    for row in range(rows):
        i, j = first * rows + row, second * rows + row
        a, b = exact_hex(item["lower"][i]), exact_hex(item["lower"][j])
        lower += min(harmonic(a, b, lo), harmonic(a, b, hi))
        a, b = exact_hex(item["upper"][i]), exact_hex(item["upper"][j])
        upper += harmonic(a, b, u)
    return lower, F(1) if u in (0, 1) else min(F(1), upper)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cpu_fixtures", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    cases = build_cases(read_json(args.cpu_fixtures))
    output = args.output_directory
    output.mkdir()
    oracle = {"schema": "glue6q-gpu-oracle-v1", "block_sizes": list(BLOCK_SIZES),
              "normal_precision_tolerance": "1/1000000000000", "cases": []}
    with (output / "input.txt").open("x") as data:
        data.write(f"GLUE6Q_GPU_CONTROL_V1\n{len(cases)}\n")
        for item in cases:
            data.write(f"{item['name']} {item['rows']} {item['columns']} {len(item['queries'])}\n")
            for lower, upper in zip(item["lower"], item["upper"]):
                data.write(f"{lower} {upper}\n")
            records = []
            for query_id, record in enumerate(item["queries"]):
                data.write(f"{query_id} {record['first']} {record['second']} {record['lo']} {record['hi']} {record['witness']}\n")
                lower, upper = oracle_bounds(item, record)
                require(0 <= lower <= upper <= 1, "invalid exact oracle bounds")
                records.append({"query_id": query_id, **record, "exact_lower": str(lower), "exact_upper": str(upper)})
            oracle["cases"].append({"name": item["name"], "rows": item["rows"],
                                    "columns": item["columns"], "queries": records})
    write_json(output / "oracle.json", oracle)
    queries = sum(len(item["queries"]) for item in cases)
    print(f"{len(cases)} datasets, {queries} queries, {queries * len(BLOCK_SIZES)} expected GPU records; no GPU executed.")


if __name__ == "__main__":
    main()
