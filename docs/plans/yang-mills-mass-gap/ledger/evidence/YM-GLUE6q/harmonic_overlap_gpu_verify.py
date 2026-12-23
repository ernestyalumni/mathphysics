#!/usr/bin/env python3
"""Check prospective CUDA interval/flag records against the exact sealed oracle."""

import argparse
import csv
import math
from fractions import Fraction as F
from pathlib import Path

from harmonic_overlap import read_json, require, write_json


HEADER = ("case", "query_id", "block_size", "lower_h_hex", "upper_h_hex", "flags")


def exact_hex(value):
    number = float.fromhex(value)
    require(math.isfinite(number), "nonfinite GPU result")
    return F.from_float(number)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("oracle", type=Path)
    parser.add_argument("results", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    oracle = read_json(args.oracle)
    require(oracle["schema"] == "glue6q-gpu-oracle-v1", "wrong exact oracle schema")
    tolerance = F(oracle["normal_precision_tolerance"])
    expected = {(case["name"], record["query_id"], block): record
                for case in oracle["cases"] for record in case["queries"]
                for block in oracle["block_sizes"]}
    seen = set()
    largest_normal_lower_loss = F(0)
    largest_normal_upper_excess = F(0)
    with args.results.open(newline="") as file:
        reader = csv.DictReader(file, delimiter="\t")
        require(tuple(reader.fieldnames or ()) == HEADER, "wrong GPU output schema")
        for row in reader:
            key = (row["case"], int(row["query_id"]), int(row["block_size"]))
            require(key in expected and key not in seen, f"unknown or duplicate GPU record {key}")
            seen.add(key)
            record = expected[key]
            lower, upper = exact_hex(row["lower_h_hex"]), exact_hex(row["upper_h_hex"])
            flags = int(row["flags"])
            require(0 <= lower <= upper <= 1, f"invalid GPU bracket {key}")
            require(0 <= flags <= 15, f"unknown GPU flags {key}")
            require(flags & record["required_flags"] == record["required_flags"], f"missing GPU flag {key}")
            require(flags & record["forbidden_flags"] == 0, f"unexpected GPU flag {key}")
            if record["fail_closed"]:
                require(lower == 0 and upper == 1, f"invalid query not fail-closed {key}")
            exact_lower, exact_upper = F(record["exact_lower"]), F(record["exact_upper"])
            require(lower <= exact_lower and upper >= exact_upper, f"unsafe directed GPU result {key}")
            if record["positive_lower"]:
                require(lower > 0, f"lost targeted positive total lower {key}")
            if record["normal_precision"]:
                lower_loss = exact_lower - lower
                upper_excess = upper - exact_upper
                require(lower_loss <= tolerance and upper_excess <= tolerance,
                        f"normal finite precision control exceeded {key}")
                largest_normal_lower_loss = max(largest_normal_lower_loss, lower_loss)
                largest_normal_upper_excess = max(largest_normal_upper_excess, upper_excess)
    require(seen == expected.keys(), "GPU result table incomplete")
    receipt = {"status": "PASS", "record_count": len(seen),
               "largest_normal_lower_loss": str(largest_normal_lower_loss),
               "largest_normal_upper_excess": str(largest_normal_upper_excess)}
    write_json(args.receipt, receipt)
    print(f"{len(seen)} GPU records pass exact enclosure, flags, and normal precision guards.")


if __name__ == "__main__":
    main()
