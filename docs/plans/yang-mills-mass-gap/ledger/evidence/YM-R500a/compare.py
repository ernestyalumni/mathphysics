"""Check exact YM-R500a receipts and preserve prediction outcomes."""

from decimal import Decimal, localcontext
from fractions import Fraction as Q
import json
from itertools import product
from pathlib import Path
import sys


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def read(path):
    return [json.loads(line) for line in Path(path).read_text(encoding="utf-8").splitlines()]


def compare_modes(direct_path, transformed_path):
    first, second = read(direct_path), read(transformed_path)
    require(first == second, "sampled and transformed modes disagree")
    modes = {}
    for row in first:
        require(len(row) == 10 and all(type(value) is int for value in row), "invalid mode row")
        field, size, a, b, mode, left, right, pair, constant, total = row
        require(all(0 <= entry < field for entry in row[5:]), f"unreduced value at {row[:5]}")
        q = a * pow(b, -1, field) % field
        require((left-right) % field == (1-pow(q, size, field)) % field,
                f"orientation difference at {row[:5]}")
        expected_constant = size * 17 * pow(19, -1, field) % field if mode == 0 else 0
        require(constant == expected_constant, f"constant removal at {row[:5]}")
        require((left+right) % field == pair and (pair+constant) % field == total,
                f"incorrect pairing at {row[:5]}")
        require(tuple(row[:5]) not in modes, f"duplicate mode {row[:5]}")
        modes[tuple(row[:5])] = row[5:]
    expected = {
        (field, size, a, b, mode)
        for field, size, (a, b) in product((998244353, 469762049), (8, 16, 32, 64, 128),
                                          ((1, 2), (2, 3), (7, 8), (65535, 65536),
                                           (1, 65536), (1, 1048576)))
        for mode in range(size)
    }
    require(set(modes) == expected, "missing or unexpected mode")
    for (field, size, a, b, mode), values in modes.items():
        require(values == modes[(field, size, a, b, (-mode) % size)], "mode reflection failed")
    print(f"mode_rows\t{len(modes)}\tmode_fields\t{5*len(modes)}")


def rational(text):
    numerator, denominator = text.split("/")
    return Q(int(numerator, 16), int(denominator, 16))


def fmt(r):
    with localcontext() as ctx:
        ctx.prec = 12
        return f"{Decimal(r.numerator) / Decimal(r.denominator):.11e}"


def compare_filters(direct_path, transformed_path):
    first, second = read(direct_path), read(transformed_path)
    require(first == second, "positive filter and partial fractions disagree")
    require(tuple(row["n"] for row in first) == (2, 4, 8, 16, 32, 64, 128), "missing degree")
    classes = ("gapped", "leaked", "high")
    precisions = (128, 256, 512)
    fields = {
        "n", "bits", "gapped", "ceiling", "leaked", "high", "leak_atom", "high_atom",
        "anchor", "norm", "r", "s",
        *(f"error_{bits}" for bits in precisions),
        *(f"{fixture}_{bits}" for fixture in classes for bits in precisions),
    }
    print("n\tgapped\tceiling\tleaked\tleak_atom\thigh_atom\t"
          "norm\terror_128\terror_256\terror_512\tbits_for_error_1e-3")
    predictions = []
    for row in first:
        require(set(row) == fields, f"wrong rational fields at {row['n']}")
        n, bits = row["n"], row["bits"]
        values = {key: rational(value) for key, value in row.items() if key not in ("n", "bits")}
        ceiling, norm, anchor = (values[key] for key in ("ceiling", "norm", "anchor"))
        require(0 < values["gapped"] <= ceiling, f"support bound at {n}")
        require(values["r"] >= 1 and values["s"] >= 1, f"shell endpoints at {n}")
        require(values["leak_atom"] >= Q(1, 2**20), f"leaked shell underbound at {n}")
        require(0 <= values["high_atom"] <= ceiling / 2**40, f"high atom amplified too much at {n}")
        require(values["leaked"] == values["gapped"] + values["leak_atom"], f"leaked mass at {n}")
        require(values["high"] == values["gapped"] + values["high_atom"], f"high mass at {n}")
        require(0 < anchor <= norm, f"bad coefficient norm at {n}")
        require(norm <= Q(2**bits, 1000), f"precision undercount at {n}")
        require(bits == 0 or norm > Q(2**(bits-1), 1000), f"precision overcount at {n}")
        for precision in precisions:
            error = norm / 2**precision
            require(values[f"error_{precision}"] == error, f"wrong precision at {n}")
            for case in classes:
                require(values[f"{case}_{precision}"] == values[case] + error,
                        f"wrong endpoint at {n}")
        predictions.append((f"gapped below 1/20 at {n}", values["gapped"] < Q(1, 20)))
        if n in (32, 64, 128):
            precision = 4*n
            predictions.append((f"{precision}-bit radius adds more than 1 at {n}",
                                values[f"error_{precision}"] > 1))
        selected = ("gapped", "ceiling", "leaked", "leak_atom", "high_atom", "norm",
                    "error_128", "error_256", "error_512")
        print("\t".join((str(n), *(fmt(values[key]) for key in selected), str(bits))))
    print(f"filter_rows\t{len(first)}\tfilter_fields\t{(len(fields)-1)*len(first)}")
    for description, outcome in predictions:
        print(f"{'PASS' if outcome else 'MISS'}\t{description}")
    print(f"predictions\t{sum(outcome for _, outcome in predictions)}/{len(predictions)}")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit("usage: compare.py DIRECT_MODES TRANSFORMED_MODES DIRECT_FILTER TRANSFORMED_FILTER")
    compare_modes(*sys.argv[1:3])
    compare_filters(*sys.argv[3:5])
