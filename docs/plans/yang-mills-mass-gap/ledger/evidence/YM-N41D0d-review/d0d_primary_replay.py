"""Replay a primary D0d cover record, directly polarizing the power polynomial on its leaves."""
import argparse
import hashlib
import json
import re
from fractions import Fraction
from itertools import product
from math import comb, lcm
from pathlib import Path

import d0d_signed_chart_review as chart

CHARTS = {"".join(s) for s in product("+-", repeat=3)}
ROOT = tuple((Fraction(lo), Fraction(1)) for lo in chart.LOW)


def unique_fields(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError("duplicate JSON field")
        obj[key] = value
    return obj


def select_record(data, key):
    records = json.loads(data, object_pairs_hook=unique_fields)
    if not isinstance(records, list):
        records = [records]
    indexed = {}
    for record in records:
        if not isinstance(record, dict):
            raise ValueError("expected a root record")
        k = record["budget"], record["chart"], record["target"]
        if k[0] not in chart.ALLOC or k[1] not in CHARTS or k[2] not in chart.TARGETS:
            raise ValueError("unknown root identity")
        if k in indexed:
            raise ValueError("duplicate root")
        indexed[k] = record
    if key not in indexed:
        raise ValueError("requested root missing")
    return indexed[key]


def leaves(tape):
    if not isinstance(tape, str) or not 1 <= len(tape) <= chart.LIMIT:
        raise ValueError("bad tape size")
    pending = [(0, ROOT)]
    for tag in tape:
        if not pending:
            raise ValueError("trailing tokens")
        depth, box = pending.pop()
        if tag in "P?":
            yield tag, box
        elif tag in "012345" and depth < chart.DEPTH:
            axis = int(tag)
            lo, hi = box[axis]
            mid = (lo+hi)/2
            for segment in ((mid, hi), (lo, mid)):
                pending.append((depth+1, box[:axis]+(segment,)+box[axis+1:]))
        else:
            raise ValueError("invalid split or depth")
    if pending:
        raise ValueError("missing child")


def polarization(lo, hi):
    # Degree-four blossom of x^k = elementary symmetric function / C(4,k).
    # At i upper and 4-i lower endpoints, work in one positive integer scale.
    den = lcm(lo.denominator, hi.denominator)
    a, b = int(lo*den), int(hi*den)
    weights = []
    for i in range(5):
        row = []
        for k in range(5):
            value = sum(comb(i,j)*comb(4-i,k-j)*b**j*a**(k-j)
                        for j in range(max(0,k-4+i), min(i,k)+1))
            row.append(value*(12//comb(4,k))*den**(4-k))
        weights.append(row)
    return weights, 12*den**4


def integer_terms(power):
    scale = lcm(*(x.denominator for x in power.values()))
    return [(i, int(x*scale)) for i,x in power.items()], scale


def leaf_minimum(terms, scale, box):
    # Contract one tensor axis at a time, grouping equal unprocessed suffixes.
    # At the end the keys are the 6 Bernstein indices in original axis order.
    values = dict(terms)
    for axis, (lo, hi) in enumerate(box):
        weights, factor = polarization(lo, hi)
        scale *= factor
        out = {}
        for key, val in values.items():
            prefix, degree, suffix = key[:axis], key[axis], key[axis+1:]
            for i in range(5):
                x = weights[i][degree]
                if x:
                    pos = prefix+(i,)+suffix
                    out[pos] = out.get(pos, 0) + val*x
        values = {k:v for k,v in out.items() if v}
    minimum = min(values.values(), default=0)
    if len(values) < chart.SIZE:
        minimum = min(0, minimum)
    return Fraction(minimum, scale)


def rational(value):
    if not isinstance(value, str) or re.fullmatch(r"-?[0-9]+(/[1-9][0-9]*)?", value) is None:
        raise ValueError("expected an exact signed integer or fraction string")
    return Fraction(value)


def verify(table, record):
    name, target = record["budget"], record["target"]
    signs = tuple(1 if s == "+" else -1 for s in record["chart"])
    threshold = chart.ALLOC[name][chart.TARGETS.index(target)]
    cells = list(leaves(record["tape"]))
    witness = record["witness"]
    upper = None
    if witness is not None:
        if not isinstance(witness, dict) or not isinstance(witness["parameters"], list):
            raise ValueError("invalid witness")
        t = tuple(map(rational, witness["parameters"]))
        upper = chart.upper_at(table, signs, t, target, threshold)
        if upper != rational(witness["upper_signed"]):
            raise ValueError("witness upper differs from independent value")
        if not any(tag=="?" and all(lo<=x<=hi for x,(lo,hi) in zip(t, box)) for tag,box in cells):
            raise ValueError("witness outside unresolved leaves")
    margins = []
    if any(tag == "P" for tag,_ in cells):
        terms, scale = integer_terms(chart.lower_polynomial(table, signs, target, threshold))
        for tag, box in cells:
            if tag == "P":
                margin = leaf_minimum(terms, scale, box)
                if margin < 0:
                    raise ValueError("P leaf fails exact Bernstein lower bound")
                margins.append(margin)
    if upper is not None and upper < 0:
        status = "FAIL"
    elif len(margins) == len(cells):
        status = "PASS"
    else:
        status = "UNRESOLVED"
    if record["status"] != status:
        raise ValueError("claimed status differs from replay")
    return dict(status=status, certified_leaves=len(margins), open_leaves=len(cells)-len(margins),
                least_cleared_margin=str(min(margins)) if margins else None,
                upper_signed=str(upper) if upper is not None else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coefficients", type=Path)
    parser.add_argument("sha256")
    parser.add_argument("primary_json", type=Path)
    parser.add_argument("allocation", choices=chart.ALLOC)
    parser.add_argument("chart", choices=sorted(CHARTS))
    parser.add_argument("target", choices=chart.TARGETS)
    args = parser.parse_args()
    data = args.primary_json.read_bytes()
    record = select_record(data, (args.allocation, args.chart, args.target))
    table = chart.read_input(args.coefficients, args.sha256)
    result = verify(table, record)
    print(json.dumps(dict(coefficient_sha256=args.sha256, primary_json_sha256=hashlib.sha256(data).hexdigest(),
                          budget=args.allocation, chart=args.chart, target=args.target, **result)))


if __name__ == "__main__":
    main()
