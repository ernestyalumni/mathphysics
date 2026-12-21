#!/usr/bin/env python3
"""Exact cap-two directed ratio certificates on product-simplex charts."""
import argparse
import csv
import hashlib
import itertools
import importlib.util
import json
import math
import os
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

import product_simplex_bernstein as psb

CONVERSION_SHA = "e90b64c570e147c21da1aa6a1bceec5dd0b9d2498dc75b22b0fde9df179f549c"
KERNEL_SHA = "defa70aa4118b933eae93d4f948f9b52128abfdbba09692aac4c07d42642b9d2"
HELDOUT_SHA = "6120ac80092a7462a62ba0ac5529d01f305d3bac53b07d0a8510fd82a9ae05c4"
HELDOUT_NUMERATORS = ((1,2,2,4),(2,1,-4,2),(2,-4,2,1))
HELDOUT_DENOMINATOR = 5
MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
BASE_TARGETS = ("e0", "e", "u", "w0", "w")
TARGETS = (*BASE_TARGETS, "ell", "S")
BUDGETS = {
    "combined": dict(zip(("u", "ell", "S"), map(F, (".074", ".245", ".171")))),
    "hybrid": dict(zip(BASE_TARGETS, map(F, (".03", ".04", ".06", ".025", ".22")))),
    "N38k": dict(zip(BASE_TARGETS, map(F, (".045", ".09", ".05", ".07", ".22")))),
    "relaxed": dict(zip(BASE_TARGETS, map(F, (".04", ".06", ".07", ".04", ".24")))),
}
FOURIER_HEADER = ("j1", "j2", "j3", "R1", "R2", "R3", "moment",
                  "re_num", "re_den", "im_num", "im_den")
CONVERSION_HEADER = (*FOURIER_HEADER[:6], "a1", "a2", "a3", "p", "q", "r", "omega",
                     "re_num", "re_den", "im_num", "im_den")
INVARIANT_HEADER = ("a1", "a2", "a3", "p", "q", "r", "omega", "moment", "num", "den")
EPS = F(1, 50_000_000_000_000)
MEAN_BOUND = F(14, 25)-F(424, 1_000_000)
DIMS = (1, 2, 3)
GROUP_SLICES = (slice(0, 1), slice(1, 3), slice(3, 6))
DEGREE = 8
MAX_NODES = 64
MAX_DEPTH = 10


def require(condition, message):
    if not condition:
        raise ValueError(message)


def file_sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def rat(n, d):
    r = F(int(n), int(d))
    require(str(r.numerator) == n and str(r.denominator) == d, "noncanonical rational")
    return r


def csv_rows(path, header):
    with path.open(newline="", encoding="ascii") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == header, f"header: {path.name}")
        for row in reader:
            require(len(row) == len(header), "CSV width")
            yield row


def weights(key):
    a, b, c, p, q, r, o = key
    return a+p+q+o, b+p+r+o, c+q+r+o


FOURIER_KEYS = tuple((*n, *r)
                     for n in itertools.product(range(5), repeat=3)
                     for r in itertools.product(*(range(0, 2*j+1, 2) for j in n))
                     if abs(r[0]-r[1]) <= r[2] <= r[0]+r[1])
INVARIANT_KEYS = tuple((*key, o)
                       for key in itertools.product(range(5), repeat=6)
                       for o in range(2) if max(weights((*key, o))) <= 4)


def complex_product(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def read_invariant(fourier, conversion, sha, destination):
    require(file_sha(fourier) == sha, "Fourier seal mismatch")
    require(file_sha(conversion) == CONVERSION_SHA, "F1b conversion seal mismatch")
    require(len(FOURIER_KEYS) == len(INVARIANT_KEYS) == 1359, "degree-four basis count")
    data = {}
    expected = ((key, moment) for key in FOURIER_KEYS for moment in MOMENTS)
    for (key, moment), row in zip(expected, csv_rows(fourier, FOURIER_HEADER), strict=True):
        require(tuple(map(int, row[:6])) == key and row[6] == moment, "Fourier row order")
        value = rat(*row[7:9]), rat(*row[9:11])
        if moment == "M" and max(key[:3]) > 2:
            require(not any(value), "mean Fourier degree above two")
        data[key, moment] = value
    real = {moment: {} for moment in MOMENTS}
    imag = {moment: {} for moment in MOMENTS}
    invariant_set = set(INVARIANT_KEYS)
    previous = None
    columns = set()
    count = 0
    for row in csv_rows(conversion, CONVERSION_HEADER):
        key, powers = tuple(map(int, row[:6])), tuple(map(int, row[6:13]))
        order = (key, powers)
        require(order > previous if previous is not None else True, "conversion order")
        previous = order
        require((key, "M") in data and powers in invariant_set, "conversion key")
        require(all(d <= j for d, j in zip(weights(powers), key[:3])),
                "conversion column degree")
        value = rat(*row[13:15]), rat(*row[15:17])
        require(any(value), "stored zero conversion entry")
        columns.add(key)
        count += 1
        for moment in MOMENTS:
            result = complex_product(value, data[key, moment])
            for destination_table, component in ((real, result[0]), (imag, result[1])):
                if component:
                    table = destination_table[moment]
                    table[powers] = table.get(powers, F(0)) + component
    require(count == 13943 and columns == set(FOURIER_KEYS), "complete conversion coverage")
    require(all(not any(table.values()) for table in imag.values()), "nonreal invariant polynomial")
    real = {m: {k: v for k, v in table.items() if v} for m, table in real.items()}
    require(all(max(weights(k)) <= 2 for k in real["M"]), "invariant mean degree")
    with destination.open("x", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(INVARIANT_HEADER)
        for key in INVARIANT_KEYS:
            for moment in MOMENTS:
                value = real[moment].get(key, F(0))
                writer.writerow((*key, moment, value.numerator, value.denominator))
    scale = math.lcm(EPS.denominator, *(v.denominator for table in real.values() for v in table.values()))
    integer = {moment: {key: int(scale*value) for key, value in table.items()}
               for moment, table in real.items()}
    require(all(F(integer[m][k], scale) == v for m, table in real.items() for k, v in table.items()),
            "integer coefficient scaling")
    return integer, scale


def heldout_check(coefficients, scale, moments_file, destination):
    require(file_sha(moments_file) == HELDOUT_SHA, "sealed E2d held-out moment hash")
    quaternions = tuple(tuple(F(x,HELDOUT_DENOMINATOR) for x in q) for q in HELDOUT_NUMERATORS)
    require(all(sum(x*x for x in q) == 1 for q in quaternions), "held-out quaternion norm")
    v1,v2,v3 = (q[1:] for q in quaternions)
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    cross = (v2[1]*v3[2]-v2[2]*v3[1],v2[2]*v3[0]-v2[0]*v3[2],
             v2[0]*v3[1]-v2[1]*v3[0])
    invariants = (*[q[0] for q in quaternions],dot(v1,v2),dot(v1,v3),dot(v2,v3),dot(v1,cross))
    require(invariants == (F(1,5),F(2,5),F(2,5),F(2,25),F(0),F(-2,5),F(-18,25)),
            "held-out invariant orientation")
    powers = [tuple(x**i for i in range(5)) for x in invariants]
    values = {}
    source = csv_rows(moments_file,("moment","re_num","re_den","im_num","im_den"))
    for moment,row in zip(MOMENTS,source,strict=True):
        require(row[0] == moment and rat(*row[3:5]) == 0, "held-out moment schema")
        expected = rat(*row[1:3])
        actual = sum((value*math.prod(powers[i][e] for i,e in enumerate(key))
                      for key,value in coefficients[moment].items()),F(0))/scale
        require(actual == expected, f"held-out exact mismatch {moment}")
        values[moment] = str(actual)
    report = {"sha256":HELDOUT_SHA, "equal_fields":len(values),
              "invariants":list(map(str,invariants)), "moments":values}
    with destination.open("x",encoding="ascii") as stream:
        json.dump(report,stream,sort_keys=True,indent=2)
        stream.write("\n")
    print("PASS E2d exact fixed rational ancestor, six raw moments",flush=True)


def add_scaled(destination, source, scale):
    if scale:
        for key, value in source.items():
            updated = destination.get(key, 0) + scale*value
            if updated:
                destination[key] = updated
            else:
                destination.pop(key, None)


def combine(*terms):
    result = {}
    for scale, table in terms:
        add_scaled(result, table, scale)
    return result


@lru_cache(maxsize=None)
def radial_power(dim, power, sign):
    result = {}
    for counts in psb.compositions(power, dim+1):
        coefficient = math.factorial(power)//math.prod(math.factorial(k) for k in counts)
        exponents = tuple(2*k for k in counts[1:])
        result[exponents] = coefficient*sign**sum(counts[1:])
    return result


@lru_cache(maxsize=None)
def group_factor(dim, scalar_power, denom_power, shift):
    result = {}
    for a, x in radial_power(dim, scalar_power, -1).items():
        for b, y in radial_power(dim, denom_power, 1).items():
            key = tuple(i+j+k for i, j, k in zip(a, b, shift))
            result[key] = result.get(key, 0)+x*y
    return tuple((k, v) for k, v in result.items() if v)


def chart_numerator(polynomial, chart, degree):
    signs = tuple(1 if sign == "+" else -1 for sign in chart)
    result = {}
    for key, coefficient in polynomial.items():
        a, b, c, p, q, r, o = key
        d1, d2, d3 = weights(key)
        require(max(d1, d2, d3) <= degree, "weighted chart degree")
        common = coefficient*signs[0]**a*signs[1]**b*signs[2]**c*4**(p+q+r)*8**o
        first = group_factor(1, a, degree-d1, (p+q+o,))
        for j in range(r+1):
            prefactor = common*math.comb(r, j)
            second = group_factor(2, b, degree-d2, (p+j, r-j+o))
            third = group_factor(3, c, degree-d3, (q+j, r-j, o))
            for x, vx in first:
                for y, vy in second:
                    factor = prefactor*vx*vy
                    for z, vz in third:
                        exponents = (*x, *y, *z)
                        result[exponents] = result.get(exponents, 0)+factor*vz
    result = {key: value for key, value in result.items() if value}
    require(all(max(sum(key[section]) for section in GROUP_SLICES) <= 2*degree
                for key in result), "separate chart degree")
    return result


def denominator(degree):
    groups = [radial_power(dim, degree, 1) for dim in DIMS]
    return {(*x, *y, *z): vx*vy*vz for x, vx in groups[0].items()
            for y, vy in groups[1].items() for z, vz in groups[2].items()}


def square(polynomial):
    entries = list(polynomial.items())
    result = {}
    for i, (a, x) in enumerate(entries):
        diagonal = tuple(2*k for k in a)
        result[diagonal] = result.get(diagonal, 0)+x*x
        for j in range(i+1, len(entries)):
            b, y = entries[j]
            key = tuple(k+l for k, l in zip(a, b))
            result[key] = result.get(key, 0)+2*x*y
    return {key: value for key, value in result.items() if value}


def evaluate_integer_poly(polynomial, point, group_degree):
    """Evaluate with integer homogeneous group numerators, then one exact division."""
    denominators = [math.lcm(*(x.denominator for x in point[section])) for section in GROUP_SLICES]
    values = [tuple(int(den*x) for x in point[section])
              for den, section in zip(denominators, GROUP_SLICES)]
    @lru_cache(maxsize=None)
    def factor(g, exponents):
        return denominators[g]**(group_degree-sum(exponents))*math.prod(
            x**e for x, e in zip(values[g], exponents))
    numerator = sum(value*math.prod(factor(g, key[section])
                                    for g, section in enumerate(GROUP_SLICES))
                    for key, value in polynomial.items())
    return F(numerator, math.prod(d**group_degree for d in denominators))


def point_invariants(chart, point):
    s, u, v, w, z, h = point
    squared = (s*s, u*u+v*v, w*w+z*z+h*h)
    D = tuple(1+value for value in squared)
    a, b, c = tuple((1 if sign == "+" else -1)*(1-value)/den
                    for sign, value, den in zip(chart, squared, D))
    vals = (a, b, c, 4*s*u/(D[0]*D[1]), 4*s*w/(D[0]*D[2]),
            4*(u*w+v*z)/(D[1]*D[2]), 8*s*v*h/math.prod(D))
    return vals, math.prod(D)


class ChartEvaluator:
    def __init__(self, coefficients, scale, chart):
        self.coefficients = coefficients
        self.scale = scale
        self.chart = chart

    @lru_cache(maxsize=192)
    def moments(self, point):
        vals, den = point_invariants(self.chart, point)
        powers = [tuple(x**i for i in range(5)) for x in vals]
        out = {}
        for moment, table in self.coefficients.items():
            out[moment] = sum((value*math.prod(powers[i][e] for i, e in enumerate(key))
                               for key, value in table.items()), F(0))/self.scale
        require(out["M"]-EPS >= MEAN_BOUND-2*EPS > 0, "positive exact finite-mean margin")
        return out, den

    def signed(self, target, bound, point, upper=False):
        values, _ = self.moments(tuple(point))
        sign = EPS if upper else -EPS
        coefficient = mean_coefficient(target, bound)
        raw_weights, charge = raw_spec(target)
        shifted_mean = values["M"] + (sign if coefficient > 0 else -sign)
        return (coefficient*shifted_mean**2
                + sum(weight*values[m] for m, weight in raw_weights.items())
                + charge*sign)


def mean_coefficient(target, bound):
    if target in ("w0", "w"):
        return -(1-bound)
    if target == "ell":
        return bound
    if target == "S":
        return F(7,4)+bound
    return 1+bound


def raw_spec(target):
    if target in ("e0", "e", "u"):
        return {{"e0":"U0", "e":"U", "u":"Z"}[target]:F(-1)}, F(1)
    if target == "ell":
        return {"Z":F(1), "V":F(-3,5), "V0":F(-2,5)}, F(2)
    if target == "S":
        return {"Z":F(1), "U0":F(-7,4), "V0":F(-17,20), "V":F(-3,20)}, F(15,4)
    U, V = ("U0", "V0") if target == "w0" else ("U", "V")
    return {U:F(1), "Z":F(1), V:F(-1)}, F(3)


def validate_chart(numerators, evaluator):
    for point in ((F(0),)*6, (F(1,3),F(-1,3),F(1,5),F(2,5),F(-1,7),F(1,4))):
        moments, D = evaluator.moments(point)
        for name, numerator in numerators.items():
            degree = 2 if name == "M" else 4
            actual = evaluate_integer_poly(numerator, point, 2*degree)/evaluator.scale
            require(actual == moments[name]*D**degree, "chart numerator identity")


def target_b(numerators, scale, d4, eps_integer, target):
    raw_weights, charge = raw_spec(target)
    local_scale = math.lcm(charge.denominator, *(x.denominator for x in raw_weights.values()))
    terms = [(int(scale*local_scale*weight), numerators[m]) for m,weight in raw_weights.items()]
    terms.append((-int(scale*eps_integer*local_scale*charge), d4))
    return combine(*terms), local_scale


def lower_controls(a, b, scale, linear_scale, target, bound):
    require(a.degree == b.degree == DEGREE and a.scale == b.scale, "integer control scale")
    coefficient = mean_coefficient(target, bound)
    den = math.lcm(linear_scale, coefficient.denominator)
    a_factor = int(coefficient*den)
    b_factor = den//linear_scale
    values = tuple(a_factor*x+b_factor*y for x,y in zip(a.values,b.values,strict=True))
    return psb.Controls(DEGREE,values,a.scale*scale**2*den)


def root_index(indices):
    _, positions, widths, strides = psb.index_layout(DEGREE)
    return sum(positions[g][indices[g]]*strides[g] for g in range(3))


def index_barycentric(index):
    layouts, _, widths, strides = psb.index_layout(DEGREE)
    return tuple(tuple(F(k, DEGREE) for k in layouts[g][(index//strides[g])%widths[g]])
                 for g in range(3))


@lru_cache(maxsize=1)
def uniform_weights():
    layouts, _, _, _ = psb.index_layout(DEGREE)
    return tuple(tuple(math.factorial(DEGREE)//math.prod(math.factorial(k) for k in idx)
                       for idx in group) for group in layouts)


def check_root(controls, vertices, evaluator, target, bound, root):
    corner_index = root_index(tuple((DEGREE,)+(0,)*d for d in DIMS))
    corner_point = tuple(F(v) for group in vertices for v in group[0])
    _, D = evaluator.moments(corner_point)
    require(F(controls.values[corner_index], controls.scale)
            == evaluator.signed(target, bound, corner_point)*D**4, "corner Bernstein identity")
    if root == 0:
        barycentric = tuple((F(1,d+1),)*(d+1) for d in DIMS)
        point = psb.chart_point(vertices, barycentric)
        _, D = evaluator.moments(point)
        weighted_sum = sum(value*math.prod(weight)
                           for value, weight in zip(controls.values,
                                                   itertools.product(*uniform_weights())))
        denominator = controls.scale*math.prod((d+1)**DEGREE for d in DIMS)
        require(F(weighted_sum, denominator) == evaluator.signed(target, bound, point)*D**4,
                "barycenter Bernstein identity")


def choose_edge(vertices):
    choices = []
    for g, dim in enumerate(DIMS):
        bounds = psb.ROOT_BOUNDS[psb.OFFSETS[g]:psb.OFFSETS[g+1]]
        for i in range(dim+1):
            for j in range(i+1, dim+1):
                distance = sum(((F(x)-F(y))/(hi-lo))**2
                               for x, y, (lo, hi) in zip(vertices[g][i], vertices[g][j], bounds))
                choices.append((distance, -g, -i, -j))
    _, g, i, j = max(choices)
    return -g, -i, -j


def atomic_json(path, record):
    temporary = path.with_suffix(".tmp")
    with temporary.open("w", encoding="ascii") as stream:
        json.dump(record, stream, sort_keys=True, indent=2)
        stream.write("\n")
    os.replace(temporary, path)


def root_record(budget, target, chart, root):
    return {"budget": budget, "target": target, "chart": chart, "root": root,
            "bound": str(BUDGETS[budget][target]), "status": "UNRESOLVED",
            "tokens": ["U"], "witness": None, "nodes": 0,
            "certified_leaves": 0, "unresolved_leaves": 1, "max_depth": 0}


def cover(record, controls, vertices, evaluator, path, max_nodes, max_depth,
          splitter=psb.bisect, witness_policy="all"):
    target, bound = record["target"], F(record["bound"])
    tokens = record["tokens"]

    def checkpoint():
        record["certified_leaves"] = tokens.count("P")
        record["unresolved_leaves"] = tokens.count("U")
        record["status"] = ("FAIL" if record["witness"] else
                            "UNRESOLVED" if record["unresolved_leaves"] else "PASS")
        atomic_json(path, record)

    def witness_at(leaf_vertices, current, min_index):
        points = (
            psb.chart_point(leaf_vertices, index_barycentric(min_index)),
            psb.chart_point(leaf_vertices, tuple((F(1,d+1),)*(d+1) for d in DIMS)),
        )
        for point in points:
            value = evaluator.signed(target, bound, point, upper=True)
            if value < 0:
                return {"parameters": list(map(str, point)), "upper": str(value)}
        return None

    def visit(index, current, leaf_vertices, depth):
        if record["nodes"] >= max_nodes or record["witness"]:
            return index+1
        record["nodes"] += 1
        record["max_depth"] = max(record["max_depth"], depth)
        min_index = min(range(len(current.values)), key=current.values.__getitem__)
        if current.values[min_index] >= 0:
            tokens[index] = "P"
            checkpoint()
            return index+1
        terminal = depth >= max_depth or record["nodes"] >= max_nodes
        if witness_policy == "all" or terminal:
            witness = witness_at(leaf_vertices, current, min_index)
            if witness:
                record["witness"] = witness
                checkpoint()
                return index+1
        if terminal:
            checkpoint()
            return index+1
        group, i, j = choose_edge(leaf_vertices)
        tokens[index:index+1] = [[group, i, j], "U", "U"]
        checkpoint()
        left, right = splitter(current, group, i, j)
        next_index = visit(index+1, left, psb.move_vertices(leaf_vertices,group,i,j,0),depth+1)
        del left
        return visit(next_index, right, psb.move_vertices(leaf_vertices,group,i,j,1),depth+1)

    visit(0, controls, vertices, 0)
    checkpoint()


def required_moments(targets):
    names = {"M"}
    for target in targets:
        names.update(raw_spec(target)[0])
    return tuple(m for m in MOMENTS if m in names)


def parse_roots(text):
    result = []
    for field in text.split(","):
        parts = field.split("-")
        require(len(parts) in (1,2), "invalid root selection")
        start = int(parts[0])
        end = int(parts[-1])
        require(0 <= start <= end < 12, "root index outside 0..11")
        result.extend(range(start,end+1))
    require(result and len(set(result)) == len(result), "duplicate/empty root selection")
    return tuple(sorted(result))


def run(args):
    require(file_sha(Path(psb.__file__)) == KERNEL_SHA, "independent F3 kernel source seal")
    if args.root_kernel == "flint":
        require(args.flint_helper is not None and args.flint_helper_sha256 is not None,
                "compiled and synthetically checked FLINT helper required")
        helper = args.flint_helper.resolve()
        require(file_sha(helper) == args.flint_helper_sha256, "FLINT helper seal")
        source = Path(__file__).with_name("F11-flint-root.py")
        spec = importlib.util.spec_from_file_location("f11_flint_root", source)
        optimized = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(optimized)
        def root_convert(poly, vertices):
            return optimized.convert(poly, vertices, DEGREE, helper)
        print("Using exact native FLINT root kernel", args.flint_helper_sha256, flush=True)
    else:
        def root_convert(poly, vertices):
            return psb.convert(poly, vertices, DEGREE)
        print("Using exact F3 reference root kernel", flush=True)
    if args.split_kernel == "native":
        require(args.split_helper is not None and args.split_helper_sha256 is not None,
                "synthetically verified native split helper required")
        split_helper = args.split_helper.resolve()
        require(file_sha(split_helper) == args.split_helper_sha256, "split helper seal")
        source = Path(__file__).with_name("F11-native-split.py")
        spec = importlib.util.spec_from_file_location("f11_native_split",source)
        native = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(native)
        def splitter(controls,g,i,j):
            return native.bisect(controls,g,i,j,split_helper)
        print("Using exact native split helper",args.split_helper_sha256,flush=True)
    else:
        splitter = psb.bisect
    print("Witness policy",args.witness_policy,flush=True)
    require(0 < args.max_nodes <= MAX_NODES and 0 <= args.max_depth <= MAX_DEPTH,
            "registered root limits")
    budgets = tuple(b for b in BUDGETS if b in (args.budget or ("hybrid","N38k","relaxed")))
    targets = tuple(t for t in TARGETS if t in args.target)
    require(budgets and targets and all(t in BUDGETS[b] for b in budgets for t in targets),
            "empty or incompatible allocation/target selection")
    chart = args.chart
    roots = tuple(psb.root_vertices())
    selected_roots = parse_roots(args.roots)
    require(len(roots) == len(set(roots)) == 12, "product-simplex root count")
    args.output_dir.mkdir(exist_ok=False)
    manifest = {"fourier_sha256": args.fourier_sha256, "conversion_sha256": CONVERSION_SHA,
                "invariant_sha256": None, "epsilon": str(EPS), "budgets": list(budgets),
                "targets": list(targets), "chart": chart, "max_nodes": args.max_nodes,
                "max_depth": args.max_depth,
                "statuses": {b: {t: "UNRESOLVED" for t in targets} for b in budgets},
                "complete": False, "selected_roots":list(selected_roots)}
    records = {}
    paths = {}
    for budget, target, root in itertools.product(budgets, targets, range(len(roots))):
        key = budget, target, root
        records[key] = root_record(budget, target, chart, root)
        paths[key] = args.output_dir/f"root-{budget}-{target}-{chart}-{root:02d}.json"
        atomic_json(paths[key], records[key])
    manifest_path = args.output_dir/"manifest.json"
    atomic_json(manifest_path, manifest)
    invariant_file = args.output_dir/"invariant.csv"
    coefficients, scale = read_invariant(args.fourier, args.conversion,
                                         args.fourier_sha256, invariant_file)
    manifest["invariant_sha256"] = file_sha(invariant_file)
    atomic_json(manifest_path, manifest)
    heldout_check(coefficients,scale,args.heldout_moments,args.output_dir/"heldout.json")
    evaluator = ChartEvaluator(coefficients, scale, chart)
    numerators = {m: chart_numerator(coefficients[m], chart, 2 if m == "M" else 4)
                  for m in required_moments(targets)}
    validate_chart(numerators, evaluator)
    eps_integer = int(EPS*scale)
    require(F(eps_integer, scale) == EPS, "rounding allowance integer")
    d2, d4 = denominator(2), denominator(4)
    need_e = any(t not in ("w0","w") for t in targets)
    need_w = any(t in ("w0", "w") for t in targets)
    a_polys = {}
    if need_e:
        a_polys["e"] = square(combine((1,numerators["M"]), (-eps_integer,d2)))
    if need_w:
        a_polys["w"] = square(combine((1,numerators["M"]), (eps_integer,d2)))
    b_polys = {target: target_b(numerators, scale, d4, eps_integer, target) for target in targets}
    del numerators, d2, d4
    print("PASS sealed inputs, all 1359 invariant keys, exact chart and positive mean controls", flush=True)
    for root in selected_roots:
        vertices = roots[root]
        a_controls = {kind: root_convert(poly, vertices) for kind, poly in a_polys.items()}
        for target in targets:
            active = [b for b in budgets if manifest["statuses"][b][target] != "FAIL"]
            if not active:
                continue
            kind = "w" if target in ("w0","w") else "e"
            b_poly, linear_scale = b_polys[target]
            b_control = root_convert(b_poly, vertices)
            for budget in active:
                key = budget, target, root
                current = lower_controls(a_controls[kind], b_control, scale, linear_scale, target,
                                         BUDGETS[budget][target])
                check_root(current, vertices, evaluator, target, BUDGETS[budget][target], root)
                cover(records[key], current, vertices, evaluator, paths[key],
                      args.max_nodes, args.max_depth, splitter, args.witness_policy)
                status = records[key]["status"]
                if status == "FAIL":
                    manifest["statuses"][budget][target] = "FAIL"
                elif all(records[budget,target,r]["status"] == "PASS" for r in range(len(roots))):
                    manifest["statuses"][budget][target] = "PASS"
                atomic_json(manifest_path, manifest)
                print(budget, target, chart, root, status, records[key]["nodes"], flush=True)
            del b_control
        del a_controls
    manifest["complete"] = True
    atomic_json(manifest_path, manifest)
    print(json.dumps(manifest["statuses"], sort_keys=True), flush=True)


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--fourier", required=True, type=Path)
    parser.add_argument("--fourier-sha256", required=True)
    parser.add_argument("--conversion", required=True, type=Path)
    parser.add_argument("--heldout-moments", required=True, type=Path)
    parser.add_argument("--chart", required=True, choices=["".join(s) for s in itertools.product("+-", repeat=3)])
    parser.add_argument("--budget", choices=BUDGETS, action="append")
    parser.add_argument("--target", required=True, choices=TARGETS, action="append")
    parser.add_argument("--root-kernel", choices=("flint","reference"), default="flint")
    parser.add_argument("--flint-helper", type=Path)
    parser.add_argument("--flint-helper-sha256")
    parser.add_argument("--split-kernel",choices=("native","reference"),default="reference")
    parser.add_argument("--split-helper",type=Path)
    parser.add_argument("--split-helper-sha256")
    parser.add_argument("--witness-policy",choices=("leaves","all"),default="leaves")
    parser.add_argument("--roots",default="0-11")
    parser.add_argument("--max-nodes", type=int, default=MAX_NODES)
    parser.add_argument("--max-depth", type=int, default=MAX_DEPTH)
    parser.add_argument("--output-dir", required=True, type=Path)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
