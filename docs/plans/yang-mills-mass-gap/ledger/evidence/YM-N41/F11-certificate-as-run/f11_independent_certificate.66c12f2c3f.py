"""Independent exact F11 checker. No primary subdivision or chart code imported.

Input is the sealed cap-two Fourier table, verified F1b map and one or more
certificate directories. Output confirms exact finite cutoff signs only.
"""
import argparse
import csv
from fractions import Fraction as F
from functools import cache, lru_cache
from hashlib import sha256
from itertools import permutations, product
import json
from math import factorial, lcm, prod
from pathlib import Path

from f11_native_flint import fmpz_mat


CAP = 4
DEGREE = 8
GROUPS = (1, 2, 3)
MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
TARGETS = ("e0", "e", "u", "w0", "w")
COMBINED_TARGETS = ("u", "ell", "S")
BUDGETS = {
    name: dict(zip(TARGETS, map(F, bounds)))
    for name, bounds in (
        ("hybrid", (".03", ".04", ".06", ".025", ".22")),
        ("N38k", (".045", ".09", ".05", ".07", ".22")),
        ("relaxed", (".04", ".06", ".07", ".04", ".24")),
    )
}
BUDGETS["combined"] = dict(zip(COMBINED_TARGETS, map(F, (".074", ".245", ".171"))))
EPSILON = F(1, 50_000_000_000_000)
MAP_SHA = "e90b64c570e147c21da1aa6a1bceec5dd0b9d2498dc75b22b0fde9df179f549c"
HELDOUT_SHA = "6120ac80092a7462a62ba0ac5529d01f305d3bac53b07d0a8510fd82a9ae05c4"
FOURIER_HEADER = ("j1", "j2", "j3", "R1", "R2", "R3")
MONOMIAL_HEADER = ("a1", "a2", "a3", "p", "q", "r", "omega")
GAUSSIAN_HEADER = ("re_num", "re_den", "im_num", "im_den")
BOUNDS = (((0, 1),), ((-1, 1), (0, 1)), ((-1, 1), (-1, 1), (-1, 1)))
CHARTS = tuple("".join(x) for x in product("+-", repeat=3))
ZERO = (0,) * 6
I_ZERO = (0,) * 7


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def rational(text):
    require(isinstance(text, str), "expected rational string")
    value = F(text)
    require(text == str(value), "noncanonical rational string")
    return value


def fraction_fields(num, den):
    a, b = int(num), int(den)
    require(str(a) == num and str(b) == den and b > 0,
            "noncanonical fraction fields")
    result = F(a, b)
    require(result.numerator == a and result.denominator == b,
            "unreduced fraction fields")
    return result


def gaussian_fields(fields):
    return fraction_fields(*fields[:2]), fraction_fields(*fields[2:])


def csv_rows(path, header):
    with path.open(newline="") as source:
        reader = csv.reader(source)
        require(tuple(next(reader)) == header, f"wrong header in {path.name}")
        for row in reader:
            require(len(row) == len(header), f"wrong row width in {path.name}")
            yield row



def check_heldout(raw, path):
    # E2d directly evaluated the fixed cap-two ancestor at the same grid20.
    # Derive the invariant arguments independently from the three quaternions.
    require(digest(path) == HELDOUT_SHA, "E2d exact held-out SHA mismatch")
    quats = tuple(tuple(F(v,5) for v in row) for row in
                  ((1,2,2,4),(2,1,-4,2),(2,-4,2,1)))
    require(all(sum(x*x for x in q)==1 for q in quats), "nonunit held-out quaternion")
    a,b,c = (q[1:] for q in quats)
    dot = lambda x,y: sum(s*t for s,t in zip(x,y))
    cross = (b[1]*c[2]-b[2]*c[1], b[2]*c[0]-b[0]*c[2],
             b[0]*c[1]-b[1]*c[0])
    argument = tuple(q[0] for q in quats)+(dot(a,b),dot(a,c),dot(b,c),dot(a,cross))
    require(argument == tuple(map(F,("1/5","2/5","2/5","2/25","0","-2/5","-18/25"))),
            "held-out invariant orientation mismatch")
    for row,name in zip(csv_rows(path,("moment",)+GAUSSIAN_HEADER),MOMENTS,strict=True):
        require(row[0] == name, "E2d exact held-out moment order mismatch")
        expected = gaussian_fields(row[1:])
        require(expected == (evaluate(raw[name],argument),F(0)),
                f"exact E2d full Fourier held-out moment mismatch: {name}")


def add_term(poly, key, value):
    if value:
        value += poly.get(key, 0)
        if value:
            poly[key] = value
        else:
            poly.pop(key, None)


def invariant_weights(exponents):
    a, b, c, p, q, r, omega = exponents
    return a + p + q + omega, b + p + r + omega, c + q + r + omega


def invariant_keys():
    # Direct invariant monomials, with at most one oriented volume factor.
    return tuple(e for stem in product(range(CAP + 1), repeat=6)
                 for e in (stem + (0,), stem + (1,))
                 if max(invariant_weights(e)) <= CAP)


def fourier_keys():
    out = []
    for js in product(range(CAP + 1), repeat=3):
        for rs in product(*(range(0, 2*j + 1, 2) for j in js)):
            if abs(rs[0] - rs[1]) <= rs[2] <= rs[0] + rs[1]:
                out.append(js + rs)
    return tuple(out)


def load_fourier(fourier, conversion):
    keys = fourier_keys()
    key_set = set(keys)
    invariant = invariant_keys()
    invariant_set = set(invariant)
    require(len(keys) == len(invariant) == 1359, "wrong basis cardinality")
    require(digest(conversion) == MAP_SHA, "F1b identity table SHA mismatch")
    raw = {}
    expected = [(k, m) for k in keys for m in MOMENTS]
    for row, pair in zip(
            csv_rows(fourier, FOURIER_HEADER + ("moment",) + GAUSSIAN_HEADER),
            expected, strict=True):
        key = tuple(map(int, row[:6]))
        m = row[6]
        require((key, m) == pair, "missing, duplicate or out-of-order Fourier row")
        z = gaussian_fields(row[7:])
        if m == "M" and max(key[:3]) > 2:
            require(z == (0, 0), "nonzero degree above the cap-two mean")
        raw[key, m] = z

    out_real = {m: {} for m in MOMENTS}
    out_imag = {m: {} for m in MOMENTS}
    seen_columns = set()
    last = None
    count = 0
    for row in csv_rows(conversion, FOURIER_HEADER + MONOMIAL_HEADER + GAUSSIAN_HEADER):
        key = tuple(map(int, row[:6]))
        monomial = tuple(map(int, row[6:13]))
        pair = key, monomial
        require(key in key_set and monomial in invariant_set
                and (last is None or last < pair), "invalid F1b sparse order/key")
        last = pair
        require(all(x <= y for x, y in zip(invariant_weights(monomial), key[:3])),
                "F1b column violates the local quaternion degree")
        re, im = gaussian_fields(row[13:])
        require((re, im) != (0, 0), "explicit zero sparse F1b entry")
        for m in MOMENTS:
            a, b = raw[key, m]
            add_term(out_real[m], monomial, a*re-b*im)
            add_term(out_imag[m], monomial, a*im+b*re)
        seen_columns.add(key)
        count += 1
    require(seen_columns == key_set and count == 13_943,
            "incomplete F1b conversion")
    require(all(not p for p in out_imag.values()), "nonreal invariant moment")
    require(all(max(invariant_weights(e)) <= 2 for e in out_real["M"]),
            "nonzero high-degree invariant mean")
    return out_real, invariant


def compare_invariant(path, raw, invariant):
    expected = [(e, m) for e in invariant for m in MOMENTS]
    header = MONOMIAL_HEADER + ("moment", "num", "den")
    for row, pair in zip(csv_rows(path, header), expected, strict=True):
        e = tuple(map(int, row[:7]))
        m = row[7]
        require((e, m) == pair, "incomplete or out-of-order invariant table")
        require(fraction_fields(*row[8:]) == raw[m].get(e, 0),
                f"wrong converted invariant coefficient {e}, {m}")


def multiply(left, right):
    out = {}
    for x, a in left.items():
        for y, b in right.items():
            add_term(out, tuple(i+j for i, j in zip(x, y)), a*b)
    return out


def square(poly):
    return multiply(poly, poly)


def linear(*weighted):
    out = {}
    for coefficient, poly in weighted:
        for e, value in poly.items():
            add_term(out, e, coefficient*value)
    return out


def chart_atomic(chart):
    coordinates = tuple({tuple(int(j == i) for j in range(6)): 1}
                        for i in range(6))
    s, u, v, w, z, h = coordinates
    one = {ZERO: 1}
    d = []
    scalars = []
    for j, group in enumerate(((s,), (u, v), (w, z, h))):
        norm = linear(*[(1, square(x)) for x in group])
        d.append(linear((1, one), (1, norm)))
        sign = 1 if chart[j] == "+" else -1
        scalars.append(linear((sign, one), (-sign, norm)))
    p = linear((4, multiply(s, u)))
    q = linear((4, multiply(s, w)))
    r = linear((4, multiply(u, w)), (4, multiply(v, z)))
    omega = linear((8, multiply(multiply(s, v), h)))
    return tuple(scalars) + (p, q, r, omega), tuple(d)


def scaled_integer(poly):
    denominator = lcm(*(F(c).denominator for c in poly.values()))
    return denominator, {e: int(c * denominator) for e, c in poly.items() if c}


def cleared_power_polynomials(raw, chart):
    """Clear denominators by power four in each quaternion.

    Square M +/- epsilon *before* stereographic substitution, letting the
    chart identity evaluate omega squared directly. This avoids primary
    chart-square or recursive polynomial logic.
    """
    one = {I_ZERO: F(1)}
    minus = square(linear((1, raw["M"]), (-EPSILON, one)))
    plus = square(linear((1, raw["M"]), (EPSILON, one)))
    polys = {m: raw[m] for m in MOMENTS if m != "M"}
    polys.update({"minus": minus, "plus": plus, "one": one})
    bases, d = chart_atomic(chart)
    all_bases = bases + d

    @cache
    def base_power(index, power):
        if power == 0:
            return {ZERO: 1}
        return multiply(all_bases[index], base_power(index, power - 1))

    @lru_cache(maxsize=256)
    def term(e):
        weights = invariant_weights(e)
        require(max(weights) <= CAP, "signed polynomial exceeds degree")
        powers = e + tuple(CAP - n for n in weights)
        out = {ZERO: 1}
        for index, power in enumerate(powers):
            if power:
                out = multiply(out, base_power(index, power))
        return out

    # Open a monomial once and accumulate it into every base polynomial.
    # This is exact and avoids repeating common chart expansions for six
    # moments and the two independent directed squares.
    integral = {name: scaled_integer(poly) for name, poly in polys.items()}
    answers = {name: (scale, {}) for name, (scale, _) in integral.items()}
    exps = set().union(*(set(poly) for _, poly in integral.values()))
    for e in sorted(exps):
        image = term(e)
        for name, (_, poly) in integral.items():
            c = poly.get(e, 0)
            if not c:
                continue
            array = answers[name][1]
            for k, b in image.items():
                add_term(array, k, c*b)
    for _, array in answers.values():
        require(all(max(sum(e[:1]), sum(e[1:3]), sum(e[3:])) <= DEGREE
                    for e in array), "stereographic group degree exceeded")
    return answers


def signed_lower(powers, target, threshold):
    # D_i = 1 + sum x_i^2 > 0; multiplying by prod D_i^4 preserves sign.
    # C0s M_K >= .56-.000424 and |rounded M - M_K| <= epsilon,
    # so rounded M-epsilon >= .559576-2 epsilon > 0.
    if target in ("e0", "e", "u"):
        m = {"e0": "U0", "e": "U", "u": "Z"}[target]
        weights = (("minus", 1+threshold), (m, F(-1)), ("one", -EPSILON))
    elif target == "ell":
        weights = (("minus", threshold), ("Z", F(1)), ("V", F("-.6")),
                   ("V0", F("-.4")), ("one", -2*EPSILON))
    elif target == "S":
        weights = (("minus", F("1.75")+threshold), ("Z", F(1)),
                   ("U0", F("-1.75")), ("V0", F("-.85")),
                   ("V", F("-.15")), ("one", -F("3.75")*EPSILON))
    else:
        u, v = ("U0", "V0") if target == "w0" else ("U", "V")
        weights = ((u, F(1)), ("Z", F(1)), (v, F(-1)),
                   ("plus", -(1-threshold)), ("one", -3*EPSILON))
    terms = [(c / scale, a) for name, c in weights
             for scale, a in (powers[name],)]
    denominator = lcm(*(c.denominator for c, a in terms))
    poly = linear(*[(int(c*denominator), a) for c, a in terms])
    return denominator, poly


def root_layouts():
    groups = []
    for bounds in BOUNDS:
        n = len(bounds)
        result = []
        for order in permutations(range(n)):
            # Coordinate i is at its upper endpoint iff it has been visited.
            vertices = tuple(tuple(F(bounds[i][int(i in order[:j])])
                                   for i in range(n)) for j in range(n+1))
            result.append(vertices)
        groups.append(tuple(result))
    return tuple(product(*groups))


def split(vertices, group, i, j, child):
    groups = list(vertices)
    vv = list(groups[group])
    middle = tuple((a+b)/2 for a, b in zip(vv[i], vv[j]))
    vv[j if child == 0 else i] = middle
    groups[group] = tuple(vv)
    return tuple(groups)


@cache
def exponents(d):
    return tuple(k for k in product(range(DEGREE+1), repeat=d)
                 if sum(k) <= DEGREE)


@cache
def barycentric_indices(d):
    return tuple(k for k in product(range(DEGREE+1), repeat=d+1)
                 if sum(k) == DEGREE)


@cache
def falling(n, k):
    return factorial(n) // factorial(n-k) if k <= n else 0


@cache
def factorial_matrix(d):
    # For x^alpha in standard simplex affine coordinates, the degree-m
    # control is prod_i (k_i)_(alpha_i)/(m)_(|alpha|).
    # Scale the denominator by m!. Entries below are exact integers.
    return fmpz_mat([
        [prod(falling(n, a) for n, a in zip(k[1:], alpha))
         * factorial(DEGREE - sum(alpha)) for alpha in exponents(d)]
        for k in barycentric_indices(d)
    ])


@lru_cache(maxsize=48)
def direct_transform(vertices):
    """From power coefficients to control coefficients by direct affine expansion.

    Scale vertices by their common denominator v. For each original
    monomial expand x=a0+sum (ai-a0)t_i in integral coordinates.
    Multiplying by v^(m-degree) clears the affine denominator, and applying
    the falling factorial matrix clears m!. The total scale is positive.
    """
    d = len(vertices[0])
    scale = lcm(*(x.denominator for row in vertices for x in row))
    iv = tuple(tuple(int(scale*x) for x in row) for row in vertices)
    atoms = []
    for axis in range(d):
        atom = {(0,)*d: iv[0][axis]}
        for j in range(d):
            e = tuple(int(j == a) for a in range(d))
            atom[e] = iv[j+1][axis]-iv[0][axis]
        atoms.append({e: c for e, c in atom.items() if c})

    @cache
    def affine_power(e):
        if not any(e):
            return {(0,)*d: 1}
        axis = next(i for i, n in enumerate(e) if n)
        prev = tuple(n-int(j == axis) for j, n in enumerate(e))
        return multiply(affine_power(prev), atoms[axis])

    layout = exponents(d)
    columns = []
    for e in layout:
        column = affine_power(e)
        factor = scale ** (DEGREE - sum(e))
        columns.append([factor*column.get(alpha, 0) for alpha in layout])
    affine = fmpz_mat(list(map(list, zip(*columns))))
    return factorial_matrix(d) * affine, factorial(DEGREE)*scale**DEGREE


def integer_tensor(poly):
    layout = [exponents(d) for d in GROUPS]
    return fmpz_mat([
        [poly.get(a+b+c, 0) for b in layout[1] for c in layout[2]]
        for a in layout[0]
    ])


def mapped_controls(vertices, tensor):
    mats, factors = zip(*(direct_transform(group) for group in vertices))
    n1, n2, n3 = map(lambda d: len(exponents(d)), GROUPS)
    first = mats[0] * tensor
    # Rotate the tensor axes for exact integral matrix multiplication.
    second_input = fmpz_mat([
        [first[i, j*n3+k] for i in range(n1) for k in range(n3)]
        for j in range(n2)
    ])
    second = mats[1] * second_input
    third_input = fmpz_mat([
        [second[j, i*n3+k] for i in range(n1) for j in range(n2)]
        for k in range(n3)
    ])
    third = mats[2] * third_input
    return third, prod(factors)


def verify_controls(vertices, tensor, coefficient_scale):
    third, factor = mapped_controls(vertices, tensor)
    smallest = min(third[k, j] for k in range(third.nrows())
                   for j in range(third.ncols()))
    require(smallest >= 0, "claimed P leaf has negative exact Bernstein control")
    return F(int(smallest), coefficient_scale*factor)


def in_root(vertices, point):
    # For each ordered rectangular simplex, barycentric coefficients are
    # differences of the normalized ordered coordinates and the endpoints.
    pos = 0
    for bounds, group in zip(BOUNDS, vertices):
        n = len(bounds)
        local = point[pos:pos+n]
        normalized = []
        for axis, (lo, hi) in enumerate(bounds):
            if not lo <= local[axis] <= hi:
                return False
        for j in range(n):
            axis = next(a for a in range(n) if group[j][a] != group[j+1][a])
            lo, hi = bounds[axis]
            normalized.append((local[axis]-lo)/(hi-lo))
        if any(a < b for a, b in zip(normalized, normalized[1:])):
            return False
        pos += n
    return True


def evaluate(w, point):
    return sum((c*prod(x**a for x, a in zip(point, e)) for e, c in w.items()), F(0))


def signed_upper(raw, chart, target, t, point):
    bases, ds = chart_atomic(chart)
    den = tuple(evaluate(d, point) for d in ds)
    require(all(d >= 1 for d in den), "nonpositive stereographic denominator")
    numerators = tuple(evaluate(p, point) for p in bases)
    d1, d2, d3 = den
    inv = tuple(x/y for x, y in zip(numerators,
                  (d1,d2,d3,d1*d2,d1*d3,d2*d3,d1*d2*d3)))
    value = {name: evaluate(poly, inv) for name, poly in raw.items()}
    m = value["M"]
    require(m > EPSILON, "rounded mean lower endpoint not positive at witness")
    if target in ("e0", "e", "u"):
        chosen = {"e0": "U0", "e": "U", "u": "Z"}[target]
        return (1+t)*(m+EPSILON)**2 - value[chosen] + EPSILON
    if target == "ell":
        return t*(m+EPSILON)**2 + value["Z"] - F(".6")*value["V"] - F(".4")*value["V0"] + 2*EPSILON
    if target == "S":
        return (F("1.75")+t)*(m+EPSILON)**2 + value["Z"] - F("1.75")*value["U0"] - F(".85")*value["V0"] - F(".15")*value["V"] + F("3.75")*EPSILON
    u, v = ("U0","V0") if target=="w0" else ("U","V")
    return value[u] + value["Z"] - value[v] + 3*EPSILON - (1-t)*(m-EPSILON)**2


def duplicate_free_object(pairs):
    out = {}
    for k, v in pairs:
        require(k not in out, "duplicate JSON key")
        out[k] = v
    return out


def reject_float(_):
    raise ValueError("float JSON")


def read_json(path):
    with path.open() as source:
        return json.load(source, object_pairs_hook=duplicate_free_object,
                         parse_float=reject_float, parse_constant=reject_float)


def integer(x, name):
    require(type(x) is int and x >= 0, f"invalid {name}")
    return x


def root_record(path, raw, chart, budget, target, root_id, vertices, polynomial,
                node_limit, depth_limit, blossom=None):
    record = read_json(path)
    t = BUDGETS[budget][target]
    require((record["budget"],record["target"],record["chart"],record["root"])
            == (budget,target,chart,root_id), "wrong root identity")
    require(rational(record["bound"]) == t, "wrong rational bound")
    tokens = record["tokens"]
    require(type(tokens) is list and 0 < len(tokens) <= 2*node_limit+1,
            "invalid preorder tree length")
    counts = {"P":0, "U":0, "split":0, "depth":0}
    minimum = None
    coefficient_scale, power_tensor = polynomial
    check_leaf = (blossom.checker(vertices, power_tensor, coefficient_scale) if blossom
                  else lambda cell: verify_controls(cell, power_tensor, coefficient_scale))

    def walk(index, cell, depth):
        nonlocal minimum
        require(index < len(tokens) and depth <= depth_limit, "invalid preorder depth")
        counts["depth"] = max(depth, counts["depth"])
        token = tokens[index]
        if token == "P":
            counts["P"] += 1
            result = check_leaf(cell)
            minimum = result if minimum is None else min(result,minimum)
            return index+1
        if token == "U":
            counts["U"] += 1
            return index+1
        require(type(token) is list and len(token) == 3
                and all(type(x) is int for x in token), "invalid split token")
        group,i,j=token
        require(0 <= group < 3 and 0 <= i < j <= GROUPS[group], "invalid simplex edge")
        counts["split"] += 1
        mid=walk(index+1,split(cell,group,i,j,0),depth+1)
        return walk(mid,split(cell,group,i,j,1),depth+1)

    require(walk(0,vertices,0)==len(tokens), "unused preorder tokens")
    require(counts["P"]==integer(record["certified_leaves"],"certified count")
            and counts["U"]==integer(record["unresolved_leaves"],"unresolved count"),
            "tree leaf count disagreement")
    require(counts["P"]+counts["U"]==counts["split"]+1,"incomplete binary tree")
    visited=integer(record["nodes"],"nodes")
    require(counts["P"]+counts["split"] <= visited <= min(node_limit,len(tokens)),
            "incompatible visited node count")
    require(integer(record["max_depth"],"depth") <= counts["depth"], "bad depth")
    witness=record["witness"]
    witness_value=None
    if witness is not None:
        p=tuple(rational(s) for s in witness["parameters"])
        require(len(p)==6 and in_root(vertices,p),"upper witness outside simplex")
        witness_value=signed_upper(raw,chart,target,t,p)
        require(witness_value==rational(witness["upper"]) and witness_value<0,
                "invalid companion-upper witness")
        require(counts["U"]>0,"witness contradicts all-positive tree")
    status="FAIL" if witness_value is not None else ("UNRESOLVED" if counts["U"] else "PASS")
    require(record["status"]==status,"incorrect root status")
    return {"status":status,"P":counts["P"],"U":counts["U"],
            "minimum_control":None if minimum is None else str(minimum),
            "upper_witness":None if witness_value is None else str(witness_value)}


def check_directory(directory, raw, invariant_keys_, fourier_sha, blossom=None):
    manifest=read_json(directory/"manifest.json")
    chart=manifest["chart"]
    require(chart in CHARTS,"invalid chart")
    require(manifest["fourier_sha256"]==fourier_sha and
            manifest["conversion_sha256"]==MAP_SHA,"certificate input SHA mismatch")
    require(rational(manifest["epsilon"])==EPSILON,"wrong rounding allowance")
    require(type(manifest["complete"]) is bool,"invalid complete marker")
    require(manifest["max_nodes"]==64 and manifest["max_depth"]==10,
            "changed registered limits")
    budgets,targets=manifest["budgets"],manifest["targets"]
    require(type(budgets) is list and budgets and len(budgets)==len(set(budgets))
            and set(budgets)<=set(BUDGETS),"invalid budget selection")
    require(type(targets) is list and targets and len(targets)==len(set(targets))
            and all(set(targets)<=set(BUDGETS[b]) for b in budgets),
            "invalid target selection for budget")
    expected={f"root-{b}-{t}-{chart}-{i:02}.json" for b in budgets
              for t in targets for i in range(12)}
    require({p.name for p in directory.glob("root-*.json")} == expected,
            "missing or extraneous root file")
    require(manifest["invariant_sha256"] == digest(directory/"invariant.csv"),
            "invariant table SHA mismatch")
    compare_invariant(directory/"invariant.csv",raw,invariant_keys_)
    require(F(14,25)-F(".000424")-2*EPSILON>0, "C0s mean lower endpoint invalid")
    powers=cleared_power_polynomials(raw,chart)
    results={}
    chart_statuses={}
    layout=root_layouts()
    for budget in budgets:
        chart_statuses[budget]={}
        for target in targets:
            scale,poly=signed_lower(powers,target,BUDGETS[budget][target])
            tensor=integer_tensor(poly)
            roots=[]
            for i,vertices in enumerate(layout):
                name=f"root-{budget}-{target}-{chart}-{i:02}.json"
                roots.append(root_record(directory/name,raw,chart,budget,target,
                            i,vertices,(scale,tensor),64,10,blossom))
            states={r["status"] for r in roots}
            status="FAIL" if "FAIL" in states else ("PASS" if states=={"PASS"} else "UNRESOLVED")
            chart_statuses[budget][target]=status
            results[f"{budget}/{target}"]={"status":status,"roots":roots}
    require(chart_statuses==manifest["statuses"],"chart status map disagrees")
    return chart, results


def run(fourier,conversion,heldout,certificate_dirs,blossom=None):
    raw, invariant=load_fourier(fourier,conversion)
    check_heldout(raw,heldout)
    sha=digest(fourier)
    result={}
    for directory in certificate_dirs:
        chart, outcomes=check_directory(directory,raw,invariant,sha,blossom)
        previous=result.setdefault(chart,{})
        require(not set(previous).intersection(outcomes),"duplicate chart/budget/target")
        previous.update(outcomes)
    aggregate={}
    for b in BUDGETS:
        for t in BUDGETS[b]:
            key=f"{b}/{t}"
            states=[c.get(key,{}).get("status","UNRESOLVED") for c in result.values()]
            aggregate[key]="FAIL" if "FAIL" in states else (
                "PASS" if len(states)==8 and all(s=="PASS" for s in states) else "UNRESOLVED")
    return {"fourier_sha256":sha,"conversion_sha256":MAP_SHA,
            "heldout_moments_sha256":HELDOUT_SHA,
            "chart_results":result,"whole_domain_targets":aggregate,
            "allocation_status":{b:("FAIL" if any(aggregate[f"{b}/{t}"]=="FAIL" for t in BUDGETS[b])
                 else ("PASS" if all(aggregate[f"{b}/{t}"]=="PASS" for t in BUDGETS[b])
                 else "UNRESOLVED")) for b in BUDGETS}}


if __name__=="__main__":
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument("fourier",type=Path)
    parser.add_argument("conversion",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--heldout-moments",type=Path,required=True)
    parser.add_argument("certificate_dirs",type=Path,nargs="+")
    parser.add_argument("--blossom-library", type=Path)
    args=parser.parse_args()
    blossom = None
    if args.blossom_library:
        from f11_blossom import Blossom
        blossom = Blossom(args.blossom_library)
    result=run(args.fourier,args.conversion,args.heldout_moments,args.certificate_dirs,blossom)
    with args.output.open("x") as stream:
        json.dump(result,stream,indent=2,sort_keys=True)
        stream.write("\n")
