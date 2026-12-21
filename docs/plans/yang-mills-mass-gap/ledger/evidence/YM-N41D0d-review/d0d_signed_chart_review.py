"""Independent exact Bernstein certificate generator and replay for one D0d chart target."""
import argparse
import csv
import hashlib
import json
from fractions import Fraction as Q
from itertools import product
from math import comb, lcm, prod
from pathlib import Path

AXES = ("s", "u", "v", "w", "z", "h")
LOW = (0, -1, 0, -1, -1, -1)
ZERO = (0,) * 6
SIZE = 5**6
LIMIT = 2047
DEPTH = 18
GROUPS = ((0,), (1, 2), (3, 4, 5))
RAW = ("M", "Z", "U", "V", "U0", "V0")
TARGETS = ("closed", "open", "u", "w0", "w")
ALLOC = {
    "D0d": tuple(map(Q, (".03", ".04", ".06", ".025", ".10"))),
    "N38k": tuple(map(Q, (".045", ".09", ".05", ".07", ".22"))),
}
DELTA = Q(2, 10**20)
EPS = 6 * 8 * DELTA * 5**5 + 5**6 * ((1 + 285 * DELTA)**11 - 1)
ONE = {ZERO: 1}


def degrees(ex):
    a, b, c, p, q, r, o = ex
    return (a+p+q+o, b+p+r+o, c+q+r+o)


def read_input(path, digest):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("coefficient digest mismatch")
    rows = csv.reader(data.decode("ascii").splitlines())
    if next(rows) != "column,a1,a2,a3,p,q,r,omega,moment,numerator,denominator".split(","):
        raise ValueError("coefficient header")
    basis = [ex for ex in product(range(3), repeat=7) if ex[-1] < 2 and max(degrees(ex)) <= 2]
    table = {k: {} for k in RAW}
    for col, ex in enumerate(basis):
        for name in RAW:
            *key, num, den = next(rows)
            if key != [str(col), *map(str, ex), name] or int(den) <= 0:
                raise ValueError("coefficient key or denominator")
            val = Q(int(num), int(den))
            if val:
                if name == "M" and max(degrees(ex)) > 1:
                    raise ValueError("mean degree")
                table[name][ex] = val
    if len(basis) != 99 or next(rows, None) is not None:
        raise ValueError("coefficient row count")
    return table


def accumulate(dest, factor, poly):
    for k, v in poly.items():
        dest[k] = dest.get(k, 0) + factor*v
        if not dest[k]:
            del dest[k]
    return dest


def multiply(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            k = tuple(u+v for u, v in zip(i, j))
            out[k] = out.get(k, 0) + x*y
    return {k: v for k, v in out.items() if v}


def term(*axes, factor=1):
    return {tuple(axes.count(i) for i in range(6)): factor}


def chart_polys(signs):
    # Scalar, dot and triple-product numerators over the indicated D factors.
    numer = []
    dens = []
    for group, sig in zip(GROUPS, signs):
        norm = {k: 1 for i in group for k in term(i, i)}
        dens.append(accumulate(dict(ONE), 1, norm))
        numer.append(accumulate({ZERO: sig}, -sig, norm))
    numer.extend((term(0, 1, factor=4), term(0, 3, factor=4),
                  accumulate(term(1, 3, factor=4), 1, term(2, 4, factor=4)),
                  term(0, 2, 5, factor=8)))
    return numer, dens


def lifted_raw(table, signs):
    numer, dens = chart_polys(signs)
    denominator = ONE
    for d in dens:
        denominator = multiply(denominator, d)
    # Cache only the at-most-quadratic powers of individual factors.
    powers = [[ONE, f, multiply(f, f)] for f in numer + dens]
    lifted = {}
    for name, coeff in table.items():
        ceiling = 1 if name == "M" else 2
        out = {}
        for ex, c in coeff.items():
            powers_needed = (*ex, *(ceiling-x for x in degrees(ex)))
            mon = ONE
            for factor, power in zip(powers, powers_needed):
                if power:
                    mon = multiply(mon, factor[power])
            accumulate(out, c, mon)
        lifted[name] = out
    return lifted, denominator


def lower_polynomial(table, signs, target, allowance):
    raw, den = lifted_raw(table, signs)
    den2 = multiply(den, den)
    idx = TARGETS.index(target)
    m = accumulate(dict(raw["M"]), EPS if idx >= 3 else -EPS, den)
    sq = multiply(m, m)
    out = {}
    if idx < 3:
        accumulate(out, 1 + allowance, sq)
        accumulate(out, -1, raw[("U0", "U", "Z")[idx]])
        accumulate(out, -EPS, den2)
    else:
        accumulate(out, allowance - 1, sq)
        accumulate(out, 1, raw["U0" if idx == 3 else "U"])
        accumulate(out, 1, raw["Z"])
        accumulate(out, -1, raw["V0" if idx == 3 else "V"])
        accumulate(out, -3*EPS, den2)
    if any(any(sum(k[i] for i in group) > 4 for group in GROUPS) for k in out):
        raise ValueError("cleared polynomial exceeds registered group degrees")
    return out


def fibers(axis):
    stride = 5**(5-axis)
    for block in range(0, SIZE, 5*stride):
        for j in range(stride):
            yield range(block+j, block+j+5*stride, stride)


def bernstein(power):
    # One common positive scale covers every coefficient; tensor degree is always four.
    scale = lcm(*(Q(c).denominator for c in power.values()))
    arr = [0]*SIZE
    for k, c in power.items():
        ix = sum(v*5**(5-i) for i, v in enumerate(k))
        arr[ix] = int(c*scale)
    for axis, low in enumerate(LOW):
        width = 1-low
        weights = [[sum(comb(k,j)*low**(k-j)*width**j*comb(i,j)*(12//comb(4,j))
                        for j in range(min(i,k)+1)) for k in range(5)] for i in range(5)]
        for line in fibers(axis):
            old = [arr[pos] for pos in line]
            for pos, row in zip(line, weights):
                arr[pos] = sum(x*y for x,y in zip(old,row))
        scale *= 12
    return arr, scale


def bisect(arr, axis):
    # de Casteljau midpoint sums; multiplying all controls by 16 clears all halves.
    left, right = [0]*SIZE, [0]*SIZE
    for line in fibers(axis):
        level = [arr[pos] for pos in line]
        for k in range(5):
            left[line[k]] = level[0] << (4-k)
            right[line[4-k]] = level[-1] << (4-k)
            level = [x+y for x,y in zip(level, level[1:])]
    return left, right


def upper_at(table, signs, t, target, allowance):
    if len(t) != 6 or any(x < low or x > 1 for x,low in zip(t, LOW)):
        raise ValueError("point outside root")
    s,u,v,w,z,h = map(Q, t)
    norms = (s*s, u*u+v*v, w*w+z*z+h*h)
    d1,d2,d3 = (1+x for x in norms)
    inv = [sig*(1-n)/(1+n) for sig,n in zip(signs,norms)]
    inv.extend((4*s*u/(d1*d2), 4*s*w/(d1*d3), 4*(u*w+v*z)/(d2*d3), 8*s*v*h/(d1*d2*d3)))
    val = {k: sum(c*prod(x**a for x,a in zip(inv,ex)) for ex,c in terms.items()) for k,terms in table.items()}
    idx = TARGETS.index(target)
    if idx < 3:
        return (1+allowance)*(val["M"]+EPS)**2-val[("U0","U","Z")[idx]]+EPS
    return (val["U0" if idx == 3 else "U"]+val["Z"]-val["V0" if idx == 3 else "V"]
            +3*EPS-(1-allowance)*(val["M"]-EPS)**2)


def cover(root, denominator, requested):
    # Preorder tape: a leaf is P (proved) or ? (open); a split is the digit 0..5.
    # A search with two reserved child budgets never emits a truncated cover.
    tape, margins = [], []
    def visit(arr, scale, depths, depth, budget):
        lower = min(arr)
        if requested is None:
            if lower >= 0:
                tag = "P"
            elif depth == DEPTH or budget < 3:
                tag = "?"
            else:
                tag = str(depths.index(min(depths)))
        else:
            if len(tape) >= len(requested):
                raise ValueError("missing child in replay")
            tag = requested[len(tape)]
        tape.append(tag)
        if tag == "P":
            if lower < 0:
                raise ValueError("uncertified replay leaf")
            margins.append(Q(lower, scale))
        elif tag != "?":
            if tag not in "012345" or depth == DEPTH or budget < 3:
                raise ValueError("invalid or over-budget split")
            axis = int(tag)
            children = bisect(arr, axis)
            child_depths = list(depths)
            child_depths[axis] += 1
            start = len(tape)
            first_budget = (budget-1)//2 if requested is None else budget-2
            visit(children[0], 16*scale, child_depths, depth+1, first_budget)
            visit(children[1], 16*scale, child_depths, depth+1, budget-1-(len(tape)-start))
    visit(root, denominator, [0]*6, 0, LIMIT)
    result = "".join(tape)
    if requested is not None and result != requested:
        raise ValueError("trailing replay tokens")
    return result, min(margins, default=None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coefficients", type=Path)
    parser.add_argument("sha256")
    parser.add_argument("allocation", choices=ALLOC)
    parser.add_argument("signs", choices=["".join(x) for x in product("+-", repeat=3)])
    parser.add_argument("target", choices=TARGETS)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--generate", action="store_true")
    mode.add_argument("--replay", type=Path, help="receipt for this root")
    mode.add_argument("--point", metavar="s,u,v,w,z,h", help="comma-separated exact rationals")
    args = parser.parse_args()
    signs = tuple(1 if s == "+" else -1 for s in args.signs)
    allowance = ALLOC[args.allocation][TARGETS.index(args.target)]
    table = read_input(args.coefficients, args.sha256)
    meta = dict(schema=1, sha256=args.sha256, allocation=args.allocation, signs=args.signs, target=args.target)
    if args.point is not None:
        point = list(map(Q, args.point.split(",")))
        value = upper_at(table, signs, point, args.target, allowance)
        print(json.dumps(dict(meta, point=list(map(str,point)), upper=str(value),
                              status="VIOLATION" if value < 0 else "UNRESOLVED")))
        return
    tape = None
    if args.replay:
        receipt = json.loads(args.replay.read_text())
        if any(receipt.get(k) != v for k,v in meta.items()):
            raise ValueError("mismatched receipt identity")
        tape = receipt["tape"]
        if not isinstance(tape, str) or not 1 <= len(tape) <= LIMIT:
            raise ValueError("invalid tape length")
    root, scale = bernstein(lower_polynomial(table, signs, args.target, allowance))
    tape, lower = cover(root, scale, tape)
    print(json.dumps(dict(meta, tape=tape, least_cleared_margin=str(lower) if lower is not None else None,
                          status="UNRESOLVED" if "?" in tape else "CERTIFIED_ROOT")))


if __name__ == "__main__":
    main()
