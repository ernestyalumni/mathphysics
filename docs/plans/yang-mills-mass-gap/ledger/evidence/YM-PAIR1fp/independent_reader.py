#!/usr/bin/env python3
"""Independent PAIR1fp reader. Derived from registration 61d4663e only."""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as R
import hashlib
import itertools
import json
import math
from pathlib import Path

BETA = R(11949, 5000)
EPSILON = R(1, 2**30)
COMPONENTS = ("L_C", "U_C", "L_S", "U_S", "V_a")
DERIVED = ("E_L", "E_U", "delta", "V_L", "V_U", "ratio_lower", "ratio_upper")
ROLES = (
    "S_eq0", "S_eq1", "S_reset00", "S_reset01", "S_reset10", "S_reset11",
    "C_eq0", "C_eq1", "C_reset0", "C_reset1",
)
COUNTERS = (
    "H_middle_attempts", "H_middle_max", "H_endpoint_attempts", "H_endpoint_max",
    "H_vmf_max", "H_ambiguous", "H_cap_fail",
)
RAW_HEADER = (
    "cell", "chain", "root", "checkpoint", "u", *ROLES, *COUNTERS,
    "outer_plaquette", "H_field_error_max", "H_logZ_width_max",
)
NORMALIZER_HEADER = ("case", "w_num", "w_den", "Z_lo", "Z_hi", "logZ_lo", "logZ_hi")
FIELD_HEADER = (
    "fixture", "B0", "B1", "B2", "B3", "field_error", "logp_lo", "logp_hi",
    "logZ_width", "valid", "bad_field_rejected", "ambiguity_rejected",
)
SYNTH_HEADER = (
    "fixture", "method", "trial", "y0", "y0sq", "dot3", "dot5", "enddot",
    "mid_attempts", "endpoint_attempts", "vmf_max", "field_error", "logZ_width",
    "ambiguous", "cap_fail",
)


def require(test, message):
    if not test:
        raise ValueError(message)


def integer(s):
    require(s.isascii() and s.isdecimal(), f"invalid nonnegative integer: {s!r}")
    return int(s)


def number(s):
    try:
        x = float(s)
    except ValueError as e:
        raise ValueError(f"invalid number {s!r}") from e
    require(math.isfinite(x), f"nonfinite number {s!r}")
    return x


def binary_rational(s):
    """Recover the binary64 value from its round-trip decimal serialization."""
    return R(*number(s).as_integer_ratio())


def bounded(x, lo, hi, name):
    require(lo <= x <= hi, f"{name} outside [{lo},{hi}]: {x}")


def contents(path, header, end=False):
    data = Path(path).read_bytes()
    lines = data.decode("ascii").splitlines()
    require(lines, f"empty CSV: {path}")
    reader = csv.reader(lines, strict=True)
    require(tuple(next(reader)) == tuple(header), f"bad header in {path}")
    result = []
    end_seen = False
    for row in reader:
        require(not end_seen, f"data following end marker in {path}")
        if row and row[0] == "# END":
            require(end and len(row) == 2 and integer(row[1]) == len(result),
                    f"bad end marker in {path}")
            end_seen = True
            continue
        require(len(row) == len(header), f"wrong row length {len(result)} in {path}")
        result.append(dict(zip(header, row)))
    require(end_seen == end, f"missing or unexpected successful end marker in {path}")
    return result, hashlib.sha256(data).hexdigest()


def products(row):
    u = row["u"]
    return (
        (row["C_eq0"] - row["C_eq1"]) ** 2 / 2,
        (u - row["C_reset0"]) * (u - row["C_reset1"]),
        (row["S_eq0"] - row["S_eq1"]) ** 2 / 2,
        (u - row["S_reset00"]) * (u - row["S_reset01"]),
        (row["S_reset00"] - row["S_reset10"]) *
        (row["S_reset01"] - row["S_reset11"]) / 2,
    )


# Finite probability controls: explicit probability tables and enumeration.


SIGN = (-1, 1)


def sign_law(mean):
    return [(x, (1 + x * mean) / 2) for x in SIGN if 1 + x * mean > 0]


def s_law(c, z):
    return sign_law(R(c + z, 2))


def c_law(c):
    return sign_law(R(c, 2))


def redraw_law(c, u):
    weights = []
    for z in SIGN:
        weight = sum(p for x, p in s_law(c, z) if x == u) / 2
        if weight:
            weights.append((z, weight))
    total = sum(p for _, p in weights)
    return [(z, p / total) for z, p in weights]


def transition(law, start, refresh):
    weights = {x: refresh * p for x, p in law}
    weights[start] = weights.get(start, R(0)) + 1 - refresh
    return [(x, p) for x, p in sorted(weights.items()) if p]


def enumerate_forks(refresh, same_slice=False):
    expected = [R(0) for _ in COMPONENTS]
    ideal = [R(0)] * 4  # A,B,D,wrong-observed-u B
    norm = R(0)
    for c, z0 in itertools.product(SIGN, repeat=2):
        for u, pu in s_law(c, z0):
            later = [(z0, R(1))] if same_slice else redraw_law(c, u)
            for z1, pz in later:
                outer_weight = pu * pz / 4
                laws = (
                    transition(s_law(c, z0), u, refresh),
                    transition(s_law(c, z0), u, refresh),
                    transition(s_law(c, z0), 1, refresh),
                    transition(s_law(c, z0), 1, refresh),
                    transition(s_law(c, z1), 1, refresh),
                    transition(s_law(c, z1), 1, refresh),
                    transition(c_law(c), u, refresh),
                    transition(c_law(c), u, refresh),
                    transition(c_law(c), 1, refresh),
                    transition(c_law(c), 1, refresh),
                )
                for branches in itertools.product(*laws):
                    weight = outer_weight
                    row = {"u": R(u)}
                    for role, (x, p) in zip(ROLES, branches):
                        row[role] = R(x)
                        weight *= p
                    norm += weight
                    for i, x in enumerate(products(row)):
                        expected[i] += weight * x
                    for i, x in enumerate((
                        row["S_reset00"] * row["S_reset01"],
                        row["S_reset00"] * row["S_reset10"],
                        row["C_reset0"] * row["C_reset1"],
                        row["u"] * row["S_reset10"],
                    )):
                        ideal[i] += weight * x
    require(norm == 1, "fixture normalization")
    return tuple(expected), tuple(ideal)


def controls():
    complete, ideal = enumerate_forks(R(1))
    lazy, _ = enumerate_forks(R(1, 2))
    same_slice, _ = enumerate_forks(R(1), same_slice=True)
    stopped, _ = enumerate_forks(R(0))
    require(ideal == (R(1, 2), R(1, 3), R(1, 4), R(1, 2)), "ideal products")
    a, b, d, wrong = ideal
    require((a - d, a - b) == (R(1, 4), R(1, 6)), "ideal energies")
    require(complete == (R(3, 4), R(3, 4), R(1, 2), R(1, 2), R(1, 6)),
            "complete refresh bracket")
    require(lazy == (R(9, 16), R(17, 16), R(3, 8), R(7, 8), R(1, 24)),
            "lazy refresh bracket")
    require(same_slice[-1] == 0, "same-slice mutation")
    require(stopped[0] == stopped[2] == 0, "no-refresh lower bracket")
    require(wrong == a, "observed-u mutation")
    # Independent arithmetic fixtures for the nonlinear and blocked reducer.
    require(lazy[1]-lazy[2] == R(11,16) and lazy[3]-lazy[2] == R(1,2),
            "lazy directed bracket")
    exact = point_bounds([float(x) for x in complete])
    for key, expected in (("E_L", .25), ("E_U", .25), ("delta", 0),
                          ("V_L", 1/6), ("V_U", 1/6),
                          ("ratio_lower", 2/3), ("ratio_upper", 2/3)):
        require(exact[key] is not None and abs(exact[key]-expected)<1e-14,
                "complete nonlinear bracket")
    undefined = point_bounds((.4,.6,.1,.2,-.01))
    require(undefined["E_L"] is not None and undefined["V_L"] is None,
            "negative exposure point control")
    positive_v = point_bounds((.1,.8,.1,.11,.25))
    require(positive_v["E_L"] == 0 and positive_v["ratio_lower"] is not None and
            positive_v["ratio_upper"] is None, "one-sided ratio control")
    blocks = [(float(k), 2.0*k) for k in range(16) for _ in range(4)]
    jc = covariance(jackknife_rows(blocks),15/16)
    require(abs(jc[0][0]-17/12)<1e-14 and abs(jc[0][1]-17/6)<1e-14,
            "whole-block variance and covariance")
    return {
        "status": "PASS",
        "ideal": dict(zip(("A", "B", "D", "E", "V"), map(str, (a, b, d, a-d, a-b)))),
        "observed_u_B": str(wrong), "same_slice_V": str(same_slice[-1]),
        "lazy": dict(zip(COMPONENTS, map(str, lazy))),
        "complete": dict(zip(COMPONENTS, map(str, complete))),
        "no_refresh": dict(zip(COMPONENTS, map(str, stopped))),
    }


# Independently construct geometry in site-coordinate order.


SHAPE = (8, 4, 4, 4)
SITES = tuple(itertools.product(*(range(n) for n in SHAPE)))


def sid(x):
    n = 0
    for coordinate, size in zip(x, SHAPE):
        n = n * size + coordinate
    return n


def link(x, mu):
    return 4 * sid(x) + mu


def step(x, mu, direction=1):
    y = list(x)
    y[mu] = (y[mu] + direction) % SHAPE[mu]
    return tuple(y)


def staple_paths(x, mu):
    out = []
    for nu in range(4):
        if nu == mu:
            continue
        fwd = (link(x, nu), link(step(x, nu), mu), link(step(x, mu), nu))
        back_site = step(x, nu, -1)
        back = (link(back_site, nu), link(back_site, mu), link(step(back_site, mu), nu))
        out.extend(fwd)
        out.extend(back)
    return tuple(out)


def free(mask, x, mu):
    t = x[0]
    if mask == "outer":
        return True
    if mask == "C":
        return mu == 0 or t != 0
    if mask == "S":
        return (mu == 0 and t in (0, 1, 2)) or (mu != 0 and t in (1, 2))
    raise ValueError(mask)


def geometry(geometry_path, columns_path):
    head = ("mask", "stage", "target", *(f"s{i}" for i in range(18)))
    rows, digest = contents(geometry_path, head)
    i = 0
    counts = {}
    for mask in ("outer", "S", "C"):
        start = i
        for stage in range(8):
            mu, parity = divmod(stage, 2)
            targets = {link(x, mu) for x in SITES if free(mask, x, mu) and sum(x)%2 == parity}
            for x in SITES:
                if link(x, mu) not in targets:
                    continue
                require(i < len(rows), "short geometry")
                row = rows[i]
                require((row["mask"], integer(row["stage"]), integer(row["target"])) ==
                        (mask, stage, link(x, mu)), f"bad geometry key {i}")
                partners = staple_paths(x, mu)
                require(tuple(integer(row[f"s{j}"]) for j in range(18)) == partners,
                        f"bad staple paths {mask} {stage} {x}")
                require(not targets.intersection(partners), "same-stage interaction")
                if mask == "S":
                    for p in partners:
                        site, direction = divmod(p, 4)
                        pt = SITES[site][0]
                        require(free("S", SITES[site], direction) or
                                (direction != 0 and pt in (0, 3)), "outside S dependency")
                i += 1
        counts[mask] = i-start
    require(i == len(rows) and counts == {"outer": 2048, "S": 576, "C": 1856},
            "geometry count mismatch")
    cols, columns_sha = contents(columns_path, ("column", "t3", "t4", "t5", "L3", "R3", "L4", "R4"))
    expected = []
    for xyz in itertools.product(range(4), repeat=3):
        if sum(xyz) % 2:
            continue
        x3, x4, x5 = [(t, *xyz) for t in (3, 4, 5)]
        expected.append((len(expected), link(x3, 1), link(x4, 1), link(x5, 1),
                         link(x3, 0), link(step(x3, 1), 0),
                         link(x4, 0), link(step(x4, 1), 0)))
    require(len(cols) == len(expected) == 32, "column count")
    for row, exp in zip(cols, expected):
        require(tuple(integer(row[k]) for k in
                      ("column", "t3", "t4", "t5", "L3", "R3", "L4", "R4")) == exp,
                f"column {exp[0]} mismatch")
    return {"status": "PASS", "geometry_sha256": digest, "columns_sha256": columns_sha,
            "counts": counts, "columns": len(cols)}


# Directed mathematical reference from exact rational positive series.


def series_interval(w, n=1, order=96):
    """Enclose sum_{k>=0} w^k/[k!(k+n)!] for rational w>=0."""
    require(w >= 0, "negative squared argument")
    term = R(1, math.factorial(n))
    lo = term
    for k in range(1, order+1):
        term *= w / (k*(k+n))
        lo += term
    tail_first = term*w/((order+1)*(order+1+n))
    ratio = w/((order+2)*(order+2+n))
    require(ratio < 1, "invalid series tail")
    return lo, lo + tail_first/(1-ratio)


def atanh_interval(z):
    """Enclose 2*atanh(z) at 0<=z<1, with outward fixed-point endpoints."""
    require(0 <= z < 1, "invalid atanh argument")
    denominator = 2**192
    q = z * denominator
    lo = R(q.numerator//q.denominator, denominator)
    hi = R(-((-q.numerator)//q.denominator), denominator)
    require(hi < 1, "atanh rounded endpoint")
    value = []
    for endpoint in (lo, hi):
        power = endpoint
        total = R(0)
        for k in range(65):
            total += 2*power/(2*k+1)
            power *= endpoint*endpoint
        value.append((total, 2*power/(131*(1-endpoint*endpoint))))
    return value[0][0], value[1][0]+value[1][1]


def log_rational(x):
    require(x > 0, "log of nonpositive rational")
    exponent = 0
    while x >= 2:
        x /= 2
        exponent += 1
    while x < 1:
        x *= 2
        exponent -= 1
    lo, hi = atanh_interval((x-1)/(x+1))
    a, b = atanh_interval(R(1, 3))
    if exponent >= 0:
        return lo+exponent*a, hi+exponent*b
    return lo+exponent*b, hi+exponent*a


def log_z(w):
    lo, hi = series_interval(w)
    return log_rational(lo)[0], log_rational(hi)[1]


def iadd(a, b):
    return a[0]+b[0], a[1]+b[1]


def isub(a, b):
    return a[0]-b[1], a[1]-b[0]


def imul_scalar(a, b):
    if b >= 0:
        return a[0]*b, a[1]*b
    return a[1]*b, a[0]*b


def encloses(lo, hi, actual, label):
    require(lo <= actual[0] <= actual[1] <= hi, f"failed to enclose {label}")


# Native negative-cross quaternion convention, independently expanded.


I = (R(1), R(0), R(0), R(0))
QI = (R(0), R(1), R(0), R(0))
QJ = (R(0), R(0), R(1), R(0))
QK = (R(0), R(0), R(0), R(1))
ZERO = (R(0),)*4
HALVES = (R(1, 2),)*4


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def vadd(a, b):
    return tuple(x+y for x, y in zip(a, b))


def scale(a, k):
    return tuple(k*x for x in a)


def conj(a):
    return (a[0], *(-x for x in a[1:]))


def mul(a, b):
    a0, x, y, z = a
    b0, u, v, w = b
    return (a0*b0-x*u-y*v-z*w,
            a0*u+b0*x-y*w+z*v,
            a0*v+b0*y-z*u+x*w,
            a0*w+b0*z-x*v+y*u)


def rotate(l, r, q):
    return mul(mul(l, q), conj(r))


def rotate_transpose(l, r, q):
    return mul(mul(conj(l), q), r)


def chord(norm):
    if norm == 0:
        return log_z(BETA**2/4), (R(0), R(0))
    plus = log_z((norm+BETA)**2/4)
    minus = log_z((norm-BETA)**2/4)
    return imul_scalar(iadd(plus, minus), R(1, 2)), imul_scalar(isub(plus, minus), R(1, 2))


def fixture_fields():
    return (
        ("zero", ZERO, (R(1,2), R(-1,4), R(1,8), R(0)), ZERO, QI,QJ,QK,I,I),
        ("small", (R(1,2**40),R(0),R(0),R(0)), (R(1,2),R(1,4),R(0),R(0)),
         (R(0),R(1,2**40),R(0),R(0)), QI,QJ,QK,QI,HALVES),
        ("cancel", (BETA,R(0),R(0),R(0)), ZERO, (R(0),-BETA,R(0),R(0)),
         I,I,I,I,scale(I,-1)),
        ("max", (5*BETA,R(0),R(0),R(0)), (R(0),R(0),4*BETA,R(0)),
         (R(0),-5*BETA,R(0),R(0)), QI,QJ,QK,QI,HALVES),
    )


def field_reference(fixture, represented):
    _, b3,b4,b5,l3,r3,l4,r4,y = fixture
    # These specific fixtures have at most one nonzero field coordinate.
    norm3, norm5 = sum(map(abs,b3)), sum(map(abs,b5))
    c3,s3 = chord(norm3)
    c5,s5 = chord(norm5)
    a3 = rotate_transpose(l3,r3,scale(b3,1/norm3)) if norm3 else ZERO
    a5 = rotate(l4,r4,scale(b5,1/norm5)) if norm5 else ZERO
    bounds = [iadd((x,x),iadd(imul_scalar(s3,z),imul_scalar(s5,w)))
              for x,z,w in zip(b4,a3,a5)]
    field_error_upper = sum(max(abs(x-a), abs(x-b)) for x,(a,b) in zip(represented,bounds))
    field_error_lower = sum(max(R(0), a-x, x-b) for x,(a,b) in zip(represented,bounds))
    f3 = vadd(b3,scale(rotate(l3,r3,y),BETA))
    f5 = vadd(b5,scale(rotate_transpose(l4,r4,y),BETA))
    q = dot(vadd(b4,scale(represented,-1)),y)-R(21,25)-EPSILON
    lp = isub(isub(iadd((q,q),iadd(log_z(dot(f3,f3)/4),log_z(dot(f5,f5)/4))),c3),c5)
    return bounds, field_error_lower, field_error_upper, lp


def arithmetic(normalizer_path, field_path):
    norm_rows, norm_sha = contents(normalizer_path, NORMALIZER_HEADER)
    cases = (("zero",R(0)),("small",R(1,10**12)),("beta2over4",BETA**2/4),
             ("beta2",BETA**2),("maxw",R(1296,25)))
    require(len(norm_rows) == len(cases), "normalizer row count")
    for row,(name,w) in zip(norm_rows,cases):
        require(row["case"] == name and R(integer(row["w_num"]),integer(row["w_den"])) == w,
                "normalizer fixture keys")
        encloses(binary_rational(row["Z_lo"]),binary_rational(row["Z_hi"]),series_interval(w),name)
        encloses(binary_rational(row["logZ_lo"]),binary_rational(row["logZ_hi"]),log_z(w),name+" log")
    field_rows, field_sha = contents(field_path, FIELD_HEADER)
    fixtures = fixture_fields()
    require(len(field_rows) == len(fixtures), "field count")
    for row,fixture in zip(field_rows,fixtures):
        require(row["fixture"] == fixture[0], "field fixture order")
        represented = tuple(binary_rational(row[f"B{i}"]) for i in range(4))
        _, _, error_upper, lp = field_reference(fixture,represented)
        paid = binary_rational(row["field_error"])
        bounded(paid,0,EPSILON,"field certificate")
        require(error_upper <= paid, f"field error underestimated {fixture[0]}")
        encloses(binary_rational(row["logp_lo"]),binary_rational(row["logp_hi"]),lp,fixture[0]+" logp")
        require(lp[0] >= -R(21,25)-2*EPSILON and lp[1] <= 0, "ideal acceptance envelope")
        require(number(row["logZ_width"]) >= 0, "log width")
        require(all(integer(row[k]) == 1 for k in
                    ("valid","bad_field_rejected","ambiguity_rejected")), "field failure flags")
        mutated = (represented[0]+R(1,10000),*represented[1:])
        _, lo, _, _ = field_reference(fixture,mutated)
        require(lo > EPSILON, "field mutation missed")
    return {"status":"PASS","normalizer_sha256":norm_sha,"field_sha256":field_sha,
            "normalizers":len(norm_rows),"fields":len(field_rows)}


# Synthetic and observed data reduction.


def average(items):
    require(len(items) > 0, "empty statistical group")
    return [math.fsum(row[i] for row in items)/len(items)
            for i in range(len(items[0]))]


def covariance(items, factor=None):
    center = average(items)
    if factor is None:
        require(len(items)>1, "covariance needs multiple rows")
        factor = 1/(len(items)-1)
    return [[factor*math.fsum((x[i]-center[i])*(x[j]-center[j]) for x in items)
             for j in range(len(center))] for i in range(len(center))]


def cross_covariance(left, right, factor=None):
    require(len(left)==len(right)>1, "paired alignment")
    a,b = average(left),average(right)
    if factor is None:
        factor = 1/(len(left)-1)
    return [[factor*math.fsum((x[i]-a[i])*(y[j]-b[j])
                              for x,y in zip(left,right))
             for j in range(len(b))] for i in range(len(a))]


def jk_se(values):
    if any(x is None for x in values):
        return None
    center = math.fsum(values)/len(values)
    return math.sqrt((len(values)-1)/len(values) *
                     math.fsum((x-center)**2 for x in values))


def point_bounds(mu):
    lc,uc,ls,us,va = mu
    el,eu = max(0.0,lc-us),min(1.0,uc-ls)
    delta = us-ls
    if eu < el:
        el=eu=None
    vl=vu=None
    if el is not None and delta>=0 and va>=0:
        vl = max(0.0,math.sqrt(va)-math.sqrt(delta))**2
        vu = min(eu,(math.sqrt(va)+math.sqrt(delta))**2)
        if vu<vl:
            vl=vu=None
    lower = vl/eu if vl is not None and eu>0 and (el>0 or vl>0) else None
    upper = min(1.0,vu/el) if vu is not None and el>0 else None
    return dict(zip(DERIVED,(el,eu,delta,vl,vu,lower,upper)))


def three_se(mu, ses):
    upper_ranges=(1,4,1,4,1)
    intervals=[]
    for x,se,upper in zip(mu,ses,upper_ranges):
        lo,hi=max(0.0,x-3*se),min(float(upper),x+3*se)
        intervals.append([lo,hi] if lo<=hi else None)
    lc,uc,ls,us,va=intervals
    el=eu=vl=vu=delta=None
    if None not in (lc,uc,ls,us):
        el,eu=max(0.0,lc[0]-us[1]),min(1.0,uc[1]-ls[0])
        if eu<el:
            el=eu=None
    if None not in (ls,us):
        delta=us[1]-ls[0]
        if delta<0:
            delta=None
    if el is not None and delta is not None and va is not None:
        vl=max(0.0,math.sqrt(va[0])-math.sqrt(delta))**2
        vu=min(eu,(math.sqrt(va[1])+math.sqrt(delta))**2)
        if vu<vl:
            vl=vu=None
    lower=vl/eu if vl is not None and eu>0 and (el>0 or vl>0) else None
    upper=min(1.0,vu/el) if vu is not None and el>0 else None
    return dict(zip(DERIVED,(el,eu,delta,vl,vu,lower,upper))),dict(zip(COMPONENTS,intervals))


def jackknife_rows(items):
    require(len(items)==64, "expected 64 outer roots")
    # Exactly four contiguous blocks per chain. Input order is chain, root.
    return [average(items[:i]+items[i+4:]) for i in range(0,64,4)]


def summarize(checkpoint,items):
    mu=average(items)
    deletes=jackknife_rows(items)
    cov=covariance(items)
    jk_cov=covariance(deletes,15/16)
    ses=[math.sqrt(jk_cov[i][i]) for i in range(5)]
    estimates=point_bounds(mu)
    delete_derived=[point_bounds(x) for x in deletes]
    derived_se={key:(jk_se([d[key] for d in delete_derived]) if estimates[key] is not None else None)
                for key in DERIVED}
    display,intervals=three_se(mu,ses)
    report={"checkpoint":checkpoint,"means":dict(zip(COMPONENTS,mu)),
            "covariance":cov,"se":dict(zip(COMPONENTS,ses)),
            "chain_means":[dict(zip(COMPONENTS,average(items[i:i+16]))) for i in range(0,64,16)],
            "plugin":estimates,"plugin_se":derived_se,"display_3se":display}
    diagnostics={"checkpoint":checkpoint,"jackknife_covariance":jk_cov,
                 "component_intervals":intervals,
                 "delete_blocks":[{"means":dict(zip(COMPONENTS,x)),"plugin":y}
                                  for x,y in zip(deletes,delete_derived)]}
    return report,diagnostics


def axial_mean_interval(beta):
    w=beta**2/4
    num=series_interval(w,n=2)
    den=series_interval(w,n=1)
    return beta/2*num[0]/den[1],beta/2*num[1]/den[0]


def synthetic(path):
    rows,digest=contents(path,SYNTH_HEADER,end=True)
    n=4096
    groups=(("zero","chord"),("tilted","chord"),("tilted","direct"))
    names=("y0","y0sq","dot3","dot5","enddot")
    means=[]
    observed=[]
    require(len(rows)==len(groups)*n,"synthetic count")
    for index,(fixture,method) in enumerate(groups):
        items=[]
        for trial,row in enumerate(rows[index*n:(index+1)*n]):
            require((row["fixture"],row["method"],integer(row["trial"])) ==
                    (fixture,method,trial),"synthetic key/order")
            vals=[number(row[k]) for k in names]
            for k,x in zip(names,vals):
                bounded(x,0 if k=="y0sq" else -1,1,k)
            require(abs(vals[1]-vals[0]**2)<=1e-10,"synthetic y0 square")
            middle,end=integer(row["mid_attempts"]),integer(row["endpoint_attempts"])
            bounded(middle,1,128 if method=="chord" else 2**20,"synthetic middle attempts")
            bounded(end,2 if method=="chord" else 0,16 if method=="chord" else 0,
                    "synthetic endpoint attempts")
            bounded(integer(row["vmf_max"]),1,4096,"synthetic vmf cap")
            bounded(binary_rational(row["field_error"]),0,EPSILON,"synthetic field error")
            require(number(row["logZ_width"])>=0,"synthetic log width")
            require(integer(row["ambiguous"])==integer(row["cap_fail"])==0,"synthetic failure")
            items.append(vals)
        center=average(items)
        cov=covariance(items)
        means.append(center)
        observed.append({"fixture":fixture,"method":method,"means":center,
                         "se":[math.sqrt(cov[j][j]/n) for j in range(5)]})
    low,high=axial_mean_interval(BETA)
    references=[(R(0),R(0)),(R(1,4),R(1,4)),(low,high),(low,high),(low**2,high**2)]
    targets=[float((a+b)/2) for a,b in references]
    widths=(2,1,2,2,2)
    zero_radius=[w*math.sqrt(math.log(10000)/(2*n)) for w in widths]
    tilted_radius=[w*math.sqrt(math.log(10000)/n) for w in widths]
    tilted_delta=[a-b for a,b in zip(means[1],means[2])]
    zero_pass=all(max(abs(x-float(a)),abs(x-float(b)))<=r
                  for x,(a,b),r in zip(means[0],references,zero_radius))
    tilted_pass=all(abs(x)<=r for x,r in zip(tilted_delta,tilted_radius))
    return {"raw_sha256":digest,"rows":len(rows),"groups":observed,
            "zero_target":targets,"zero_radius":zero_radius,"zero_pass":zero_pass,
            "tilted_delta":tilted_delta,"tilted_radius":tilted_radius,
            "tilted_pass":tilted_pass,"passed":zero_pass and tilted_pass}


def read_raw(cell,path):
    raw,digest=contents(path,RAW_HEADER,end=True)
    checkpoints,nroots={
        "haar":((1,),16),"timing":((16,64),1),"benchmark":((16,64),16),
    }[cell]
    required=list(itertools.product(checkpoints,range(4),range(nroots)))
    require(len(raw)==len(required),"raw row count")
    shared={}
    by_checkpoint={k:[] for k in checkpoints}
    unchanged=("u",*COUNTERS,"outer_plaquette","H_field_error_max","H_logZ_width_max")
    for row,(checkpoint,chain,root) in zip(raw,required):
        require((row["cell"],integer(row["checkpoint"]),integer(row["chain"]),integer(row["root"])) ==
                (cell,checkpoint,chain,root),"raw row key/order")
        vals={k:number(row[k]) for k in ("u",*ROLES)}
        for k,x in vals.items():
            bounded(x,-1,1,k)
        mt,mm,et,em,vm,amb,cap=(integer(row[k]) for k in COUNTERS)
        bounded(mt,32,4096,"H middle total")
        bounded(mm,1,128,"H middle max")
        require(mm+31<=mt<=32*mm,"inconsistent middle totals")
        bounded(et,64,512,"H endpoint total")
        bounded(em,1,8,"H endpoint max")
        require(em+63<=et<=64*em,"inconsistent endpoint totals")
        bounded(vm,1,4096,"H vmf max")
        require(amb==cap==0,"H failure")
        bounded(number(row["outer_plaquette"]),-1,1,"outer plaquette")
        bounded(binary_rational(row["H_field_error_max"]),0,EPSILON,"H field error")
        require(number(row["H_logZ_width_max"])>=0,"H logZ width")
        if cell=="haar":
            require((mt,mm,et,em)==(32,1,64,1),"Haar H attempts")
        key=(chain,root)
        frozen=tuple(row[k] for k in unchanged)
        if key in shared:
            require(frozen==shared[key],"unpaired root metadata/checkpoint")
        else:
            shared[key]=frozen
        by_checkpoint[checkpoint].append(products(vals))
    return by_checkpoint,digest,len(raw)


def physical(cell,path,timing_seconds=None):
    rows,digest,total=read_raw(cell,path)
    result={"cell":cell,"raw_sha256":digest,"rows":total}
    if cell=="timing":
        require(timing_seconds is not None,"require explicit source-sealed timing seconds")
        outer,h,inner=timing_seconds
        require(all(math.isfinite(x) and x>=0 for x in timing_seconds),"timing receipt values")
        projection=3*outer+16*(h+inner)+30
        result["timing"]={"outer_seconds":outer,"H_seconds":h,"inner_seconds":inner,
                          "estimate_seconds":projection,"passed":projection<=600}
        result["decision"]="TIMING_PASS" if projection<=600 else "TIMING_FAIL"
        return result,{}
    pairs=[summarize(k,v) for k,v in rows.items()]
    reports=[x[0] for x in pairs]
    diagnostics={"checkpoints":[x[1] for x in pairs]}
    result["checkpoints"]=reports
    if cell=="haar":
        means=reports[0]["means"]
        targets=(.25,.25,.25,.25,0)
        widths=(2,8,2,8,4)
        tests={}
        for k,t,width in zip(COMPONENTS,targets,widths):
            dev=abs(means[k]-t)
            radius=width*math.sqrt(math.log(10000)/128)
            tests[k]={"deviation":dev,"radius":radius,"pass":dev<=radius}
        diagnostics["haar_tests"]=tests
        result["decision"]=reports[0]["decision"]="HAAR_PASS" if all(t["pass"] for t in tests.values()) else "HAAR_FAIL"
    else:
        early,late=rows[16],rows[64]
        diffs=[tuple(b-a for a,b in zip(x,y)) for x,y in zip(early,late)]
        early_jk,late_jk=jackknife_rows(early),jackknife_rows(late)
        diff_jk=jackknife_rows(diffs)
        jk_cov=covariance(diff_jk,15/16)
        diagnostics["paired"]={"mean_difference":dict(zip(COMPONENTS,average(diffs))),
                               "covariance":covariance(diffs),
                               "cross_covariance":cross_covariance(early,late),
                               "jackknife_covariance":jk_cov,
                               "jackknife_cross_covariance":cross_covariance(early_jk,late_jk,15/16),
                               "se":dict(zip(COMPONENTS,[math.sqrt(jk_cov[i][i]) for i in range(5)]))}
        reports[0]["decision"]="UNRESOLVED"
        display=reports[1]["display_3se"]
        is_promising=display["E_L"] is not None and display["V_L"] is not None and (
            display["E_L"]>0 and display["V_L"]>0)
        result["decision"]=reports[1]["decision"]="PROMISING_AUXILIARY" if is_promising else "UNRESOLVED"
    return result,diagnostics


def write_report(obj,path):
    data=json.dumps(obj,indent=2,sort_keys=True,allow_nan=False)+"\n"
    if path:
        with path.open("x",encoding="utf-8") as stream:
            stream.write(data)
    else:
        print(data,end="")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="command",required=True)
    sub.add_parser("controls")
    command=sub.add_parser("geometry")
    command.add_argument("geometry")
    command.add_argument("columns")
    command=sub.add_parser("arithmetic")
    command.add_argument("normalizer")
    command.add_argument("field")
    command=sub.add_parser("synthetic")
    command.add_argument("raw")
    for cell in ("haar","timing","benchmark"):
        command=sub.add_parser(cell)
        command.add_argument("raw")
        command.add_argument("--diagnostic-output",type=Path)
        if cell=="timing":
            command.add_argument("--timing-seconds",nargs=3,type=float,required=True,metavar=("OUTER","H","INNER"))
    for command in sub.choices.values():
        command.add_argument("--output",type=Path)
    args=parser.parse_args()
    if args.command=="controls":
        result=controls()
    elif args.command=="geometry":
        result=geometry(args.geometry,args.columns)
    elif args.command=="arithmetic":
        result=arithmetic(args.normalizer,args.field)
    elif args.command=="synthetic":
        result=synthetic(args.raw)
    else:
        result,diagnostics=physical(args.command,args.raw,getattr(args,"timing_seconds",None))
        if args.diagnostic_output:
            write_report(diagnostics,args.diagnostic_output)
    write_report(result,args.output)
    if result.get("status",result.get("decision")) in ("FAIL","HAAR_FAIL","TIMING_FAIL") or result.get("passed") is False:
        return 1
    return 0


if __name__=="__main__":
    raise SystemExit(main())
