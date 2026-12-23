#!/usr/bin/env python3
"""Independent exact finite exterior PSD controls and certificate replay."""
import argparse
import hashlib
import itertools
import json
from fractions import Fraction as Q
from pathlib import Path

LIMIT_BITS = 32768
INPUT_BITS = 128
ZERO, ONE = Q(0), Q(1)


class Invalid(ValueError):
    pass


class Limit(ValueError):
    pass


def demand(ok, message):
    if not ok:
        raise Invalid(message)


def check_limit(ok, message):
    if not ok:
        raise Limit(message)


def bounded(q):
    check_limit(q.numerator.bit_length() <= LIMIT_BITS and
                q.denominator.bit_length() <= LIMIT_BITS, "intermediate bit limit")
    return q


def rational(s, input_value=True):
    demand(type(s) is str, "rational string required")
    try:
        q = Q(s)
    except (ValueError, ZeroDivisionError) as exc:
        raise Invalid("bad rational") from exc
    demand(str(q) == s, "noncanonical rational")
    bits = INPUT_BITS if input_value else LIMIT_BITS
    check_limit(q.numerator.bit_length() <= bits and
                q.denominator.bit_length() <= bits, "rational bit limit")
    return q


def strict_json(path, limit=1 << 22):
    data = Path(path).read_bytes()
    check_limit(len(data) <= limit, "file size")
    def object_hook(items):
        out = {}
        for k, v in items:
            demand(k not in out, "duplicate JSON key")
            out[k] = v
        return out
    def bad_constant(_):
        raise Invalid("nonfinite JSON")
    return data, json.loads(data, object_pairs_hook=object_hook, parse_constant=bad_constant)


def shape_matrix(rows, name, parse=True):
    demand(type(rows) is list and len(rows) > 0 and all(type(a) is list for a in rows),
           f"{name}: matrix")
    width = len(rows[0])
    demand(all(len(a) == width for a in rows), f"{name}: ragged rows")
    return [[rational(x) for x in a] if parse else a for a in rows]


def normalize(case):
    common = {"id", "kind", "q"}
    keys = set(case)
    has_features = "features" in keys
    if has_features:
        keys -= {"features"}
    direct = keys == common | {"p", "nu"}
    raw = keys == common | {"density", "source_weights", "shell_weights", "exterior_factors"}
    demand(direct or raw, "table field set")
    q = rational(case["q"])
    demand(q >= 0, "negative odds")
    if direct:
        p, nu = shape_matrix(case["p"], "p"), shape_matrix(case["nu"], "nu")
    else:
        L = shape_matrix(case["density"], "density")
        h, k = ([rational(x) for x in case[name]] for name in ("source_weights", "shell_weights"))
        G = shape_matrix(case["exterior_factors"], "exterior factors")
        demand(len(h) == len(L[0]) and len(k) == len(L) and len(G[0]) == len(L), "raw shapes")
        demand(all(x > 0 for x in h + k) and sum(h) == 1 and sum(k) == 1, "raw reference weights")
        demand(all(x > 0 for row in L for x in row), "raw density")
        demand(all(x >= 0 for row in G for x in row), "raw exterior factor")
        Z = [bounded(sum(x * y for x, y in zip(h, row))) for row in L]
        p = [[bounded(x * y / z) for x, y in zip(h, row)] for row, z in zip(L, Z)]
        nu = []
        for row in G:
            masses = [bounded(x * y * z) for x, y, z in zip(k, row, Z)]
            total = sum(masses)
            demand(total > 0, "zero exterior partition")
            nu.append([bounded(x / total) for x in masses])
    ns, ny, ne = len(p[0]), len(p), len(nu)
    demand(ns >= 1 and len(nu[0]) == ny, "table dimensions")
    check_limit(ns <= 16 and ny <= 32 and ne <= 16, "table size cap")
    demand(all(x > 0 for row in p for x in row) and all(sum(row) == 1 for row in p),
           "conditional row masses")
    demand(all(x >= 0 for row in nu for x in row) and all(sum(row) == 1 for row in nu),
           "exterior row masses")
    if has_features:
        F = shape_matrix(case["features"], "features")
        demand(len(F) == ns, "feature rows")
        scope = "declared-features"
    else:
        F = [[Q(i == j) for j in range(ns - 1)] for i in range(ns)]
        scope = "full-source-quotient"
    check_limit(len(F[0]) <= 12, "quotient dimension cap")
    return {"p": p, "nu": nu, "features": F, "q": q, "scope": scope}


def zero_matrix(n):
    return [[ZERO] * n for _ in range(n)]


def difference(a, b):
    return [bounded(x - y) for x, y in zip(a, b)]


def dot(a, b):
    return bounded(sum((x * y for x, y in zip(a, b)), ZERO))


def matvec(A, f):
    return [dot(row, f) for row in A]


def quadratic(A, f):
    return dot(f, matvec(A, f))


def mean(weights, vectors):
    return [dot(weights, col) for col in zip(*vectors)]


def covariance_pairwise(weights, vectors):
    n = len(vectors[0])
    M = zero_matrix(n)
    # Independent two-draw differences, summed over unordered symbol pairs.
    for i, j in itertools.combinations(range(len(weights)), 2):
        d = difference(vectors[i], vectors[j])
        coefficient = bounded(weights[i] * weights[j])
        for x in range(n):
            for y in range(n):
                M[x][y] = bounded(M[x][y] + coefficient * d[x] * d[y])
    return M


def moments(data):
    p, nu, F, q = (data[k] for k in ("p", "nu", "features", "q"))
    n = len(F[0])
    conditional_m = [mean(row, F) for row in p]
    conditional_S = [covariance_pairwise(row, F) for row in p]
    out = []
    for row in nu:
        m = mean(row, conditional_m)
        W = [[dot(row, [S[i][j] for S in conditional_S]) for j in range(n)] for i in range(n)]
        B = covariance_pairwise(row, conditional_m)
        A = [[bounded(q * W[i][j] - B[i][j]) for j in range(n)] for i in range(n)]
        out.append({"m": m, "W": W, "B": B, "A": A})
    return out


def times(A, B):
    return [[dot(row, col) for col in zip(*B)] for row in A]


def endpoint_psd(A):
    # Independent of Schur pivots: Newton identities for det(t I + A).
    # For real symmetric A, its coefficients are all nonnegative iff A has
    # no negative eigenvalue (which would otherwise give a positive root).
    n = len(A)
    power = A
    traces = []
    for k in range(1, n + 1):
        traces.append(bounded(sum((power[j][j] for j in range(n)), ZERO)))
        if k != n:
            power = times(power, A)
    elementary = [ONE]
    for k in range(1, n + 1):
        elementary.append(bounded(sum(
            ((-1) ** (j - 1) * elementary[k - j] * traces[j - 1] for j in range(1, k + 1)),
            ZERO) / k))
    return all(x >= 0 for x in elementary), elementary


def endpoint_witness(A):
    n = len(A)
    for i in range(n):
        if A[i][i] < 0:
            return [Q(j == i) for j in range(n)]
    positive = [i for i in range(n) if A[i][i] > 0]
    if not positive:
        for i, j in itertools.combinations(range(n), 2):
            if A[i][j]:
                w = [ZERO] * n
                w[i], w[j] = ONE, -ONE if A[i][j] > 0 else ONE
                return w
        return None
    k = positive[-1]
    other = [i for i in range(n) if i != k]
    reduced = [[bounded(A[i][j] - A[i][k] * A[k][j] / A[k][k]) for j in other] for i in other]
    v = endpoint_witness(reduced)
    if v is None:
        return None
    w = [ZERO] * n
    for i, x in zip(other, v):
        w[i] = x
    w[k] = bounded(-dot(A[k], w) / A[k][k])
    return w


# Ascending rational polynomials, with one canonical representation of zero.
def trim(a):
    a = [bounded(x) for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return tuple(a or [ZERO])


def padd(a, b):
    out = [ZERO] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    return trim(out)


def pscale(a, x):
    return trim([bounded(x * y) for y in a])


def pmul(a, b):
    out = [ZERO] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] = bounded(out[i+j] + x*y)
    return trim(out)


def peval(a, x):
    v = ZERO
    for c in reversed(a):
        v = bounded(v*x + c)
    return v


def derivative(a):
    return trim([i*x for i, x in enumerate(a)][1:])


def pdiv(a, b):
    demand(b != (ZERO,), "polynomial division by zero")
    v = list(a)
    out = [ZERO] * max(1, len(a)-len(b)+1)
    while len(v) >= len(b) and any(v):
        i = len(v)-len(b)
        c = bounded(v[-1]/b[-1])
        out[i] = c
        for j, x in enumerate(b):
            v[i+j] = bounded(v[i+j]-c*x)
        while len(v) > 1 and v[-1] == 0:
            v.pop()
    return trim(out), trim(v)


def exact_div(a, b):
    q, rem = pdiv(a, b)
    demand(rem == (ZERO,), "nonexact polynomial division")
    return q


def monic(a):
    return pscale(a, ONE/a[-1]) if a != (ZERO,) else a


def gcd(a, b):
    while b != (ZERO,):
        _, rem = pdiv(a, b)
        a, b = b, rem
    return monic(a)


def squarefree_layers(P):
    # Successive derivative-gcd layers reduce the multiplicity of each root
    # by one. Consecutive square-free quotients have exactly nested supports.
    g = monic(P)
    layers = []
    while len(g) > 1:
        next_g = gcd(g, derivative(g))
        layers.append(exact_div(g, next_g))
        g = next_g
    layers.append((ONE,))
    factors = []
    for k in range(len(layers)-1):
        f = exact_div(layers[k], layers[k+1])
        if len(f) > 1:
            factors.append((k+1, f))
    return factors


def sturm(f):
    seq = [f, derivative(f)]
    demand(len(f) > 1 and seq[1] != (ZERO,), "Sturm factor degree")
    while True:
        _, rem = pdiv(seq[-2], seq[-1])
        if rem == (ZERO,):
            break
        seq.append(pscale(rem, -ONE))
    return seq


def sign(x):
    return (x > 0) - (x < 0)


def variations(seq, x):
    signs = [sign(peval(p, x)) for p in seq]
    nonzero = [s for s in signs if s]
    return sum(a != b for a, b in zip(nonzero, nonzero[1:]))


def negative_point(D, P, odd_polynomial, sign_zero):
    if sign_zero < 0:
        u = Q(1, 2)
        for _ in range(256):
            if peval(D, u) < 0:
                return u
            u /= 2
        raise Limit("negative interval search")
    seq = sturm(odd_polynomial)
    V0 = variations(seq, ZERO)
    lo, hi = ZERO, ONE
    for step in range(256):
        u = (lo+hi)/2
        if peval(D, u) < 0:
            return u
        count = V0-variations(seq, u)
        # If the first odd root is a dyadic midpoint, sample strictly to
        # its right, shrinking until the first negative interval is hit.
        if count == 1 and peval(odd_polynomial, u) == 0:
            v = (u+ONE)/2
            for _ in range(256-step-1):
                if peval(D, v) < 0:
                    return v
                v = (u+v)/2
            raise Limit("negative interval search")
        if count == 0:
            lo = u
        else:
            hi = u
    raise Limit("negative interval search")


def analyze_sign(D):
    if D == (ZERO,):
        return {"method": "identically-zero", "status": "PASS"}, None
    P = D
    left = right = 0
    while P[0] == 0:
        P = P[1:]
        left += 1
    while peval(P, ONE) == 0:
        P = exact_div(P, (ONE, -ONE))
        right += 1
    sign_zero = sign(P[0])
    factors, odd = [], (ONE,)
    roots = 0
    for multiplicity, f in squarefree_layers(P):
        seq = sturm(f)
        v0, v1 = variations(seq, ZERO), variations(seq, ONE)
        demand(v0 >= v1, "invalid Sturm count")
        factors.append({
            "multiplicity": multiplicity, "factor": f,
            "variations_zero": v0, "variations_one": v1,
        })
        if multiplicity % 2:
            roots += v0-v1
            odd = pmul(odd, f)
    status = "PASS" if sign_zero == 1 and roots == 0 else "FAIL"
    certificate = {
        "method": "sturm", "status": status, "left_power": left,
        "right_power": right, "P": P, "sign_at_zero": sign_zero,
        "factors": factors, "odd_root_count": roots,
    }
    point = negative_point(D, P, odd, sign_zero) if status == "FAIL" else None
    return certificate, point


def rref(A):
    R = [row[:] for row in A]
    n = len(A[0]) if A else 0
    row = 0
    pivots = []
    for j in range(n):
        if row == len(R):
            break
        candidates = [i for i in range(row, len(R)) if R[i][j]]
        if not candidates:
            continue
        k = candidates[-1]
        R[row], R[k] = R[k], R[row]
        p = R[row][j]
        R[row] = [bounded(x/p) for x in R[row]]
        for i in range(len(R)):
            if i != row:
                a = R[i][j]
                R[i] = [bounded(x-a*y) for x,y in zip(R[i], R[row])]
        pivots.append(j)
        row += 1
    return R, pivots


def common_kernel(A, B):
    # For PSD endpoints, ker(A+B) equals their common kernel. By symmetry
    # its row space equals that of the vertically stacked endpoint matrices.
    n = len(A)
    R, pivots = rref([[bounded(A[i][j]+B[i][j]) for j in range(n)] for i in range(n)])
    basis = []
    for j in range(n):
        if j in pivots:
            continue
        v = [ZERO]*n
        v[j] = ONE
        for i, k in enumerate(pivots):
            v[k] = -R[i][j]
        demand(matvec(A,v) == [ZERO]*n and matvec(B,v) == [ZERO]*n, "kernel vector")
        basis.append(v)
    return basis, pivots


def determinant_polynomial(matrix):
    # Symbolic Leibniz determinant using subsets of selected columns.
    # Adding a new column counts inversions with all earlier selected ones.
    n = len(matrix)
    states = {0: (ONE,)}
    for row in range(n):
        out = {}
        for mask, coefficient in states.items():
            for col in range(n):
                if (mask >> col) & 1:
                    continue
                if matrix[row][col] == (ZERO,):
                    continue
                product = pmul(coefficient, matrix[row][col])
                if (mask >> (col+1)).bit_count() % 2:
                    product = pscale(product, -ONE)
                m = mask | (1 << col)
                out[m] = padd(out.get(m, (ZERO,)), product)
        states = out
    return states.get((1 << n)-1, (ZERO,))


def solve(A, b):
    n = len(A)
    augmented = [row[:] + [x] for row, x in zip(A, b)]
    R, pivots = rref(augmented)
    demand(pivots == list(range(n)), "singular affine solve")
    return [row[-1] for row in R]


def affine_matrix(A, B, u):
    n = len(A)
    return [[bounded((1-u)*A[i][j]+u*B[i][j]) for j in range(n)] for i in range(n)]


def pair_form(mom, a, b, u, f):
    d = difference(mom[a]["m"], mom[b]["m"])
    K = affine_matrix(mom[a]["A"], mom[b]["A"], u)
    return bounded(quadratic(K, f)-u*(1-u)*dot(d,f)**2)


def pair_analysis(mom, a, b):
    A, B = mom[a]["A"], mom[b]["A"]
    d = difference(mom[a]["m"], mom[b]["m"])
    kernel, complement = common_kernel(A,B)
    result = {"a": a, "b": b, "kernel": kernel, "complement": complement}
    for k in kernel:
        if dot(d,k):
            u = Q(1,2)
            witness = {"a": a, "b": b, "u": u, "f": k, "value": pair_form(mom,a,b,u,k)}
            demand(witness["value"] < 0, "kernel witness sign")
            return {**result, "status": "FAIL", "status_reason": "common-kernel"}, witness
    if not complement:
        return {**result, "status": "PASS", "status_reason": "zero-quotient"}, None
    # A_ij+u(B_ij-A_ij-d_i d_j)+u² d_i d_j is the corrected affine matrix.
    matrix = [[trim((A[i][j], B[i][j]-A[i][j]-d[i]*d[j], d[i]*d[j]))
               for j in complement] for i in complement]
    D = determinant_polynomial(matrix)
    demand(len(D) <= len(complement)+2, "rank-one determinant degree")
    sign_data, u = analyze_sign(D)
    result.update({"status": sign_data["status"], "status_reason": "polynomial",
                   "D": D, "sign": sign_data})
    witness = None
    if u is not None:
        K = affine_matrix(A,B,u)
        U = [[K[i][j] for j in complement] for i in complement]
        g = [d[i] for i in complement]
        h = solve(U,g)
        f = [ZERO]*len(A)
        for i,x in zip(complement,h):
            f[i] = x
        value = pair_form(mom,a,b,u,f)
        demand(0 < u < 1 and value < 0, "polynomial pair witness")
        witness = {"a": a, "b": b, "u": u, "f": f, "value": value}
    return result,witness


def table_analysis(case):
    data = normalize(case)
    mom = moments(data)
    endpoints = []
    witness = None
    for a, m in enumerate(mom):
        ok, coefficients = endpoint_psd(m["A"])
        endpoints.append({"a": a, "status": "PASS" if ok else "FAIL", "newton": coefficients})
        if not ok and witness is None:
            f = endpoint_witness(m["A"])
            demand(f is not None and quadratic(m["A"],f) < 0, "endpoint witness")
            witness = {"a":a,"b":a,"u":ZERO,"f":f,"value":quadratic(m["A"],f)}
    pairs = []
    if witness is None:
        for a,b in itertools.combinations(range(len(mom)),2):
            pair, w = pair_analysis(mom,a,b)
            pairs.append(pair)
            if w is not None and witness is None:
                witness = w
    result = {
        "id":case["id"], "kind":"table", "status":"PASS" if witness is None else "FAIL",
        "normalized":data, "moments":mom,"endpoints":endpoints,"pairs":pairs,
    }
    if witness is not None:
        result["witness"] = witness
    return result


def polynomial_analysis(case):
    demand(set(case)=={"id","kind","coefficients"}, "polynomial key set")
    values = case["coefficients"]
    demand(type(values) is list and len(values) > 0, "polynomial coefficients")
    D = trim([rational(x) for x in values])
    check_limit(len(D) <= 14, "degree cap")
    cert, u = analyze_sign(D)
    result = {"id":case["id"],"kind":"polynomial","status":cert["status"],"D":D,"sign":cert}
    if u is not None:
        result["witness"] = {"u":u,"value":peval(D,u)}
    return result


PREDICTIONS = [
    ("two-exterior-fail","FAIL"), ("two-exterior-tangent","PASS"),
    ("two-exterior-common-kernel-fail","FAIL"), ("rare-strict","PASS"),
    ("rare-sharp","PASS"), ("rare-endpoint-fail","FAIL"),
    ("singular-common-kernel","PASS"), ("singular-complementary-kernels","PASS"),
    ("three-exteriors","PASS"), ("endpoint-zero-diagonal-fail","FAIL"),
    ("endpoint-schur-lift-fail","FAIL"), ("full-rank-three","PASS"),
    ("parity-restricted","PASS"), ("parity-full-fail","FAIL"), ("parity-full-sharp","PASS"),
    ("weighted-raw-tangent","PASS"), ("constant-source","PASS"), ("constant-channel","PASS"),
    ("invalid-mass","INVALID"), ("invalid-noncanonical","INVALID"),
    ("invalid-zero-source-mass","INVALID"), ("invalid-zero-exterior-partition","INVALID"),
    ("full-quotient-cap","UNRESOLVED"), ("nondyadic-tangent","PASS"),
    ("endpoint-and-tangent","PASS"), ("endpoint-powers","PASS"), ("two-odd-roots","FAIL"),
    ("even-and-odd-root","FAIL"), ("negative-near-zero","FAIL"), ("narrow-negative","FAIL"),
    ("identically-zero","PASS"), ("positive-constant","PASS"), ("negative-constant","FAIL"),
    ("polynomial-degree-cap","UNRESOLVED"),
]


def serialize(x):
    if isinstance(x,Q):
        return str(x)
    if isinstance(x,dict):
        return {k:serialize(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):
        return [serialize(v) for v in x]
    return x


def analyze_input(path):
    raw, envelope = strict_json(path, 1<<20)
    demand(type(envelope) is dict and set(envelope)=={"schema","cases"} and
           envelope["schema"]=="glue6v-finite-psd-input-v1" and type(envelope["cases"]) is list,
           "input envelope")
    check_limit(len(envelope["cases"]) <= 64, "case count")
    cases = envelope["cases"]
    demand(all(type(c) is dict and type(c.get("id")) is str and c["id"] and
               c.get("kind") in ("table","polynomial") for c in cases), "case envelope")
    demand(len({c["id"] for c in cases}) == len(cases), "duplicate case")
    demand([c["id"] for c in cases] == [x[0] for x in PREDICTIONS], "registered fixture ids")
    results = []
    for case in cases:
        try:
            result = table_analysis(case) if case["kind"] == "table" else polynomial_analysis(case)
            check_limit(len(json.dumps(serialize(result))) <= (256<<10), "certificate size")
        except Limit as e:
            result = {"id":case["id"],"kind":case["kind"],"status":"UNRESOLVED","reason":str(e)}
        except Invalid as e:
            result = {"id":case["id"],"kind":case["kind"],"status":"INVALID","reason":str(e)}
        results.append(result)
    demand([(r["id"],r["status"]) for r in results] == PREDICTIONS, "registered prediction mismatch")
    return hashlib.sha256(raw).hexdigest(), results


def analytic_controls(results):
    by = {r["id"]:r for r in results}
    def A(name,a=0):
        return by[name]["moments"][a]["A"]
    def pair(name):
        return by[name]["pairs"][0]
    def scalar_mid(name):
        return pair_form(by[name]["moments"],0,1,Q(1,2),[ONE])
    tangent = (Q(1,64),Q(-1,16),Q(1,16))
    demand(A("two-exterior-fail")[0][0] == A("two-exterior-fail",1)[0][0] == Q(3,320)
           and scalar_mid("two-exterior-fail")==Q(-1,160), "binary fail control")
    demand(pair("two-exterior-tangent")["D"]==tangent, "binary tangent")
    demand(A("two-exterior-common-kernel-fail")==[[ZERO]]
           and A("two-exterior-common-kernel-fail",1)==[[ZERO]]
           and scalar_mid("two-exterior-common-kernel-fail")==Q(-1,64), "binary kernel")
    rare = by["rare-strict"]["moments"][1]
    demand(rare["B"][0][0]/rare["W"][0][0]==Q(199,30000)
           and A("rare-sharp",1)==[[ZERO]]
           and A("rare-endpoint-fail",1)==[[Q(-1,160000)]], "rare controls")
    pc = pair("singular-common-kernel")
    demand(pc["kernel"]==[[ONE,ZERO]] and pc["complement"]==[1] and pc["D"]==tangent,
           "singular common kernel")
    pc = pair("singular-complementary-kernels")
    demand(pc["kernel"]==[] and pc["complement"]==[0,1] and pc["D"]==(ZERO,),
           "complementary kernels")
    ex = by["three-exteriors"]
    demand(len(ex["pairs"])==3 and ex["moments"][1]["B"][0][0]/ex["moments"][1]["W"][0][0]==Q(1,3),
           "three exteriors")
    demand(A("endpoint-zero-diagonal-fail")==[[ZERO,Q(-1,16)],[Q(-1,16),ZERO]]
           and quadratic(A("endpoint-zero-diagonal-fail"),[ONE,ONE])==Q(-1,8), "zero diagonal")
    demand(A("endpoint-schur-lift-fail")==[[Q(1,32),Q(-1,16)],[Q(-1,16),Q(1,32)]]
           and quadratic(A("endpoint-schur-lift-fail"),[Q(2),ONE])==Q(-3,32), "Schur lift")
    demand(pair("full-rank-three")["complement"]==[0,1,2], "full rank")
    parity=[ZERO,Q(-2),Q(-2)]
    demand(by["parity-restricted"]["moments"][0]["B"]==zero_matrix(2), "restricted parity")
    control=by["parity-full-fail"]["moments"][0]
    demand(quadratic(control["B"],parity)==Q(1,4)
           and quadratic(control["W"],parity)==Q(3,4)
           and quadratic(A("parity-full-sharp"),parity)==ZERO, "full parity")
    for key in ("p","nu"):
        demand(by["weighted-raw-tangent"]["normalized"][key]==
               by["two-exterior-tangent"]["normalized"][key], "raw normalization")
    demand(by["constant-source"]["normalized"]["features"]==[[]]
           and A("constant-channel")==[[ZERO]]
           and pair("constant-channel")["status_reason"]=="zero-quotient", "constant controls")
    s=by["nondyadic-tangent"]["sign"]
    demand(s["status"]=="PASS" and s["factors"][0]["multiplicity"]==2
           and s["factors"][0]["variations_zero"]-s["factors"][0]["variations_one"]==1,
           "nondyadic tangent")
    for name,powers in (("endpoint-and-tangent",(1,1)),("endpoint-powers",(2,3))):
        s=by[name]["sign"]
        demand((s["left_power"],s["right_power"])==powers,"endpoint powers")
    demand(by["two-odd-roots"]["sign"]["odd_root_count"]==2, "two odd roots")
    demand([f["multiplicity"] for f in by["even-and-odd-root"]["sign"]["factors"]]==[1,2]
           and by["even-and-odd-root"]["sign"]["odd_root_count"]==1, "even and odd roots")
    demand(by["negative-near-zero"]["sign"]["sign_at_zero"]==-1, "negative endpoint extension")
    narrow=by["narrow-negative"]
    demand(narrow["sign"]["odd_root_count"]==2 and
           Q(1,3)<narrow["witness"]["u"]<Q(1000003,3000000), "narrow negative interval")
    demand(by["identically-zero"]["sign"]["method"]=="identically-zero"
           and by["positive-constant"]["sign"]["sign_at_zero"]==1
           and by["negative-constant"]["sign"]["sign_at_zero"]==-1, "constant polynomials")
    return "PASS"


def exact(actual, expected, name="field"):
    expected = serialize(expected)
    demand(type(actual) is type(expected), name + ": type")
    if isinstance(expected,dict):
        demand(actual.keys()==expected.keys(), name+": keys")
        for k in expected:
            exact(actual[k],expected[k],name+"."+k)
    elif isinstance(expected,list):
        demand(len(actual)==len(expected), name+": count")
        for i,(a,b) in enumerate(zip(actual,expected)):
            exact(a,b,f"{name}[{i}]")
    else:
        demand(actual==expected, name+": value")


def verify_endpoint(record, ref, A):
    demand(type(record) is dict and set(record)=={"a","pivots","terminal","status"},
           "endpoint record keys")
    exact(record["a"],ref["a"],"endpoint id")
    exact(record["status"],ref["status"],"endpoint status")
    active=list(range(len(A)))
    current=[row[:] for row in A]
    demand(type(record["pivots"]) is list,"pivot sequence")
    for p in record["pivots"]:
        demand(type(p) is dict and set(p)=={"index","value"},"pivot keys")
        i=p["index"]
        demand(type(i) is int and i in active,"pivot index")
        k=active.index(i)
        value=rational(p["value"],input_value=False)
        demand(value>0 and value==current[k][k],"pivot value")
        other=[j for j in range(len(active)) if j!=k]
        current=[[bounded(current[a][b]-current[a][k]*current[k][b]/value)
                  for b in other] for a in other]
        active.pop(k)
    diag=[current[i][i] for i in range(len(current))]
    terminal=record["terminal"]
    if terminal=="zero-block":
        demand(all(x==0 for row in current for x in row),"zero terminal")
        demand(record["status"]=="PASS","zero terminal status")
    elif terminal=="negative-diagonal":
        demand(any(x<0 for x in diag),"negative terminal")
        demand(record["status"]=="FAIL","negative terminal status")
    elif terminal=="zero-diagonal-offdiagonal":
        demand(all(x==0 for x in diag) and any(x for row in current for x in row),
               "zero-diagonal nonzero terminal")
        demand(record["status"]=="FAIL","zero-diagonal terminal status")
    else:
        raise Invalid("terminal tag")


def verify_sign(actual, expected):
    exact(actual, expected, "sign certificate")
    if actual["method"]=="identically-zero":
        return
    P=tuple(rational(x,input_value=False) for x in actual["P"])
    factors=[]
    product_poly=(ONE,)
    for record in actual["factors"]:
        f=tuple(rational(x,input_value=False) for x in record["factor"])
        multiplicity=record["multiplicity"]
        demand(type(multiplicity) is int and multiplicity>0,"factor multiplicity")
        demand(len(f)>1 and f[-1]==ONE and gcd(f,derivative(f))==(ONE,),
               "factor monic square-free")
        demand(all(gcd(f,g)==(ONE,) for g in factors),"factor coprimality")
        factors.append(f)
        for _ in range(multiplicity):
            product_poly=pmul(product_poly,f)
        seq=sturm(f)
        demand((variations(seq,ZERO),variations(seq,ONE))==
               (record["variations_zero"],record["variations_one"]),"Sturm variations")
    demand(product_poly==monic(P),"square-free reconstruction")


def verify_pair(record, expected, mom):
    exact({k:record[k] for k in ("a","b","kernel","complement","status","status_reason")},
          {k:expected[k] for k in ("a","b","kernel","complement","status","status_reason")},
          "pair base")
    if expected["status_reason"]=="polynomial":
        demand(set(record)==set(expected),"polynomial pair keys")
        exact(record["D"],expected["D"],"determinant polynomial")
        verify_sign(record["sign"],expected["sign"])
    else:
        demand(set(record)==set(expected),"kernel pair keys")
    A,B=mom[expected["a"]]["A"],mom[expected["b"]]["A"]
    for vector in record["kernel"]:
        f=[rational(x,input_value=False) for x in vector]
        demand(matvec(A,f)==[ZERO]*len(A) and matvec(B,f)==[ZERO]*len(B),"reported kernel basis")


def table_witness(record, ref):
    witness=record["witness"]
    demand(type(witness) is dict and set(witness)=={"a","b","u","f","value"},"table witness keys")
    mom=ref["moments"]
    a,b=witness["a"],witness["b"]
    demand(type(a) is int and type(b) is int and 0<=a<=b<len(mom),"witness exterior indices")
    u=rational(witness["u"],input_value=False)
    demand(type(witness["f"]) is list and len(witness["f"])==len(mom[a]["m"]),"witness dimension")
    f=[rational(x,input_value=False) for x in witness["f"]]
    value=rational(witness["value"],input_value=False)
    demand(value==pair_form(mom,a,b,u,f) and value<0,"strict rational table witness")
    if a==b:
        demand(u==0 and any(e["a"]==a and e["status"]=="FAIL" for e in record["endpoints"]),
               "endpoint witness coverage")
    else:
        demand(0<u<1,"interior mixture witness")
        failed=[p for p in record["pairs"] if p["a"]==a and p["b"]==b and p["status"]=="FAIL"]
        demand(len(failed)==1,"paired witness coverage")
        pair=failed[0]
        if pair["status_reason"]=="common-kernel":
            demand(u==Q(1,2) and matvec(mom[a]["A"],f)==[ZERO]*len(f)
                   and matvec(mom[b]["A"],f)==[ZERO]*len(f),"kernel witness")
        else:
            demand(pair["status_reason"]=="polynomial","pair witness reason")
            demand(peval(tuple(rational(x,input_value=False) for x in pair["D"]),u)<0,
                   "negative determinant witness")


def verify_table(record,ref,counts):
    keys={"id","kind","status","normalized","moments","endpoints","pairs"}
    if ref["status"]=="FAIL":
        keys.add("witness")
    demand(set(record)==keys,"table record keys")
    exact(record["normalized"],ref["normalized"],"normalized")
    exact(record["moments"],ref["moments"],"moments")
    endpoints,pairs=record["endpoints"],record["pairs"]
    demand(type(endpoints) is list and type(pairs) is list and
           0<len(endpoints)<=len(ref["endpoints"]),"endpoint coverage")
    for actual,expected,m in zip(endpoints,ref["endpoints"],ref["moments"]):
        verify_endpoint(actual,expected,m["A"])
        counts["endpoints"]+=1
    endpoint_failed=any(e["status"]=="FAIL" for e in endpoints)
    if endpoint_failed:
        demand(pairs==[] and record["status"]=="FAIL","endpoint failure stop")
        if len(endpoints)<len(ref["endpoints"]):
            demand(endpoints[-1]["status"]=="FAIL","truncated endpoint at failure")
    else:
        demand(len(endpoints)==len(ref["endpoints"]),"all endpoints before pairs")
        demand(len(pairs)<=len(ref["pairs"]),"pair record count")
        for actual,expected in zip(pairs,ref["pairs"]):
            verify_pair(actual,expected,ref["moments"])
            counts["pairs"]+=1
            if actual["status_reason"]=="polynomial":
                counts["signs"]+=1
        if record["status"]=="PASS":
            demand(len(pairs)==len(ref["pairs"]) and all(p["status"]=="PASS" for p in pairs),
                   "all passing pairs")
        else:
            demand(any(p["status"]=="FAIL" for p in pairs),"pair failure coverage")
            if len(pairs)<len(ref["pairs"]):
                demand(pairs[-1]["status"]=="FAIL","truncated pair at failure")
    if record["status"]=="FAIL":
        table_witness(record,ref)
        counts["negative_witnesses"]+=1


def verify_polynomial(record,ref,counts):
    keys={"id","kind","status","D","sign"}
    if ref["status"]=="FAIL":
        keys.add("witness")
    demand(set(record)==keys,"polynomial record keys")
    exact(record["D"],ref["D"],"scalar polynomial")
    verify_sign(record["sign"],ref["sign"])
    counts["signs"]+=1
    if ref["status"]=="FAIL":
        w=record["witness"]
        demand(type(w) is dict and set(w)=={"u","value"},"scalar witness keys")
        u=rational(w["u"],input_value=False)
        v=rational(w["value"],input_value=False)
        demand(0<=u<=1 and v==peval(ref["D"],u) and v<0,"strict scalar witness")
        counts["negative_witnesses"]+=1


def verify_certificate(path, digest, input_hash, results):
    raw,cert=strict_json(path,32<<20)
    demand(hashlib.sha256(raw).hexdigest()==digest,"primary certificate seal")
    demand(type(cert) is dict and set(cert)=={"schema","input_sha256","cases"}
           and cert["schema"]=="glue6v-finite-psd-certificate-v1"
           and cert["input_sha256"]==input_hash and type(cert["cases"]) is list
           and len(cert["cases"])==len(results),"certificate envelope")
    counts={"endpoints":0,"pairs":0,"signs":0,"negative_witnesses":0}
    for record,ref in zip(cert["cases"],results):
        demand(type(record) is dict,"case record")
        for key in ("id","kind","status"):
            exact(record[key],ref[key],key)
        if ref["status"] in ("INVALID","UNRESOLVED"):
            demand(set(record)=={"id","kind","status","reason"} and
                   type(record["reason"]) is str and bool(record["reason"]),"nonaffirmative case")
        elif ref["kind"]=="table":
            verify_table(record,ref,counts)
        else:
            verify_polynomial(record,ref,counts)
    return counts


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="command",required=True)
    reference=sub.add_parser("reference")
    reference.add_argument("input",type=Path)
    replay=sub.add_parser("replay")
    replay.add_argument("input",type=Path)
    replay.add_argument("certificate",type=Path)
    replay.add_argument("certificate_sha256")
    args=parser.parse_args()
    input_hash,results=analyze_input(args.input)
    analytic=analytic_controls(results)
    counts={s:sum(r["status"]==s for r in results) for s in ("PASS","FAIL","INVALID","UNRESOLVED")}
    demand(counts=={"PASS":17,"FAIL":11,"INVALID":4,"UNRESOLVED":2},"predicted count totals")
    if args.command=="reference":
        report={"schema":"glue6v-finite-psd-reference-v1","status":"PASS",
                "input_sha256":input_hash,"status_counts":counts,"analytic_controls":analytic,
                "cases":results}
    else:
        checked=verify_certificate(args.certificate,args.certificate_sha256,input_hash,results)
        report={"schema":"glue6v-finite-psd-independent-replay-v1","status":"PASS",
                "input_sha256":input_hash,"certificate_sha256":args.certificate_sha256,
                "status_counts":counts,"analytic_controls":analytic,"checked":checked}
    print(json.dumps(serialize(report),sort_keys=True,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
