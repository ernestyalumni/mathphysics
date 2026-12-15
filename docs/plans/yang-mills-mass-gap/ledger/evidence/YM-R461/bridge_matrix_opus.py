#!/usr/bin/env python3
"""YM-R461 independent bridge reader (complex 2x2 matrix products).

Reads one sealed R461 single-chain stream from argv[1], or from stdin when
argv[1] is '-' or absent. For every frame, in stream order, it writes

    bridge CELL REPLICA ID RAW_MINUS RAW_PLUS COND_MINUS COND_PLUS

to stdout and nothing else. Output is held in memory and written only after
the whole stream has passed validation. On any input error or failed
self-consistency check the script writes nothing to stdout, sends a message to
stderr and exits with a nonzero status (2 = input error, 3 = reader or
numerical check). On success it writes one summary line to stderr. That line
gives the bound on the mathematical approximation error.

Conventions (chosen independently of the lattice code):
  * Link matrix M(q) = [[q0 + i q3, q2 + i q1], [-q2 + i q1, q0 - i q3]].
    The adjoint is the true conjugate transpose. Links are not renormalized.
    Each input must have unit norm within 1e-8; otherwise it is an input error.
  * The oriented plaquette in plane (mu < nu) at base site y is
        U_mu(y) U_nu(y+mu) U_mu(y+nu)^dagger U_nu(y)^dagger,
    with periodic boundaries. tau(U) = Re tr(U) / 2.
  * Target stack: plane (0,1) at x0 = L0-1, x1 = L1-1, indexed by
    j = x2*L3 + x3. Weight 0 for j in {FIRST + o}, -1 for any other
    j < FIRST, +1 for the rest. Every other plaquette has weight +1.
  * The marked link of target face j is the direction-0 link at the face
    start. Its six incident faces come from the actual loops. If a face
    traverses the marked link backward, it is cycled so that U_l^dagger
    comes first, and the adjoint of the remaining product is the detour,
    so tau(face) = tau(U_l S_face). This identity is checked on every face
    of every frame.
  * A_P = sum of w_f S_f over incident faces with w_f != 0, and B_P = S of
    the deleted target face.
        F_pm    = exp(+- beta * sum_{P in J} tau(U_P))
        Fhat_pm = prod_P Q(beta |A_P +- B_P|) / Q(beta |A_P|)
    with Q(x) = 2 I_1(x)/x and Q(0) = 1. For a quaternion-form matrix X,
    |X| = sqrt(det X), which equals the half Frobenius norm.

Haar integral and the approximation error:
  Q(x) = (2/pi) int_{-1}^{1} sqrt(1 - t^2) e^{x t} dt
       = sum_{k >= 0} (x^2/4)^k / (k! (k+1)!)      (every term positive).
  The series is summed with math.fsum. It stops only when a rigorous
  geometric bound on the remaining tail is at most 1e-18 of the partial sum.
  The ratios t_{k+1}/t_k decrease, so tail <= t_{n+1}/(1 - rho_{n+1}).
  A floating-point rounding estimate of (4 n + 2) eps is added. When x > 0,
  Q is also computed with Gauss-Chebyshev rules of the second kind at 32 and
  64 nodes. The two rules must agree with each other within 1e-13 relative,
  which is the explicit convergence check. The 64-node rule must also agree
  with the series within 1e-13 relative. A per-Q relative bound above 1e-14
  is an error. At x = 0 the script returns exactly 1, so beta = 0 gives
  exact unit weights. That is also asserted for Cell 0.

Frame-order convention accepted by this reader:
  * IDs are consecutive integers, and the first ID is 0 or 1.
  * UPDATE values increase by exactly STRIDE, and the first UPDATE is BURN or
    BURN + STRIDE.
  * LINK records are strictly increasing in (X0, X1, X2, X3, MU).
  * Any other stream is reported as an input error.
"""

import math
import re
import sys

EXIT_INPUT_ERROR = 2
EXIT_READER_ERROR = 3


class InputError(Exception):
    pass


class ReaderError(Exception):
    pass


def fail(msg):
    raise InputError(msg)


def internal(msg):
    raise ReaderError(msg)


# ---------------------------------------------------------------------------
# Registered design
# ---------------------------------------------------------------------------

REGISTERED = {
    0: {"L": (4, 4, 4, 4), "beta": "0", "first": 0, "offsets": (0,),
        "burn": 64, "frames": 32, "stride": 4},
    1: {"L": (4, 4, 4, 4), "beta": "0.5", "first": 8, "offsets": (0,),
        "burn": 1024, "frames": 128, "stride": 8},
    2: {"L": (4, 4, 4, 4), "beta": "2.3898", "first": 8, "offsets": (0,),
        "burn": 4096, "frames": 128, "stride": 16},
    3: {"L": (4, 4, 4, 4), "beta": "2.3898", "first": 8, "offsets": (0, 2),
        "burn": 4096, "frames": 128, "stride": 16},
    4: {"L": (6, 12, 12, 12), "beta": "2.3235", "first": 72, "offsets": (0,),
        "burn": 4096, "frames": 128, "stride": 16},
    5: {"L": (6, 12, 12, 12), "beta": "2.3235", "first": 72, "offsets": (0, 2),
        "burn": 4096, "frames": 128, "stride": 16},
}
REPLICAS = (0, 1, 2, 3)
SEED_BASE = 9461000000


def registered_seed(cell, replica):
    return SEED_BASE + 10000 * cell + 100 * replica


def check_registry():
    seen = {}
    for cell in sorted(REGISTERED):
        spec = REGISTERED[cell]
        L = spec["L"]
        if len(L) != 4 or any(n < 4 or n % 2 != 0 for n in L):
            internal("registry: box %r is not an even box with sides >= 4" % (L,))
        b = float(spec["beta"])
        if not math.isfinite(b) or b < 0.0:
            internal("registry: invalid beta for cell %d" % cell)
        for r in REPLICAS:
            s = registered_seed(cell, r)
            if s in seen:
                internal("registry: seed %d repeated (%r and %r)"
                         % (s, seen[s], (cell, r)))
            seen[s] = (cell, r)


# ---------------------------------------------------------------------------
# Token parsing
# ---------------------------------------------------------------------------

INT_RE = re.compile(r"(0|[1-9][0-9]*)")
OFFSETS_RE = re.compile(r"(0|[1-9][0-9]*)(,(0|[1-9][0-9]*))*")
BETA_RE = re.compile(r"[0-9]+(\.[0-9]+)?([eE][+-]?[0-9]+)?")
SCI_RE = re.compile(r"[+-]?([0-9])\.([0-9]+)[eE][+-]?[0-9]+")


def pint(tok, what):
    if INT_RE.fullmatch(tok) is None:
        fail("%s: '%s' is not a canonical nonnegative integer" % (what, tok))
    return int(tok)


def psci(tok, what):
    m = SCI_RE.fullmatch(tok)
    if m is None:
        fail("%s: '%s' is not in scientific notation" % (what, tok))
    if 1 + len(m.group(2)) < 17:
        fail("%s: '%s' has fewer than 17 significant digits" % (what, tok))
    v = float(tok)
    if not math.isfinite(v):
        fail("%s: '%s' is not finite" % (what, tok))
    return v


# ---------------------------------------------------------------------------
# Complex 2x2 matrices stored as (a, b, c, d) for [[a, b], [c, d]]
# ---------------------------------------------------------------------------

ZERO = (0j, 0j, 0j, 0j)
ROUND_TOL = 1e-12
NORM_TOL = 1e-8
SLACK = 1e-6


def mat_from_q(q0, q1, q2, q3):
    return (complex(q0, q3), complex(q2, q1), complex(-q2, q1), complex(q0, -q3))


def mmul(X, Y):
    a, b, c, d = X
    e, f, g, h = Y
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def madj(X):
    a, b, c, d = X
    return (a.conjugate(), c.conjugate(), b.conjugate(), d.conjugate())


def madd(X, Y, s):
    return tuple(x + s * y for x, y in zip(X, Y))


def mprod(mats):
    R = mats[0]
    for M in mats[1:]:
        R = mmul(R, M)
    return R


def half_trace(X):
    tr = X[0] + X[3]
    if abs(tr.imag) > ROUND_TOL * (1.0 + abs(tr)):
        internal("trace has imaginary part %.3e" % tr.imag)
    return 0.5 * tr.real


def qnorm(X):
    """|X| for a real-quaternion-form matrix, with structural checks."""
    a, b, c, d = X
    h = 0.5 * (abs(a) ** 2 + abs(b) ** 2 + abs(c) ** 2 + abs(d) ** 2)
    scale = math.sqrt(h)
    tol = ROUND_TOL * (1.0 + scale)
    if abs(d - a.conjugate()) > tol or abs(c + b.conjugate()) > tol:
        internal("matrix left the quaternion subspace")
    det = a * d - b * c
    if abs(det.real - h) > ROUND_TOL * (1.0 + h) or abs(det.imag) > ROUND_TOL * (1.0 + h):
        internal("det and half Frobenius norm disagree")
    return scale


# ---------------------------------------------------------------------------
# Haar integral Q(x) = 2 I_1(x) / x
# ---------------------------------------------------------------------------

EPS = sys.float_info.epsilon
Q_CROSS_TOL = 1e-13
Q_REL_BOUND_MAX = 1e-14


def q_series(x):
    if x == 0.0:
        return 1.0, 0.0
    y = 0.25 * x * x
    terms = [1.0]
    t = 1.0
    s = 1.0
    k = 0
    while True:
        t_next = t * y / ((k + 1) * (k + 2))   # t_{k+1}
        rho_next = y / ((k + 2) * (k + 3))     # t_{k+2}/t_{k+1}; ratios decrease
        if rho_next < 0.5:
            tail = t_next / (1.0 - rho_next)   # >= sum_{m > k} t_m
            if tail <= 1e-18 * s:
                break
        terms.append(t_next)
        s += t_next
        t = t_next
        k += 1
        if k > 4000:
            internal("Q series did not converge at x=%r" % x)
    total = math.fsum(terms)
    rounding = (4.0 * len(terms) + 2.0) * EPS * total
    return total, (tail + rounding) / total


def gc2_rule(n):
    nodes = []
    for i in range(1, n + 1):
        th = i * math.pi / (n + 1)
        nodes.append((math.cos(th), math.sin(th) ** 2))
    return n, nodes


GC_COARSE = gc2_rule(32)
GC_FINE = gc2_rule(64)


def q_quad(x, rule):
    n, nodes = rule
    return (2.0 / (n + 1)) * math.fsum(s2 * math.exp(x * c) for c, s2 in nodes)


def haar_q(x, xmax):
    if not math.isfinite(x) or x < 0.0:
        internal("Q argument %r is not finite and nonnegative" % x)
    if x > xmax:
        fail("Q argument %r exceeds the admissible bound %r" % (x, xmax))
    val, rel = q_series(x)
    if x > 0.0:
        qc = q_quad(x, GC_COARSE)
        qf = q_quad(x, GC_FINE)
        if abs(qc - qf) > Q_CROSS_TOL * qf:
            internal("Gauss-Chebyshev rule not converged at x=%r" % x)
        if abs(qf - val) > Q_CROSS_TOL * val:
            internal("series and quadrature disagree at x=%r" % x)
    if rel > Q_REL_BOUND_MAX:
        internal("Q relative error bound %.3e too large at x=%r" % (rel, x))
    if not math.isfinite(val) or val < 1.0:
        internal("Q(%r) = %r is not finite and >= 1" % (x, val))
    return val, rel


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------

def build_geometry(spec):
    L = spec["L"]
    L0, L1, L2, L3 = L
    first = spec["first"]
    offsets = spec["offsets"]
    nstack = L2 * L3
    targets = [first + o for o in offsets]
    if len(set(targets)) != len(targets):
        fail("repeated target offsets")
    for j in targets:
        if j < 0 or j >= nstack:
            fail("target index %d outside the stack of size %d" % (j, nstack))
    tset = frozenset(targets)

    def shift(x, d, s):
        y = list(x)
        y[d] = (y[d] + s) % L[d]
        return tuple(y)

    def weight(face):
        y, mu, nu = face
        if (mu, nu) == (0, 1) and y[0] == L0 - 1 and y[1] == L1 - 1:
            j = y[2] * L3 + y[3]
            if j in tset:
                return 0
            if j < first:
                return -1
            return 1
        return 1

    def loop(face):
        y, mu, nu = face
        return [(y + (mu,), 1),
                (shift(y, mu, 1) + (nu,), 1),
                (shift(y, nu, 1) + (mu,), -1),
                (y + (nu,), -1)]

    marked = []
    for j in targets:
        x = (L0 - 1, L1 - 1, j // L3, j % L3)
        ml = x + (0,)
        target_face = (x, 0, 1)
        faces = []
        for nu in (1, 2, 3):
            faces.append((x, 0, nu))                 # forward through ml
            faces.append((shift(x, nu, -1), 0, nu))  # backward through ml
        if len(set(faces)) != 6:
            fail("incident faces of marked link %r are not distinct" % (ml,))
        entries = []
        local = set()
        zero_faces = []
        for f in faces:
            lp = loop(f)
            if len(set(lk for lk, _ in lp)) != 4:
                fail("face %r has repeated links" % (f,))
            pos = [k for k, (lk, _) in enumerate(lp) if lk == ml]
            if len(pos) != 1:
                fail("face %r does not contain the marked link exactly once" % (f,))
            k = pos[0]
            orient = lp[k][1]
            expected = 1 if f[0] == x else -1
            if orient != expected:
                fail("face %r traverses the marked link with the wrong orientation" % (f,))
            w = weight(f)
            if w not in (-1, 0, 1):
                fail("face %r has weight %r" % (f, w))
            if w == 0:
                zero_faces.append(f)
            for lk, _ in lp:
                local.add(lk)
            entries.append({"face": f, "loop": lp, "rest": lp[k + 1:] + lp[:k],
                            "orient": orient, "weight": w})
        if zero_faces != [target_face]:
            fail("zero-weight incident faces of %r are %r, expected only %r"
                 % (ml, zero_faces, target_face))
        if len(local) != 19:
            fail("local link set of %r has %d links, expected 19" % (ml, len(local)))
        marked.append({"j": j, "link": ml, "faces": entries,
                       "face_keys": frozenset(faces), "local": frozenset(local),
                       "n_weighted": sum(1 for e in entries if e["weight"] != 0)})

    for a in range(len(marked)):
        for b in range(a + 1, len(marked)):
            A, B = marked[a], marked[b]
            if A["face_keys"] & B["face_keys"]:
                fail("marked links %r and %r share a plaquette" % (A["link"], B["link"]))
            if A["link"] in B["local"] or B["link"] in A["local"]:
                fail("marked link inside another marked link's local set")
            xa, xb = A["link"][:4], B["link"][:4]
            if xa[:3] != xb[:3]:
                fail("marked links %r and %r differ outside direction 3" % (xa, xb))
            d = (xb[3] - xa[3]) % L3
            if d not in (2, L3 - 2):
                fail("marked links %r and %r are not two sites apart in direction 3"
                     % (xa, xb))

    required = set()
    for m in marked:
        required |= m["local"]
    return {"L": L, "marked": marked, "required": sorted(required)}


# ---------------------------------------------------------------------------
# Frame evaluation
# ---------------------------------------------------------------------------

def evaluate_frame(geom, links, beta):
    taus = []
    cond_plus = 1.0
    cond_minus = 1.0
    max_rel = 0.0
    for m in geom["marked"]:
        Ul = links[m["link"]]
        A = ZERO
        B = None
        tau_target = None
        for e in m["faces"]:
            mats = [links[lk] if o == 1 else madj(links[lk]) for lk, o in e["loop"]]
            tau_full = half_trace(mprod(mats))
            if abs(tau_full) > 1.0 + SLACK:
                fail("face %r has |tau| = %r > 1" % (e["face"], tau_full))
            rest = [links[lk] if o == 1 else madj(links[lk]) for lk, o in e["rest"]]
            R = mprod(rest)
            S = R if e["orient"] == 1 else madj(R)
            tau_split = half_trace(mmul(Ul, S))
            if abs(tau_full - tau_split) > ROUND_TOL:
                internal("detour identity failed on face %r" % (e["face"],))
            if e["weight"] == 0:
                B = S
                tau_target = tau_full
            else:
                A = madd(A, S, float(e["weight"]))
        if B is None or tau_target is None:
            internal("no deleted face for marked link %r" % (m["link"],))
        nA = m["n_weighted"]
        a = qnorm(A)
        ap = qnorm(madd(A, B, 1.0))
        am = qnorm(madd(A, B, -1.0))
        if a > nA * (1.0 + SLACK) or ap > (nA + 1) * (1.0 + SLACK) \
                or am > (nA + 1) * (1.0 + SLACK):
            fail("staple norm out of range at marked link %r" % (m["link"],))
        xmax = beta * (nA + 1) * (1.0 + SLACK)
        qa, ea = haar_q(beta * a, xmax)
        qp, ep = haar_q(beta * ap, xmax)
        qm, em = haar_q(beta * am, xmax)
        cond_plus *= qp / qa
        cond_minus *= qm / qa
        max_rel = max(max_rel, ea + ep, ea + em)
        taus.append(tau_target)
    ts = math.fsum(taus)
    raw_plus = math.exp(beta * ts)
    raw_minus = math.exp(-beta * ts)
    vals = (raw_minus, raw_plus, cond_minus, cond_plus)
    for v in vals:
        if not math.isfinite(v) or v <= 0.0:
            internal("bridge factor %r is not finite and positive" % v)
    if beta == 0.0 and any(v != 1.0 for v in vals):
        internal("beta = 0 did not give exact unit weights")
    return vals, max_rel * len(geom["marked"])


# ---------------------------------------------------------------------------
# Stream reader
# ---------------------------------------------------------------------------

def read_text(argv):
    if len(argv) > 2:
        fail("usage: reader.py [STREAM | -]")
    path = argv[1] if len(argv) == 2 else "-"
    try:
        if path == "-":
            data = sys.stdin.buffer.read()
        else:
            with open(path, "rb") as fh:
                data = fh.read()
    except OSError as exc:
        fail("cannot read input: %s" % exc)
    try:
        return data.decode("ascii")
    except UnicodeDecodeError:
        fail("input is not ASCII")


def parse_header(tok):
    if len(tok) != 14 or tok[0] != "R461":
        fail("header must be 'R461 CELL REPLICA SEED L0 L1 L2 L3 BETA FIRST "
             "OFFSETS BURN FRAMES STRIDE'")
    cell = pint(tok[1], "CELL")
    rep = pint(tok[2], "REPLICA")
    seed = pint(tok[3], "SEED")
    if cell not in REGISTERED:
        fail("unregistered cell %d" % cell)
    if rep not in REPLICAS:
        fail("unregistered replica %d" % rep)
    spec = REGISTERED[cell]
    if seed != registered_seed(cell, rep):
        fail("seed %d is not the registered seed %d"
             % (seed, registered_seed(cell, rep)))
    L = tuple(pint(t, "L") for t in tok[4:8])
    if L != spec["L"]:
        fail("sides %r differ from registered %r" % (L, spec["L"]))
    if BETA_RE.fullmatch(tok[8]) is None:
        fail("BETA '%s' is not a nonnegative finite decimal" % tok[8])
    beta = float(tok[8])
    if not math.isfinite(beta) or beta < 0.0:
        fail("BETA must be finite and nonnegative")
    if beta != float(spec["beta"]):
        fail("BETA %r differs from registered %s" % (beta, spec["beta"]))
    first = pint(tok[9], "FIRST")
    if OFFSETS_RE.fullmatch(tok[10]) is None:
        fail("OFFSETS '%s' must be comma-separated integers without brackets" % tok[10])
    offsets = tuple(int(t) for t in tok[10].split(","))
    burn = pint(tok[11], "BURN")
    frames = pint(tok[12], "FRAMES")
    stride = pint(tok[13], "STRIDE")
    for name, got in (("FIRST", first), ("OFFSETS", offsets), ("BURN", burn),
                      ("FRAMES", frames), ("STRIDE", stride)):
        want = spec[name.lower()]
        if got != want:
            fail("%s %r differs from registered %r" % (name, got, want))
    if frames <= 0 or stride <= 0:
        fail("FRAMES and STRIDE must be positive")
    return cell, rep, beta, spec


def run(argv):
    check_registry()
    text = read_text(argv)
    lines = text.split("\n")
    while lines and lines[-1].strip() == "":
        lines.pop()
    if not lines:
        fail("empty stream")
    n = len(lines)

    def toks(idx):
        line = lines[idx]
        if "\r" in line:
            fail("line %d: carriage return" % (idx + 1))
        t = line.split()
        if not t:
            fail("line %d: blank line" % (idx + 1))
        return t

    cell, rep, beta, spec = parse_header(toks(0))
    geom = build_geometry(spec)
    required = geom["required"]
    L = geom["L"]
    burn, frames, stride = spec["burn"], spec["frames"], spec["stride"]

    out = []
    max_rel = 0.0
    frames_seen = 0
    prev_id = None
    prev_upd = None
    done = False
    i = 1
    while i < n:
        tok = toks(i)
        i += 1
        if tok[0] == "DONE":
            if len(tok) != 2:
                fail("line %d: malformed DONE" % i)
            d = pint(tok[1], "DONE FRAMES")
            if d != frames or frames_seen != frames:
                fail("DONE %d, frames read %d, registered %d" % (d, frames_seen, frames))
            done = True
            break
        if tok[0] != "FRAME" or len(tok) != 3:
            fail("line %d: expected 'FRAME ID UPDATE' or 'DONE FRAMES'" % i)
        if frames_seen >= frames:
            fail("line %d: more than %d frames" % (i, frames))
        fid = pint(tok[1], "FRAME ID")
        upd = pint(tok[2], "FRAME UPDATE")
        if prev_id is None:
            if fid not in (0, 1):
                fail("first frame ID %d is not 0 or 1" % fid)
            if upd not in (burn, burn + stride):
                fail("first UPDATE %d is not BURN or BURN+STRIDE" % upd)
        else:
            if fid != prev_id + 1:
                fail("frame ID %d does not follow %d" % (fid, prev_id))
            if upd != prev_upd + stride:
                fail("UPDATE %d does not follow %d by stride %d" % (upd, prev_upd, stride))

        keys = []
        links = {}
        while True:
            if i >= n:
                fail("stream ends inside frame %d" % fid)
            t = toks(i)
            i += 1
            if t[0] == "LINK":
                if len(t) != 10:
                    fail("line %d: malformed LINK" % i)
                coords = tuple(pint(v, "LINK X") for v in t[1:5])
                mu = pint(t[5], "LINK MU")
                for dd in range(4):
                    if coords[dd] >= L[dd]:
                        fail("line %d: coordinate out of range" % i)
                if mu > 3:
                    fail("line %d: MU out of range" % i)
                key = coords + (mu,)
                if keys and key <= keys[-1]:
                    fail("line %d: LINK records not strictly sorted" % i)
                q = [psci(v, "LINK Q") for v in t[6:10]]
                nrm = math.sqrt(math.fsum(v * v for v in q))
                if abs(nrm - 1.0) > NORM_TOL:
                    fail("line %d: link norm %r outside 1e-8" % (i, nrm))
                keys.append(key)
                links[key] = mat_from_q(q[0], q[1], q[2], q[3])
            elif t[0] == "END":
                if len(t) != 3:
                    fail("line %d: malformed END" % i)
                if pint(t[1], "END ID") != fid:
                    fail("line %d: END ID does not match FRAME ID %d" % (i, fid))
                if pint(t[2], "END COUNT") != len(keys):
                    fail("line %d: END COUNT does not match %d records" % (i, len(keys)))
                break
            else:
                fail("line %d: expected LINK or END" % i)

        if keys != required:
            have = set(keys)
            need = set(required)
            fail("frame %d: link set mismatch (%d missing, %d extra)"
                 % (fid, len(need - have), len(have - need)))
        vals, rel = evaluate_frame(geom, links, beta)
        max_rel = max(max_rel, rel)
        out.append("bridge %d %d %d %.17e %.17e %.17e %.17e\n"
                   % ((cell, rep, fid) + vals))
        frames_seen += 1
        prev_id = fid
        prev_upd = upd

    if not done:
        fail("missing DONE")
    if i != n:
        fail("content after DONE")
    return out, cell, rep, frames_seen, max_rel


def main(argv):
    try:
        out, cell, rep, nframes, max_rel = run(argv)
    except InputError as exc:
        sys.stderr.write("R461 independent reader: INPUT ERROR: %s\n" % exc)
        return EXIT_INPUT_ERROR
    except ReaderError as exc:
        sys.stderr.write("R461 independent reader: CHECK FAILED: %s\n" % exc)
        return EXIT_READER_ERROR
    sys.stdout.write("".join(out))
    sys.stdout.flush()
    sys.stderr.write("R461 independent reader: cell %d replica %d frames %d; "
                     "Q-ratio relative approximation bound <= %.3e\n"
                     % (cell, rep, nframes, max_rel))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
