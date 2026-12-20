#!/usr/bin/env python3
"""Exact rational independent reader for the stated Haar/Gram pencil test."""

import csv
import sys
from fractions import Fraction
from math import gcd


NSTATE = 47
EDGE_LEN = (1, 1, 1, 2, 2, 2)
BETAS = (Fraction(0), Fraction(1, 10), Fraction(1, 2))
PS = (9, 18)
Q0S = (Fraction(1, 2), Fraction(1, 15))
ETA = Fraction(1, 50)
PINS_SIGNS = (
    "+++",
    "++-",
    "+-+",
    "+--",
    "-++",
    "-+-",
    "--+",
    "---",
)
GENERIC_B = (
    (Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)),
    (Fraction(3, 5), Fraction(4, 5), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(1, 3), Fraction(2, 3), Fraction(2, 3)),
)
SCALE80 = 1 << 80
DEC12 = 10 ** 12


def die(msg):
    raise SystemExit(msg)


def parse_frac(s):
    t = str(s).strip()
    if t == "":
        die("empty rational")
    return Fraction(t)


def canon_frac(x):
    if x.denominator == 1:
        return str(x.numerator)
    return "%d/%d" % (x.numerator, x.denominator)


def lcm(a, b):
    return a // gcd(a, b) * b


def floor_frac(x):
    return x.numerator // x.denominator


def ceil_12_str(x):
    if x < 0:
        die("negative delta")
    num = x.numerator * DEC12
    den = x.denominator
    q, r = divmod(num, den)
    if r:
        q += 1
    whole, frac = divmod(q, DEC12)
    return "%d.%012d" % (whole, frac)


def read_csv(path, required):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        die("empty csv: %s" % path)
    missing = [c for c in required if c not in rows[0]]
    if missing:
        die("missing columns in %s: %s" % (path, ",".join(missing)))
    return rows


def load_features(path):
    rows = read_csv(path, ("state", "exponent", "coef_real", "coef_imag"))
    terms = [[] for _ in range(NSTATE)]
    L = [0 for _ in range(NSTATE)]
    seen_states = set()
    for row in rows:
        st = int(row["state"])
        if st < 0 or st >= NSTATE:
            die("feature state out of range")
        seen_states.add(st)
        exp = str(row["exponent"]).strip()
        if len(exp) != 12 or any(ch < "0" or ch > "9" for ch in exp):
            die("exponent must be 12 digits")
        cr = parse_frac(row["coef_real"])
        ci = parse_frac(row["coef_imag"])
        if cr.denominator != 1 or ci != 0:
            die("coefficients must be integers real")
        c = cr.numerator
        terms[st].append((exp, c))
        L[st] += abs(c)
    if seen_states != set(range(NSTATE)):
        die("features must cover states 0..46")
    return terms, L


def load_states(path):
    rows = read_csv(path, ("state", "labels", "norm2"))
    labels = [None] * NSTATE
    norm2 = [None] * NSTATE
    seen = set()
    for row in rows:
        st = int(row["state"])
        if st < 0 or st >= NSTATE:
            die("state index out of range")
        if st in seen:
            die("duplicate state")
        seen.add(st)
        lab = str(row["labels"]).strip()
        if len(lab) != 6 or any(ch < "0" or ch > "9" for ch in lab):
            die("labels must be six digits")
        if any(ch > "2" for ch in lab):
            die("twice-spin labels must be 0,1,2")
        n2 = parse_frac(row["norm2"])
        if n2 == 0:
            die("norm2 must be nonzero")
        labels[st] = lab
        norm2[st] = n2
    if seen != set(range(NSTATE)):
        die("states must cover 0..46")
    return labels, norm2


def load_gram(path):
    rows = read_csv(path, ("beta", "i", "j", "real", "imag"))
    grams = {b: [[None] * NSTATE for _ in range(NSTATE)] for b in BETAS}
    keys = {b: set() for b in BETAS}
    for row in rows:
        beta = parse_frac(row["beta"])
        if beta not in grams:
            die("unexpected beta")
        i = int(row["i"])
        j = int(row["j"])
        if not (0 <= i < NSTATE and 0 <= j < NSTATE):
            die("gram index out of range")
        if i > j:
            i, j = j, i
        re = parse_frac(row["real"])
        im = parse_frac(row["imag"])
        if im != 0:
            die("gram imag must be zero")
        if (i, j) in keys[beta]:
            die("duplicate gram key")
        keys[beta].add((i, j))
        grams[beta][i][j] = re
        grams[beta][j][i] = re
    need = {(i, j) for i in range(NSTATE) for j in range(i, NSTATE)}
    for b in BETAS:
        if keys[b] != need:
            die("gram keys incomplete for beta %s" % canon_frac(b))
        for i in range(NSTATE):
            for j in range(NSTATE):
                if grams[b][i][j] is None:
                    die("gram hole")
    return grams


class RMat(object):
    __slots__ = ("n", "d")

    def __init__(self, nums, den):
        self.n = nums
        self.d = den
        self.reduce()

    def reduce(self):
        g = self.d
        for row in self.n:
            for x in row:
                g = gcd(g, x)
                if g == 1:
                    self.d = abs(self.d)
                    if self.d != den_sign_fix(self):
                        pass
                    return
        if g > 1:
            if self.d < 0:
                g = -g
            self.d //= g
            nn = self.n
            for i in range(NSTATE):
                row = nn[i]
                for j in range(NSTATE):
                    row[j] //= g
        if self.d < 0:
            self.d = -self.d
            nn = self.n
            for i in range(NSTATE):
                row = nn[i]
                for j in range(NSTATE):
                    row[j] = -row[j]

    def frac(self, i, j):
        return Fraction(self.n[i][j], self.d)

    def is_symmetric(self):
        nn = self.n
        for i in range(NSTATE):
            for j in range(i + 1, NSTATE):
                if nn[i][j] != nn[j][i]:
                    return False
        return True


def den_sign_fix(m):
    return m.d


def rmat_from_frac(S):
    den = 1
    for i in range(NSTATE):
        for j in range(NSTATE):
            den = lcm(den, S[i][j].denominator)
    nums = [[(S[i][j].numerator * (den // S[i][j].denominator)) for j in range(NSTATE)] for i in range(NSTATE)]
    return RMat(nums, den)


def rmat_diag_from_frac(c):
    den = 1
    for x in c:
        den = lcm(den, x.denominator)
    nums = [[0] * NSTATE for _ in range(NSTATE)]
    for i in range(NSTATE):
        nums[i][i] = c[i].numerator * (den // c[i].denominator)
    return RMat(nums, den)


def rmat_mul(A, B):
    An, Ad = A.n, A.d
    Bn, Bd = B.n, B.d
    C = [[0] * NSTATE for _ in range(NSTATE)]
    for i in range(NSTATE):
        Ai = An[i]
        Ci = C[i]
        for k in range(NSTATE):
            aik = Ai[k]
            if aik == 0:
                continue
            Bk = Bn[k]
            for j in range(NSTATE):
                Ci[j] += aik * Bk[j]
    return RMat(C, Ad * Bd)


def rmat_mul_diag_right(A, cdiag, cden):
    # A * diag(cdiag/cden)
    An = A.n
    C = [[An[i][j] * cdiag[j] for j in range(NSTATE)] for i in range(NSTATE)]
    return RMat(C, A.d * cden)


def rmat_vec(A, v):
    # v Fraction vector
    out = [Fraction(0) for _ in range(NSTATE)]
    Ad = A.d
    An = A.n
    for i in range(NSTATE):
        s = Fraction(0)
        row = An[i]
        for j in range(NSTATE):
            if row[j]:
                s += row[j] * v[j]
        out[i] = s / Ad
    return out


def frac_mat_vec(S, v):
    out = [Fraction(0) for _ in range(NSTATE)]
    for i in range(NSTATE):
        s = Fraction(0)
        row = S[i]
        for j in range(NSTATE):
            if row[j]:
                s += row[j] * v[j]
        out[i] = s
    return out


def dot(u, v):
    s = Fraction(0)
    for i in range(NSTATE):
        s += u[i] * v[i]
    return s


def avec_from_a(beta):
    z = 1 + beta + Fraction(5, 8) * beta * beta
    a0 = Fraction(1)
    a1 = (beta + beta * beta) / (4 * z)
    a2 = (beta * beta) / (24 * z)
    return (a0, a1, a2)


def apow(a, e):
    if e == 0:
        return Fraction(1)
    if a == 0:
        return Fraction(0)
    return a ** e


def build_C(beta, labels, norm2):
    avec = avec_from_a(beta)
    C = [Fraction(0) for _ in range(NSTATE)]
    for i in range(NSTATE):
        prod = Fraction(1)
        lab = labels[i]
        for e in range(6):
            prod *= apow(avec[int(lab[e])], EDGE_LEN[e])
        C[i] = prod / norm2[i]
    return C


def eval_F(terms, bquat):
    vars12 = []
    for q in bquat:
        vars12.extend(q)
    F = [Fraction(0) for _ in range(NSTATE)]
    for i in range(NSTATE):
        s = Fraction(0)
        for exp, coef in terms[i]:
            mon = Fraction(coef)
            zero = False
            for k in range(12):
                e = ord(exp[k]) - 48
                if e == 0:
                    continue
                base = vars12[k]
                if base == 0:
                    zero = True
                    break
                mon *= base ** e
            if not zero:
                s += mon
        F[i] = s
    return F


def h_of(beta, bquat):
    h = Fraction(1)
    for q in bquat:
        h *= 1 + beta / 2 + beta * q[0] / 2
    return h


def pin_quat(pin):
    if pin == "generic":
        return GENERIC_B
    out = []
    for ch in pin:
        sgn = Fraction(1) if ch == "+" else Fraction(-1)
        out.append((sgn, Fraction(0), Fraction(0), Fraction(0)))
    return tuple(out)


def epsilon_of(c, L):
    if c[0] <= 0:
        return None
    s = Fraction(0)
    c0 = c[0]
    for i in range(1, NSTATE):
        if c[i]:
            s += abs(c[i]) * L[i]
    return s / c0


def ratio_pack(cm, cn, Fm, eps_m, eps_n):
    if eps_m is None or eps_n is None:
        return None
    if not (eps_m < 1 and eps_n < 1):
        return None
    if cn[0] == 0:
        return None
    r = cm[0] / cn[0]
    delta = (eps_m + eps_n) / (1 - eps_m)
    if not (delta < 1):
        return None
    return r, delta


def mat_S_A_S(S, A):
    # S * A * S as Fraction matrix, S Fraction, A RMat
    # First T = A * S
    AS = [[Fraction(0) for _ in range(NSTATE)] for _ in range(NSTATE)]
    Ad = A.d
    An = A.n
    for i in range(NSTATE):
        for k in range(NSTATE):
            aik = An[i][k]
            if aik == 0:
                continue
            fak = Fraction(aik, Ad)
            Sk = S[k]
            row = AS[i]
            for j in range(NSTATE):
                if Sk[j]:
                    row[j] += fak * Sk[j]
    SAS = [[Fraction(0) for _ in range(NSTATE)] for _ in range(NSTATE)]
    for i in range(NSTATE):
        Si = S[i]
        row = SAS[i]
        for k in range(NSTATE):
            sik = Si[k]
            if sik == 0:
                continue
            ASk = AS[k]
            for j in range(NSTATE):
                row[j] += sik * ASk[j]
    for i in range(NSTATE):
        for j in range(i + 1, NSTATE):
            SAS[j][i] = SAS[i][j]
    return SAS


def build_Q(S, SAS2, SAS4, q0, rG, r1, r2, dG, d1, d2):
    left = (q0 + ETA) * (1 - dG)
    mid = rG * ((1 + q0) * r1 / (1 - d1))
    right = rG * (r2 / (1 + d2))
    Q = [[Fraction(0) for _ in range(NSTATE)] for _ in range(NSTATE)]
    for i in range(NSTATE):
        for j in range(i, NSTATE):
            val = left * S[i][j] - mid * SAS2[i][j] + right * SAS4[i][j]
            Q[i][j] = val
            Q[j][i] = val
    return Q


def directed_integer(Q):
    M = [[0] * NSTATE for _ in range(NSTATE)]
    for i in range(NSTATE):
        for j in range(i, NSTATE):
            fl = floor_frac(Q[i][j] * SCALE80)
            M[i][j] = fl
            M[j][i] = fl
        M[i][i] -= NSTATE
    return M


def bareiss_pd(M0):
    n = NSTATE
    A = [row[:] for row in M0]
    prev = 1
    for k in range(n):
        pivot = A[k][k]
        if pivot <= 0:
            return False
        if k == n - 1:
            break
        for i in range(k + 1, n):
            aik = A[i][k]
            for j in range(i, n):
                num = pivot * A[i][j] - aik * A[k][j]
                if num % prev != 0:
                    die("Bareiss division was not exact")
                val = num // prev
                A[i][j] = val
                A[j][i] = val
        prev = pivot
    return True


def pencil_status(Q):
    M = directed_integer(Q)
    if bareiss_pd(M):
        return "PASS"
    return "UNRESOLVED"


def exp_budget(beta, P):
    p2 = 1 + 2 * beta + 2 * beta * beta
    base = (p2 ** 9) * ((1 + beta) ** 6)
    target = Fraction(21, 20) ** 2 * (base ** P)
    x = 24 * beta * P
    if x == 0:
        if Fraction(1) <= target:
            return "PASS"
        if Fraction(1) > target:
            return "FAIL"
        return "UNRESOLVED"
    term = Fraction(1)
    s = Fraction(1)
    n = 0
    while n < 20000:
        if n >= 0 and (n + 1) > x:
            nxt = term * x / (n + 1)
            r2 = x / (n + 2)
            upper = s + nxt / (1 - r2)
            lower = s
            if upper <= target:
                return "PASS"
            if lower > target:
                return "FAIL"
        n += 1
        term = term * x / n
        s += term
    return "UNRESOLVED"


def check_haar(S, C, labels, norm2, A_list):
    for i in range(NSTATE):
        if S[i][i] != norm2[i]:
            die("Haar: S diagonal does not match supplied norms")
        for j in range(NSTATE):
            if i != j and S[i][j] != 0:
                die("Haar: S is not diagonal at beta 0")
    survivors = [i for i in range(NSTATE) if labels[i] == "000000"]
    if survivors != [0]:
        die("Haar: surviving constant is not the unique zero-label state 0")
    if C[0] != 1 / norm2[0]:
        die("Haar: constant C entry mismatch")
    for i in range(1, NSTATE):
        if C[i] != 0:
            die("Haar: nonconstant C entry survived")
    for A in A_list:
        nz = False
        for i in range(NSTATE):
            for j in range(NSTATE):
                if A.n[i][j] != 0:
                    if i != 0 or j != 0:
                        die("Haar: A is not rank-one on the constant")
                    nz = True
        if not nz:
            die("Haar: A vanished")


def identities_ok(S, A_cache, c, P, t, Z):
    if Z == 0:
        return False
    m = frac_mat_vec(S, c[P - t])
    m = [x / Z for x in m]
    if dot(m, c[t]) != 1:
        return False
    for j in (1, 2):
        lhs = rmat_vec(A_cache[j], m)
        rhs = [x / Z for x in c[P - t + j]]
        if lhs != rhs:
            return False
        sc = frac_mat_vec(S, c[t - j])
        lhs2 = rmat_vec(A_cache[j], sc)
        if lhs2 != c[t]:
            return False
    return True


def needed_ells(P, t):
    return sorted(
        set(
            [
                P,
                P - t,
                t,
                P - t + 1,
                P - t + 2,
                t - 1,
                t - 2,
                P - t,
                t,
            ]
        )
    )


def main():
    if len(sys.argv) != 4:
        die("usage: features.csv states.csv gram.csv")
    terms, L = load_features(sys.argv[1])
    labels, norm2 = load_states(sys.argv[2])
    grams = load_gram(sys.argv[3])

    pins = list(PINS_SIGNS) + ["generic"]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "beta",
            "P",
            "pin",
            "q0",
            "deltaG_upper",
            "delta1_upper",
            "delta2_upper",
            "constant",
            "pencil",
            "H_budget",
        ]
    )

    nrec = 0
    for beta in BETAS:
        S = grams[beta]
        Cdiag = build_C(beta, labels, norm2)
        cden = 1
        cnum = [0] * NSTATE
        for x in Cdiag:
            cden = lcm(cden, x.denominator)
        for i in range(NSTATE):
            cnum[i] = Cdiag[i].numerator * (cden // Cdiag[i].denominator)
        SR = rmat_from_frac(S)
        A_cache = {1: rmat_diag_from_frac(Cdiag)}
        if not A_cache[1].is_symmetric():
            die("A_1 not symmetric")
        max_l = 18
        SC_right_nums = cnum
        SC_right_den = cden
        for ell in range(2, max_l + 1):
            tmp = rmat_mul(A_cache[ell - 1], SR)
            A_cache[ell] = rmat_mul_diag_right(tmp, SC_right_nums, SC_right_den)
            if not A_cache[ell].is_symmetric():
                die("A_l not symmetric")
        if beta == 0:
            check_haar(S, Cdiag, labels, norm2, [A_cache[ell] for ell in range(1, max_l + 1)])
        SAS2 = mat_S_A_S(S, A_cache[2])
        SAS4 = mat_S_A_S(S, A_cache[4])

        h_cache = {P: exp_budget(beta, P) for P in PS}

        for P in PS:
            t = P // 3
            H = h_cache[P]
            for pin in pins:
                bquat = pin_quat(pin)
                F = eval_F(terms, bquat)
                h = h_of(beta, bquat)
                c = {0: None}
                max_need = P
                for ell in range(1, max_need + 1):
                    v = rmat_vec(A_cache[ell], F)
                    c[ell] = [h * x for x in v]
                Z = h * dot(F, c[P])
                const = "PASS" if identities_ok(S, A_cache, c, P, t, Z) else "FAIL"

                eps = {}
                for ell in (P - t, t, t - 1, P - t + 1, t - 2, P - t + 2):
                    eps[ell] = epsilon_of(c[ell], L)

                packG = ratio_pack(c[P - t], c[t], F, eps[P - t], eps[t])
                pack1 = ratio_pack(c[t - 1], c[P - t + 1], F, eps[t - 1], eps[P - t + 1])
                pack2 = ratio_pack(c[t - 2], c[P - t + 2], F, eps[t - 2], eps[P - t + 2])
                valid = packG is not None and pack1 is not None and pack2 is not None
                if valid:
                    rG, dG = packG
                    r1, d1 = pack1
                    r2, d2 = pack2
                    dGs = ceil_12_str(dG)
                    d1s = ceil_12_str(d1)
                    d2s = ceil_12_str(d2)
                else:
                    dGs = d1s = d2s = ""

                for q0 in Q0S:
                    if valid:
                        Q = build_Q(S, SAS2, SAS4, q0, rG, r1, r2, dG, d1, d2)
                        penc = pencil_status(Q)
                    else:
                        penc = "UNRESOLVED"
                    writer.writerow(
                        [
                            canon_frac(beta),
                            str(P),
                            pin,
                            canon_frac(q0),
                            dGs,
                            d1s,
                            d2s,
                            const,
                            penc,
                            H,
                        ]
                    )
                    nrec += 1
    if nrec != 108:
        die("expected 108 records")


if __name__ == "__main__":
    main()
