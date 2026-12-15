import sys
from math import gcd
from mpmath import mp, mpf, matrix, cholesky, eigsy, cos, pi, floor, ceil

mp.dps = 90
QS = (10, 4, 3, 2)
LS = (4, 8, 16, 32, 64)
NS = (-2, -4, -6, 1, 2, 3, 4, 5)
SCALE = mpf(10) ** 14


def die(msg):
    raise SystemExit("error: " + msg)


def crt(primes, residues):
    x = 0
    M = 1
    for p, r in zip(primes, residues):
        if gcd(M, p) != 1:
            die("moduli not pairwise coprime")
        t = ((r - x) * pow(M, -1, p)) % p
        x += M * t
        M *= p
    return x, M


def norm(val, den):
    with mp.workdps(130):
        r = mpf(val) / mpf(den)
    return +r


def fl(t):
    return int(floor(t * SCALE))


def ce(t):
    return int(ceil(t * SCALE))


def main():
    if len(sys.argv) != 2:
        die("usage: script input_file")
    rows = {}
    with open(sys.argv[1], "r") as f:
        for ln, line in enumerate(f, 1):
            s = line.split()
            if not s:
                continue
            if len(s) < 5:
                die("line %d too short" % ln)
            try:
                nums = [int(t) for t in s]
            except ValueError:
                die("line %d non-integer token" % ln)
            q, p, n, L = nums[:4]
            vals = nums[4:]
            if any(x < 0 for x in nums[4:]) or p < 2:
                die("line %d negative or invalid input" % ln)
            if q not in QS or L not in LS or n not in NS:
                die("line %d unexpected key" % ln)
            exp = 1 if n < 0 else L // 2 + 2
            if len(vals) != exp:
                die("line %d expected %d values, got %d" % (ln, exp, len(vals)))
            rows.setdefault((q, n, L), []).append((p, vals))

    rec = {}
    for q in QS:
        for L in LS:
            for n in NS:
                key = (q, n, L)
                if key not in rows:
                    die("missing key %s" % (key,))
                lst = rows[key]
                primes = [p for p, _ in lst]
                if len(set(primes)) != len(primes):
                    die("duplicate primes for key %s" % (key,))
                c = 5 * q * q
                bound = 4 * (4 * c) ** (abs(n) * L)
                ncols = len(lst[0][1])
                out = []
                M = 1
                for col in range(ncols):
                    res = [v[col] % p for p, v in lst]
                    x, M = crt(primes, res)
                    if M <= bound:
                        die("modulus product too small for key %s" % (key,))
                    if x > bound:
                        die("reconstructed value exceeds bound for key %s" % (key,))
                    out.append(x)
                rec[key] = out
                print("raw %d %d %d %s" % (q, n, L, " ".join(str(x) for x in out)))

    methods = ("P0", "P1", "P2", "K1", "K2")
    for q in QS:
        c = 5 * q * q
        for L in LS:
            S = {}
            for p in (2, 4, 6):
                S[p] = norm(rec[(q, -p, L)][0], c ** (p * L))
                if S[p] <= 0:
                    die("nonpositive S_%d for q=%d L=%d" % (p, q, L))
            V = {}
            H = {}
            for n in range(1, 6):
                d = c ** (n * L)
                r = rec[(q, n, L)]
                V[n] = norm(r[0], d)
                H[n] = [norm(r[1 + i], d) for i in range(L // 2 + 1)]
            ks = [-1] + list(range(L // 2 + 1))
            vals = {mt: {} for mt in methods}
            for k in ks:
                m = [mpf(1)]
                for n in range(1, 6):
                    if k == -1:
                        m.append(V[n])
                    else:
                        tot = mpf(0)
                        for j in range(L):
                            tot += H[n][min(j, L - j)] * cos(2 * pi * k * j / L)
                        m.append(tot)
                for j in range(3):
                    if m[2 * j] == 0:
                        die("zero denominator in P%d q=%d L=%d k=%d" % (j, q, L, k))
                    vals["P%d" % j][k] = abs(m[2 * j + 1] / m[2 * j])
                for j in (1, 2):
                    A = matrix(j + 1, j + 1)
                    B = matrix(j + 1, j + 1)
                    for a in range(j + 1):
                        for b in range(j + 1):
                            A[a, b] = m[a + b]
                            B[a, b] = m[a + b + 1]
                    try:
                        Lc = cholesky(A)
                    except ValueError:
                        die("A not positive definite q=%d L=%d k=%d j=%d" % (q, L, k, j))
                    Li = Lc ** -1
                    C = Li * B * Li.T
                    C = (C + C.T) / 2
                    E = eigsy(C, eigvals_only=True)
                    top = max(E[i] for i in range(len(E)))
                    vals["K%d" % j][k] = abs(top)
            for mt in methods:
                for k in ks:
                    print("channel %d %d %s %d %d" % (q, L, mt, k, fl(vals[mt][k])))
            for mt in methods:
                vm = vals[mt]
                for p in (2, 4, 6):
                    Sp = S[p]
                    a = vm[-1]
                    b = max(vm[k] for k in ks if k >= 0)
                    x = a ** p / Sp
                    y = b ** p / Sp
                    zs = mpf(0)
                    for k in ks:
                        if k == -1:
                            mult = 1
                        elif k == 0 or k == L // 2:
                            mult = 3
                        else:
                            mult = 6
                        zs += vm[k] ** p * mult
                    z = zs / Sp
                    D = 1 - z
                    U = max(x + D, y + D / 3)
                    Vv = max(D, y + D / 3)
                    mx = max(x, y)
                    if U == 0 or mx == 0:
                        die("degenerate summary q=%d L=%d %s p=%d" % (q, L, mt, p))
                    lo = y / U
                    hi = min(mpf(1), Vv / mx)
                    deficit = 1 - (x / U) ** (96 // p)
                    print("summary %d %d %s %d %d %d %d %d %d %d %d" % (
                        q, L, mt, p, fl(x), fl(y), fl(z), ce(D), fl(lo), ce(hi), ce(deficit)))


main()
