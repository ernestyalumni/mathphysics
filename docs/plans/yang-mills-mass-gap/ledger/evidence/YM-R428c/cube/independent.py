import sys
from fractions import Fraction
from math import gcd, factorial

Q = 10 ** 45
Y = 10 ** 24


def fl(x):
    x = Fraction(x)
    return x.numerator // x.denominator


def ce(x):
    x = Fraction(x)
    return -((-x.numerator) // x.denominator)


def is_prime(n):
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def wht(v):
    v = list(v)
    h = 1
    while h < 8:
        for i in range(0, 8, 2 * h):
            for j in range(i, i + h):
                a, b = v[j], v[j + h]
                v[j] = a + b
                v[j + h] = a - b
        h *= 2
    return v


def read_rows(path, ncols):
    rows = []
    with open(path, "r") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            t = s.split()
            if len(t) != ncols:
                raise ValueError("bad column count in %s: %r" % (path, s))
            rows.append([int(x) for x in t])
    return rows


def crt(residues, primes):
    M = 1
    for p in primes:
        M *= p
    x = 0
    for r, p in zip(residues, primes):
        Mi = M // p
        x += r * Mi * pow(Mi % p, -1, p)
    return x % M, M


def main():
    errors = []
    meta_rows = read_rows(sys.argv[1], 9)
    res_rows = read_rows(sys.argv[2], 10)

    meta = {}
    for r in meta_rows:
        if r[0] in meta:
            errors.append("duplicate metadata id %d" % r[0])
            continue
        meta[r[0]] = r
    resid = {}
    for r in res_rows:
        resid.setdefault(r[0], []).append((r[1], r[2:]))

    for i in resid:
        if i not in meta:
            errors.append("residues for unknown id %d" % i)

    out = []
    valid = {}
    for i in sorted(meta):
        _, n, q, K, S, bound, a1, a_next, A = meta[i]
        recs = resid.get(i, [])
        ok = True
        if not recs:
            errors.append("id %d: no residues" % i)
            continue
        primes = [p for p, _ in recs]
        if len(set(primes)) != len(primes):
            errors.append("id %d: repeated prime" % i)
            continue
        if any(p < 3 or p % 2 == 0 or not is_prime(p) for p in primes):
            errors.append("id %d: non-odd-prime modulus" % i)
            continue
        M = 1
        for p in primes:
            M *= p
        if M <= bound:
            errors.append("id %d: modulus product not above bound" % i)
            continue
        if S <= 0 or bound < 0:
            errors.append("id %d: bad S or bound" % i)
            continue
        per_prime = []
        for p, T in recs:
            T = [t % p for t in T]
            inv8 = pow(8, -1, p)
            per_prime.append([x * inv8 % p for x in wht(T)])
        Z = []
        for f in range(8):
            z, _ = crt([pp[f] for pp in per_prime], primes)
            Z.append(z)
        if min(Z) < 0 or sum(Z) > bound:
            errors.append("id %d: Z out of range" % i)
            continue
        for p, T in recs:
            fw = [x % p for x in wht(Z)]
            if fw != [t % p for t in T]:
                ok = False
        if not ok:
            errors.append("id %d: transform verification failed" % i)
            continue
        out.append("rank %d %s" % (i, " ".join(str(z) for z in Z)))

        if n > 0:
            D = sum((k + 1) ** 2 for k in range(K + 1))
            r = Fraction(a_next + 1, Q)
            delta = 24 * (Fraction(A, Q) * r ** (q - 1)
                          + (D - 1) * (Fraction(1, S) + Fraction(q, Q)))
            L = Fraction(sum(Z), S ** 24)
            U = L / (1 - delta) if delta < 1 else None
            ustr = str(ce(Y * U)) if U is not None else "-1"
            out.append("trace %d %d %s %d %d %d" % (
                i, fl(Y * L), ustr, ce(Y * delta),
                fl(Y * Fraction(a1, Q) ** 2),
                ce(Y * Fraction(a1 + 1, Q) ** 2)))
            valid[i] = (n, q, K, L, U)

    index = {}
    for i, (n, q, K, L, U) in valid.items():
        index.setdefault((n, K, q), []).append(i)

    bounds = {}
    for d in (45, 80):
        x = Fraction(-1, d)
        lo = sum(x ** j / factorial(j) for j in range(10))
        hi = sum(x ** j / factorial(j) for j in range(11))
        bounds[d] = (lo, hi)

    for i in sorted(valid):
        n, q, K, L, U = valid[i]
        if q not in (2, 4, 6, 8) or K not in (5, 9):
            continue
        cand = index.get((n, K, 2 * q), [])
        if len(cand) != 1:
            errors.append("id %d: %d matching records at 2q" % (i, len(cand)))
            continue
        _, _, _, Lt, Ut = valid[cand[0]]
        l = Fraction(0)
        h = Fraction(1)
        if U is not None and Ut is not None and U != 0:
            l = Lt / (U * U)
            h = Fraction(1) if L == 0 else min(Fraction(1), Ut / (L * L))
        flags = []
        for d in (45, 80):
            lo, hi = bounds[d]
            if l > hi:
                flags.append(1)
            elif h < lo:
                flags.append(-1)
            else:
                flags.append(0)
        out.append("purity %d %d %d %d %d" % (
            i, fl(Y * l), ce(Y * h), flags[0], flags[1]))

    sys.stdout.write("\n".join(out) + ("\n" if out else ""))
    if errors:
        for e in errors:
            sys.stderr.write(e + "\n")
        sys.exit(1)


main()
