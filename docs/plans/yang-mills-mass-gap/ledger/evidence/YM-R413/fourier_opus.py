#!/usr/bin/env python3
"""
YM-R413 independent Fourier-character oracle (exact integers, no device code).

Model, as frozen in the protocol:
  - Anisotropic periodic Z2 Wilson slice, spatial shape (Lx,Ly,Lz) = (1,2,2).
  - Sites indexed by (y,z) as site = y + 2*z; link bit = 3*site + axis, axes x,y,z.
  - Length-one x links are self-links; length-two y,z directions carry parallel
    bonds with full multiplicity.
  - Twelve indexed spatial plaquettes (site-major, planes xy,xz,yz); each mask is
    the XOR of its four indexed links, so a repeated link cancels. Repeated masks
    keep full multiplicity. A plaquette is negative when config & mask has odd
    parity.
  - Raw spatial factor S(c) = prod_p (a_s if negative else b_s).
  - Raw temporal kernel T(c,c') = prod_links (a_t if the link flips else b_t).
  - Raw transfer A = S T. Haar probability on the links gives
    D^n Z_n = tr(P A^n), with D = 2^12 (b_s b_t)^12 and P the Gauss projector.
  - Gauss generators: nonroot sites 1,2,3. Root site 0 is omitted.
    Center flips across the x,y,z seams are sector bits 0,1,2.

Oracle, as an independent reduction that never builds the gauge orbit matrix:
  - Walsh characters chi_m(c) = (-1)^{m.c} diagonalize T.
    The eigenvalue is lam(m) = (b_t+a_t)^{12-|m|} (b_t-a_t)^{|m|}.
  - Gauss law: m.g = 0 for every gauge generator g.
    Flux sector bit j = parity(m . center_j).
  - Spatial factor through the plaquette subset expansion:
    2^12 S(c) = sum_{P subset plaq} (b_s+a_s)^{12-|P|} (b_s-a_s)^{|P|} chi_{XOR P}(c),
    so G(d) = 2^12 * Shat(d).
  - Sector matrix in the character basis: F_k(m,m') = Shat(m^m') lam(m').
    The sector trace is tr(F_k^n) = 2^{-12n} tr((G lam)^n). The division is
    checked to be exact.

Cross-checks:
  - Fourier inversion of G against S(c) for every configuration.
  - Periods 1 and 2 are recomputed independently in configuration space with
    trace identities over the 64-element gauge x center group. The period-2
    identity uses the plaquette-pattern autocorrelation of S, not an orbit matrix.
  - Representation-scaling invariance: doubling (a,b) multiplies the raw n-step
    trace by 2^{24n}, so Z_n is unchanged.
  - The modulus product, pairwise coprimality, the row-sum bound, and CRT
    round trips.
  - Protocol predictions: at v=1 there is a single nonzero neutral eigenvalue.
    At v=0 the sector traces are equal. At u=1, v=1/2:
    Z1 = 353/2048 and Z2 = 885100625/2^39.
  - Negative controls must be rejected: a missing sector, a changed residue,
    and a dropped plaquette multiplicity.

Stdout: CSV integer rows case,modulus,sector,Z1residue,Z2residue,Z4residue.
Stderr: the recorded Z4/Z2^2 for each fixture, plus check summaries.
Nothing here is a physical SU(2) seed.
"""
import sys
from fractions import Fraction
from operator import mul
from math import gcd
from collections import Counter

MODULI = (167772161, 469762049, 754974721, 998244353, 1000000007,
          1000000009, 1004535809, 1224736769, 2013265921)
FIXTURES = (
    (Fraction(1), Fraction(1)),
    (Fraction(1), Fraction(1, 2)),
    (Fraction(3, 4), Fraction(0)),
    (Fraction(1, 2), Fraction(1, 4)),
    (Fraction(1, 4), Fraction(3, 4)),
    (Fraction(3, 4), Fraction(1, 2)),
    (Fraction(1, 2), Fraction(1)),
)
PERIODS = (1, 2, 4)
SHAPE = (1, 2, 2)
NAXES = 3
NSITES = SHAPE[0] * SHAPE[1] * SHAPE[2]
NLINKS = NAXES * NSITES
NCONF = 1 << NLINKS
NSECT = 1 << NAXES


def popcount(x):
    return bin(x).count("1")


def parity(x):
    return popcount(x) & 1


POPC = [popcount(i) for i in range(NCONF)]


def coords(s):
    return (0, s % SHAPE[1], s // SHAPE[1])


def site_of(c):
    return (c[1] % SHAPE[1]) + SHAPE[1] * (c[2] % SHAPE[2])


def shift(s, axis):
    c = list(coords(s))
    c[axis] += 1
    return site_of(c)


def link_bit(s, axis):
    return 1 << (NAXES * s + axis)


def gf2_rank(vectors):
    piv = {}
    for v in vectors:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                break
    return len(piv)


def build_plaquettes():
    plaq = []
    for s in range(NSITES):
        for mu, nu in ((0, 1), (0, 2), (1, 2)):
            m = (link_bit(s, mu) ^ link_bit(shift(s, mu), nu)
                 ^ link_bit(shift(s, nu), mu) ^ link_bit(s, nu))
            plaq.append(m)
    return plaq


def gauge_mask(r):
    m = 0
    for s in range(NSITES):
        for a in range(NAXES):
            if s == r:
                m ^= link_bit(s, a)
            if shift(s, a) == r:
                m ^= link_bit(s, a)
    return m


def center_mask(axis):
    m = 0
    for s in range(NSITES):
        if coords(s)[axis] == SHAPE[axis] - 1:
            m ^= link_bit(s, axis)
    return m


assert SHAPE[0] == 1 and NSITES == 4 and NLINKS == 12
PLAQ = build_plaquettes()
NPLAQ = len(PLAQ)
GAUGE = [gauge_mask(r) for r in range(1, NSITES)]
ROOT = gauge_mask(0)
CENTER = [center_mask(a) for a in range(NAXES)]


def xor_bits(masks, sel):
    m = 0
    for j, g in enumerate(masks):
        if (sel >> j) & 1:
            m ^= g
    return m


HGROUP = []
for _gi in range(1 << len(GAUGE)):
    for _ci in range(NSECT):
        HGROUP.append((xor_bits(GAUGE, _gi) ^ xor_bits(CENTER, _ci), _ci))

SECTOR_CHARS = [[] for _ in range(NSECT)]
for _m in range(NCONF):
    if any(parity(_m & g) for g in GAUGE):
        continue
    _k = 0
    for _j in range(NAXES):
        _k |= parity(_m & CENTER[_j]) << _j
    SECTOR_CHARS[_k].append(_m)
NEUTRAL = set(SECTOR_CHARS[0])

PAT = []
for _c in range(NCONF):
    _q = 0
    for _i in range(NPLAQ):
        _q |= parity(_c & PLAQ[_i]) << _i
    PAT.append(_q)
_patcount = Counter(PAT)
IMAGE = sorted(_patcount)
MULT = NCONF // len(IMAGE)


def static_checks():
    assert len(PLAQ) == 12, "twelve indexed plaquettes required"
    assert all(PLAQ), "no plaquette mask may vanish"
    mult = Counter(PLAQ)
    assert len(mult) == 8 and sorted(mult.values()) == [1, 1, 1, 1, 2, 2, 2, 2], \
        "plaquette multiplicities changed"
    assert ROOT == GAUGE[0] ^ GAUGE[1] ^ GAUGE[2], "root generator must be redundant"
    for s in range(NSITES):
        assert gauge_mask(s) & sum(link_bit(t, 0) for t in range(NSITES)) == 0, \
            "self-links must be gauge inert"
    assert all(popcount(g) == 4 for g in GAUGE)
    assert gf2_rank(GAUGE) == 3
    assert gf2_rank(GAUGE + CENTER) == 6
    assert NCONF >> gf2_rank(GAUGE) == 512, "512 gauge orbits predicted"
    assert len(set(h for h, _ in HGROUP)) == 64, "gauge x center must act freely"
    assert sum(len(x) for x in SECTOR_CHARS) == 512
    assert all(len(x) == 64 for x in SECTOR_CHARS), "64 basis vectors per sector"
    for p in PLAQ:
        assert all(parity(p & g) == 0 for g in GAUGE + [ROOT]), "plaquette not gauge invariant"
        assert all(parity(p & c) == 0 for c in CENTER), "plaquette not center invariant"
        assert p in NEUTRAL
    assert all(v == MULT for v in _patcount.values())
    img = set(IMAGE)
    for a in IMAGE:
        for b in IMAGE:
            assert (a ^ b) in img, "plaquette pattern image must be a subspace"
    for a, b in zip(MODULI, MODULI[1:]):
        assert a < b
    for i in range(len(MODULI)):
        for j in range(i + 1, len(MODULI)):
            assert gcd(MODULI[i], MODULI[j]) == 1, "moduli must be pairwise coprime"
    prod = 1
    for p in MODULI:
        prod *= p
    assert prod > 512 * (28 ** 12) ** 4, "modulus product below reconstruction bound"
    return prod


def subset_counts(pmasks):
    n = len(pmasks)
    sub = [0] * (1 << n)
    cnt = {0: [0] * (n + 1)}
    cnt[0][0] = 1
    for i in range(1, 1 << n):
        low = i & -i
        sub[i] = sub[i ^ low] ^ pmasks[low.bit_length() - 1]
        row = cnt.get(sub[i])
        if row is None:
            row = [0] * (n + 1)
            cnt[sub[i]] = row
        row[popcount(i)] += 1
    assert sum(sum(r) for r in cnt.values()) == 1 << n
    return cnt


def fourier_coefficients(pmasks, cnt, a_s, b_s):
    n = len(pmasks)
    p, q = b_s + a_s, b_s - a_s
    ppow = [p ** (n - k) for k in range(n + 1)]
    qpow = [q ** k for k in range(n + 1)]
    G = {}
    for d, row in cnt.items():
        val = 0
        for k, c in enumerate(row):
            if c:
                val += c * ppow[k] * qpow[k]
        if val:
            G[d] = val
    return G


def fourier_oracle(pmasks, cnt, a_s, b_s, a_t, b_t):
    npl = len(pmasks)
    G = fourier_coefficients(pmasks, cnt, a_s, b_s)
    for d in G:
        assert d in NEUTRAL, "spatial Fourier support must be Gauss/center neutral"
    tp, tm = b_t + a_t, b_t - a_t
    lam = [tp ** (NLINKS - POPC[m]) * tm ** POPC[m] for m in range(NCONF)]
    scale = 1 << npl
    out = []
    for k in range(NSECT):
        ms = SECTOR_CHARS[k]
        n = len(ms)
        B = [[G.get(mi ^ mj, 0) * lam[mj] for mj in ms] for mi in ms]
        colsB = list(zip(*B))
        B2 = [[sum(map(mul, row, col)) for col in colsB] for row in B]
        colsB2 = list(zip(*B2))
        raw = (sum(B[i][i] for i in range(n)),
               sum(B2[i][i] for i in range(n)),
               sum(sum(map(mul, B2[i], colsB2[i])) for i in range(n)))
        tr = []
        for t, per in zip(raw, PERIODS):
            den = scale ** per
            if t % den:
                raise AssertionError("Fourier trace not divisible by 2^(%d*%d)" % (npl, per))
            tr.append(t // den)
        out.append(tuple(tr))
    return out, G


def raw_spatial(c, a_s, b_s):
    v = 1
    for p in PLAQ:
        v *= a_s if parity(c & p) else b_s
    return v


def check_fourier_inversion(G, a_s, b_s):
    items = list(G.items())
    scale = 1 << NPLAQ
    for c in range(NCONF):
        acc = 0
        for d, g in items:
            acc += -g if parity(d & c) else g
        assert acc == scale * raw_spatial(c, a_s, b_s), "Fourier inversion failed"


def direct_oracle(a_s, b_s, a_t, b_t):
    Spat = {}
    for q in IMAGE:
        v = 1
        for i in range(NPLAQ):
            v *= a_s if (q >> i) & 1 else b_s
        Spat[q] = v
    Ssum = MULT * sum(Spat.values())
    w = [b_t ** (NLINKS - POPC[e]) * a_t ** POPC[e] for e in range(NCONF)]
    RS = {pp: MULT * sum(Spat[qq] * Spat[qq ^ pp] for qq in IMAGE) for pp in IMAGE}
    Y = [w[e] * RS[PAT[e]] for e in range(NCONF)]
    X2 = {}
    for h, _ in HGROUP:
        X2[h] = sum(map(mul, Y, [w[e ^ h] for e in range(NCONF)]))
    out = []
    for k in range(NSECT):
        s1 = 0
        s2 = 0
        for h, ci in HGROUP:
            if parity(k & ci):
                s1 -= w[h]
                s2 -= X2[h]
            else:
                s1 += w[h]
                s2 += X2[h]
        t1 = Ssum * s1
        assert t1 % 64 == 0 and s2 % 64 == 0, "direct trace not divisible by |G x C|"
        out.append((t1 // 64, s2 // 64))
    return out


def crt(residues, prod):
    x = 0
    for r, m in zip(residues, MODULI):
        Mi = prod // m
        x += r * Mi * pow(Mi, -1, m)
    return x % prod


def build_rows(exact):
    rows = []
    for case, sect in enumerate(exact):
        for p in MODULI:
            for k in range(NSECT):
                t1, t2, t4 = sect[k]
                rows.append((case, p, k, t1 % p, t2 % p, t4 % p))
    return rows


def validate(rows, exact, prod):
    if len(rows) != len(exact) * len(MODULI) * NSECT:
        return False
    res = {}
    i = 0
    for case in range(len(exact)):
        for p in MODULI:
            for k in range(NSECT):
                r = rows[i]
                i += 1
                if len(r) != 6 or tuple(r[:3]) != (case, p, k):
                    return False
                if any(not (0 <= x < p) for x in r[3:]):
                    return False
                res.setdefault((case, k), []).append(r[3:])
    for case in range(len(exact)):
        for k in range(NSECT):
            lst = res.get((case, k))
            if lst is None or len(lst) != len(MODULI):
                return False
            for j in range(len(PERIODS)):
                if crt([lst[mi][j] for mi in range(len(MODULI))], prod) != exact[case][k][j]:
                    return False
    return True


def main():
    prod = static_checks()
    log = sys.stderr
    log.write("modulus product = %d > 512*(28^12)^4 : verified\n" % prod)
    cnt_full = subset_counts(PLAQ)
    exact = []
    for case, (u, v) in enumerate(FIXTURES):
        assert 0 <= u <= 1 and 0 <= v <= 1
        a_s, b_s = u.numerator, u.denominator
        a_t, b_t = v.numerator, v.denominator
        D = (1 << 12) * (b_s * b_t) ** 12
        R = b_s ** 12 * (b_t + a_t) ** 12
        assert R <= 28 ** 12, "row-sum bound exceeds the frozen 28^12"

        traces, G = fourier_oracle(PLAQ, cnt_full, a_s, b_s, a_t, b_t)
        check_fourier_inversion(G, a_s, b_s)

        direct = direct_oracle(a_s, b_s, a_t, b_t)
        for k in range(NSECT):
            assert traces[k][0] == direct[k][0], "period-1 mismatch, case %d sector %d" % (case, k)
            assert traces[k][1] == direct[k][1], "period-2 mismatch, case %d sector %d" % (case, k)

        for k in range(NSECT):
            t1, t2, t4 = traces[k]
            for t, per in zip((t1, t2, t4), PERIODS):
                assert 0 <= t <= 64 * R ** per, "sector trace outside bound"
                assert t < prod, "trace outside reconstruction interval"
            assert 64 * t2 >= t1 * t1 and 64 * t4 >= t2 * t2, "PSD spectrum violated"
        T = [sum(traces[k][j] for k in range(NSECT)) for j in range(3)]
        for t, per in zip(T, PERIODS):
            assert 0 < t <= 512 * R ** per

        if v == 1:
            for k in range(1, NSECT):
                assert traces[k] == (0, 0, 0), "v=1: charged sector must vanish"
            t1, t2, t4 = traces[0]
            assert t1 > 0 and t2 == t1 ** 2 and t4 == t1 ** 4, \
                "v=1: single nonzero neutral eigenvalue violated"
        if v == 0:
            assert all(traces[k] == traces[0] for k in range(NSECT)), \
                "v=0: sector traces must be equal"
        if u == 1 and v == Fraction(1, 2):
            assert Fraction(T[0], D) == Fraction(353, 2048), "Z1 prediction failed"
            assert Fraction(T[1], D ** 2) == Fraction(885100625, 1 << 39), "Z2 prediction failed"

        dbl = direct_oracle(2 * a_s, 2 * b_s, 2 * a_t, 2 * b_t)
        for k in range(NSECT):
            assert dbl[k][0] == traces[k][0] << 24, "scaling check failed (n=1)"
            assert dbl[k][1] == traces[k][1] << 48, "scaling check failed (n=2)"
        D2 = (1 << 12) * (4 * b_s * b_t) ** 12
        assert Fraction(sum(x[0] for x in dbl), D2) == Fraction(T[0], D)

        ratio = Fraction(T[2], T[1] * T[1])
        log.write("case %d u=%s v=%s D=%d Z1=%s Z4/Z2^2=%s (~%.15g)\n"
                  % (case, u, v, D, Fraction(T[0], D), ratio, float(ratio)))
        exact.append(traces)

    rows = build_rows(exact)
    assert validate(rows, exact, prod), "oracle rows failed self-validation"

    bad = [r for r in rows if not (r[0] == 0 and r[1] == MODULI[0] and r[2] == 5)]
    assert not validate(bad, exact, prod), "missing sector not rejected"
    bad = list(rows)
    r = bad[3]
    bad[3] = (r[0], r[1], 6, r[3], r[4], r[5])
    assert not validate(bad, exact, prod), "relabelled sector not rejected"
    bad = list(rows)
    r = bad[17]
    bad[17] = (r[0], r[1], r[2], r[3], (r[4] + 1) % r[1], r[5])
    assert not validate(bad, exact, prod), "changed residue not rejected"

    dedup = list(dict.fromkeys(PLAQ))
    assert len(dedup) == 8
    cnt_dd = subset_counts(dedup)
    u, v = FIXTURES[2]
    dd, _ = fourier_oracle(dedup, cnt_dd, u.numerator, u.denominator, v.numerator, v.denominator)
    assert dd != exact[2], "dropped multiplicity indistinguishable"
    bad_exact = list(exact)
    bad_exact[2] = dd
    assert not validate(build_rows(bad_exact), exact, prod), "dropped multiplicity not rejected"

    log.write("all checks passed: %d rows\n" % len(rows))
    sys.stdout.write("\n".join(",".join(str(x) for x in row) for row in rows) + "\n")


main()
