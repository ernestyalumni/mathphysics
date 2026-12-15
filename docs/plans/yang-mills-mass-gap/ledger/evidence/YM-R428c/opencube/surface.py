#!/usr/bin/env python3
# Exact Gram matrix G and form matrix H = <f_i, 2K f_j> for the 43 functions
# f_{l,a} = S^l v_a (plus S^6) on a single open SU(2) cube with 6 faces.
#
# Identities used
# ---------------
# (1) Characters.  chi = chi_1 is the fundamental trace.  Clebsch-Gordan gives
#     chi_1 * chi_k = chi_{k+1} + chi_{k-1} (chi_{-1} = 0).  So
#     chi^n = sum_k c_k(n) chi_k with c_k(n) = C(n,j) - C(n,j-1), j = (n-k)/2,
#     and c_k(n) = 0 unless k <= n and k = n mod 2.
#
# (2) Sphere integral.  With 12 links, 8 vertices and 6 faces, a product of
#     class functions F_p(hol_p), F_p = sum_k c_{p,k} chi_k, integrates to
#     sum_k prod_p c_{p,k} / (k+1)^(n-2), with n = 6 faces, so (k+1)^4.
#     Convolving two faces gives the coefficient c c'/(k+1).  That is the
#     n -> n-1 step, and it leaves a sphere with 5 faces and (k+1)^3.
#
# (3) Moments.  S^m prod chi_p^{w_p} = sum_e m!/prod e_p! prod chi_p^{e_p+w_p}.
#     For each k the faces contribute exponential generating series
#     P_{p,k}(x) = sum_e c_k(e+w_p) x^e/e!.  The multinomial sum is
#     m! [x^m] prod_p P_{p,k}.  In integer form, the product of exponential
#     series is the binomial convolution (a*b)_n = sum_j C(n,j) a_j b_{n-j}.
#     Everything stays integer until the final division by (k+1)^4.
#
# (4) Laplacian.  -Delta chi_a = 12 chi_a, because each of the 4 links of the
#     face has eigenvalue k(k+2) = 3.  For F(chi_0..chi_5),
#       2K F = -sum_links Delta F
#            = sum_p 12 chi_p F_p - sum_{p,q} F_pq Gamma_pq,
#     where Gamma_pq = sum_links grad chi_p . grad chi_q.
#     Same face: per link |grad chi|^2 = 4 sin^2(theta) = 4 - chi^2, with
#     4 links, so Gamma_pp = 4(4 - chi_p^2).
#     Opposite faces share no link, so Gamma = 0.
#     Adjacent faces share exactly one link U.  Take faces A U and U^-1 B and
#     the orthonormal left-invariant fields D_i f(U) = d/dt f(U e^{i t sigma_i}).
#     Then D_i tr(AU) = i tr(AU s_i) and D_i tr(U^-1 B) = -i tr(s_i U^-1 B).
#     Fierz: sum_i s_i^{ab} s_i^{cd} = 2 d^{ad} d^{bc} - d^{ab} d^{cd}, so
#       Gamma_pq = 2 tr(AU U^-1 B) - tr(AU) tr(U^-1 B)
#                = 2 Pi_pq - chi_p chi_q,
#     where Pi_pq = tr(AB) is the character of the 6-edge perimeter of the
#     two faces.
#
# (5) Perimeter insertion.  The two faces merge to one face with coefficients
#     Q_k = c_{a,k} c_{b,k}/(k+1).  Multiplying by chi_1 gives
#     R_m = Q_{m-1} + Q_{m+1}.  The result is then integrated on the 5-face
#     sphere, sum_m R_m prod_{rest} c_{p,m}/(m+1)^3.
#
# (6) Derivatives of F = S^l v with v = 1 or chi_c, S_p = 1:
#       F_p  = l S^{l-1} v + S^l d_{pc}
#       F_pq = l(l-1) S^{l-2} v + l S^{l-1}(d_pc + d_qc).
#     Terms whose coefficient is zero are skipped, so no negative S powers occur.
from fractions import Fraction
from math import comb

NF = 6
OPP = {0: 1, 1: 0, 2: 3, 3: 2, 4: 5, 5: 4}
ADJ = [(p, q) for p in range(NF) for q in range(p + 1, NF) if OPP[p] != q]
MAXN = 40
CB = [[comb(n, j) for j in range(n + 1)] for n in range(MAXN)]

_c = {}
def cfun(k, n):
    key = (k, n)
    r = _c.get(key)
    if r is None:
        if k > n or (n - k) % 2:
            r = 0
        else:
            j = (n - k) // 2
            r = comb(n, j) - (comb(n, j - 1) if j >= 1 else 0)
        _c[key] = r
    return r

_s = {}
def seq(k, wp, m):
    key = (k, wp, m)
    r = _s.get(key)
    if r is None:
        r = [cfun(k, e + wp) for e in range(m + 1)]
        _s[key] = r
    return r

def conv(a, b, m):
    return [sum(CB[n][j] * a[j] * b[n - j] for j in range(n + 1)) for n in range(m + 1)]

def prod_seq(lst, m):
    r = lst[0]
    for s in lst[1:]:
        r = conv(r, s, m)
    return r

_mom = {}
def moment(m, w, pair):
    key = (m, w, pair)
    r = _mom.get(key)
    if r is not None:
        return r
    D = m + sum(w)
    total = Fraction(0)
    if pair is None:
        for k in range(D + 1):
            if sum(max(0, k - w[p]) for p in range(NF)) > m:
                continue
            ss = [seq(k, w[p], m) for p in range(NF)]
            if any(not any(s) for s in ss):
                continue
            pr = prod_seq(ss, m)
            if pr[m]:
                total += Fraction(pr[m], (k + 1) ** 4)
    else:
        a, b = pair
        rest = [p for p in range(NF) if p != a and p != b]
        Ncache = {}
        def N(j):
            if j < 0:
                return [0] * (m + 1)
            r2 = Ncache.get(j)
            if r2 is None:
                r2 = conv(seq(j, w[a], m), seq(j, w[b], m), m)
                Ncache[j] = r2
            return r2
        for mm in range(D + 3):
            lb = sum(max(0, mm - w[p]) for p in rest) \
                + sum(max(0, mm - 1 - w[p]) for p in (a, b))
            if lb > m:
                continue
            rs = [seq(mm, w[p], m) for p in rest]
            if any(not any(s) for s in rs):
                continue
            rp = prod_seq(rs, m)
            if mm == 0:
                num = N(1)
                den = 2
            else:
                n1, n2 = N(mm - 1), N(mm + 1)
                num = [n1[e] * (mm + 2) + n2[e] * mm for e in range(m + 1)]
                den = mm * (mm + 2)
            co = sum(CB[m][j] * num[j] * rp[m - j] for j in range(m + 1))
            if co:
                total += Fraction(co, den * (mm + 1) ** 3)
    _mom[key] = total
    return total

def unit(c, mult=1):
    w = [0] * NF
    if c is not None:
        w[c] = mult
    return tuple(w)

def addw(*ws):
    return tuple(sum(x) for x in zip(*ws))

ZERO = unit(None)

def twoK_terms(l, c):
    """2K (S^l v_c) as a list of (coef, S-power, w-vector, pair)."""
    t = []
    v = unit(c)
    hasc = c is not None
    ca = 12 * (l + (1 if hasc else 0))
    if ca:
        t.append((ca, l, v, None))
    if l >= 2:
        for p in range(NF):
            t.append((-16 * l * (l - 1), l - 2, v, None))
            t.append((4 * l * (l - 1), l - 2, addw(v, unit(p, 2)), None))
    if hasc and l >= 1:
        t.append((-32 * l, l - 1, ZERO, None))
        t.append((8 * l, l - 1, unit(c, 2), None))
    for (p, q) in ADJ:
        epq = addw(unit(p), unit(q))
        if l >= 2:
            cf = l * (l - 1)
            t.append((-4 * cf, l - 2, v, (p, q)))
            t.append((2 * cf, l - 2, addw(v, epq), None))
        if hasc and l >= 1:
            d = (1 if p == c else 0) + (1 if q == c else 0)
            if d:
                t.append((-4 * l * d, l - 1, ZERO, (p, q)))
                t.append((2 * l * d, l - 1, epq, None))
    return t

cols = [(l, None if a == 0 else a - 1) for l in range(6) for a in range(7)]
cols.append((6, None))

terms = [twoK_terms(l, c) for (l, c) in cols]

out = []
n = len(cols)
for i in range(n):
    li, ci = cols[i]
    vi = unit(ci)
    for j in range(i, n):
        lj, cj = cols[j]
        G = moment(li + lj, addw(vi, unit(cj)), None)
        H = Fraction(0)
        for (cf, mS, w, pr) in terms[j]:
            H += cf * moment(li + mS, addw(vi, w), pr)
        out.append("%d %d %d %d %d %d" % (i, j, G.numerator, G.denominator,
                                          H.numerator, H.denominator))
print("\n".join(out))
