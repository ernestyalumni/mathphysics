"""L4d. Kimi via Pi interval reducer from L2c with mixed arguments."""
import sys
from pathlib import Path
from fractions import Fraction
from math import isqrt

H = 10**30
Q = 2**60
C = Q * H**2

BETA = tuple(map(Fraction, (
    "0.5", "0.75", "1", "1.25", "1.5", "1.75", "2", "2.25", "2.3898",
    "2.5", "2.75", "3", "3.1", "3.2", "3.3", "3.4", "3.5", "3.6",
    "3.7", "3.75", "3.8", "3.85", "3.9", "3.925", "3.95", "3.975", "4")))

_T_CACHE = {}


def ceil_div(n, d):
    return -((-n) // d)


def ceil_frac(x):
    return ceil_div(x.numerator, x.denominator)


def ceil_sqrt(n):
    r = isqrt(n)
    return r if r * r == n else r + 1


def ceil_sqrt_div(n, d):
    return ceil_div(ceil_sqrt(n), d)


def table_for(t):
    cached = _T_CACHE.get(t)
    if cached is not None:
        return cached

    tau = 6 * BETA[t]
    terms = [Fraction(1)]
    for ell in range(1, 202):
        terms.append(terms[-1] * tau / ell)

    total = sum(terms[:201], Fraction(0))
    total += terms[201] / (1 - tau / 202)

    T = [0] * 163
    partial = Fraction(0)
    for j in range(1, 163):
        partial += terms[j - 1]
        if j >= 2:
            T[j] = ceil_frac(H * (total - partial) / total)

    _T_CACHE[t] = (tau, T)
    return tau, T


def path_charge(values, grouped, bterms, tau, T):
    m = [0] * 81
    for k in range(1, 81):
        if grouped:
            first = ceil_sqrt_div(48 * values[k], 48 * Q)
        else:
            first = ceil_sqrt_div(values[k], Q)
        m[k] = min(H, first + bterms[k] + 2)

    total = 0
    for k in range(1, 81):
        mk = m[k]
        for ell in range(1, 81):
            total += mk * m[ell] * T[k + ell + 2]

    return (
        ceil_div(total, H * H)
        + ceil_frac(tau**2 * T[81] / 2)
    )


def main():
    output = []
    inner, exit_step, z_err = {
        "24": (200, 270, 25000),
        "28": (270, 380, 30000),
        "32": (400, 560, 40000),
    }[sys.argv[2]]

    for line in Path(sys.argv[1]).read_text().splitlines():
        if not line.strip():
            continue

        v = list(map(int, line.split()))
        index = v.pop(0)
        if len(v) != 180:
            raise ValueError("expected 180 fields")

        t, d, J, N, B2, Y, P = v[:7]
        R = v[7:12]
        a, p, q, f, o, r = v[12:18]
        F = v[18:99]
        O = v[99:180]

        enum = ceil_sqrt_div(z_err**2 * B2, Q) + 4
        ed = ceil_div(Y, H)

        bterms = [0] * 81
        for k in range(1, 81):
            bterms[k] = ceil_sqrt_div((inner * k + exit_step)**2 * B2, Q)

        tau, T = table_for(t)
        epath = path_charge(O, True, bterms, tau, T)
        eungrouped = path_charge(F, False, bterms, tau, T)

        L0 = max(R)
        y = f + o + 4 * r
        discriminant = (a - y)**2 + 6 * (p + q)**2
        root = ceil_sqrt(H * H * discriminant)

        la = (H * (a + y) - root) // (2 * C)
        le = (H * (f + o - 2 * r)) // C
        lt = (H * (f - o)) // C

        clipped = tuple(
            max(0, x) for x in (la, le, le, lt, lt, lt)
        )
        L1 = max(clipped)
        W = sum(x * x for x in clipped)

        c2 = C * C
        radicand0 = H * H * P - W * c2
        radicand1 = radicand0 - (L0 * L0 - L1 * L1) * c2

        if L0 <= 0 or radicand0 < 0 or radicand1 < 0:
            raise ValueError("invalid row")

        U0 = ceil_sqrt_div(radicand0, C)
        U1 = ceil_sqrt_div(radicand1, C)

        def interval(E):
            l0 = max(0, L0 - enum - E)
            l1 = max(0, L1 - enum - E)
            u0 = U0 + enum + E + ed
            u1 = U1 + enum + E + ed
            lower = (H * l1) // u0
            upper = H if l0 == 0 else min(H, ceil_div(H * u1, l0))
            return lower, upper

        lower, upper = interval(epath)
        upper_no_path = interval(0)[1]
        upper_ungrouped = interval(eungrouped)[1]

        if not (
            U0 >= L0
            and U1 >= L1
            and 0 < epath <= eungrouped
            and 0 <= lower <= upper <= H
            and L0 >= max(la, le, lt)
            and H * a >= C * max(le, lt)
        ):
            raise ValueError("invalid row")

        row = (
            index, t, d, J, N, enum, ed, epath, eungrouped,
            L0, L1, U0, U1, la, le, lt,
            lower, upper, upper_no_path, upper_ungrouped,
        )
        output.append(" ".join(map(str, row)))

    if output:
        sys.stdout.write("\n".join(output) + "\n")


if __name__ == "__main__":
    main()
