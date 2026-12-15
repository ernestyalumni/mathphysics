"""L3b. Independent interval reducer by Kimi K3.1 Pro via Pi."""
import sys
from collections import defaultdict
from fractions import Fraction
from itertools import product

W = 10**80
H = 10**45
W6 = W**6
W12 = W**12
NBASE = H * W12

BETAS = [
    Fraction(1, 2),
    Fraction(1),
    Fraction(3, 2),
    Fraction(2),
    Fraction(9, 4),
    Fraction(11949, 5000),
    Fraction(5, 2),
    Fraction(11, 4),
    Fraction(3),
    Fraction(4),
]

PAIRS = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
PAIR_ID = ((0, 1, 2), (1, 3, 4), (2, 4, 5))


def ceil_div(n, d):
    return -((-n) // d)


def floor_ratio(x, y, scale):
    n = scale * x.numerator * y.denominator
    d = x.denominator * y.numerator
    return n // d


def ceil_ratio(x, y, scale):
    n = scale * x.numerator * y.denominator
    d = x.denominator * y.numerator
    return ceil_div(n, d)


def make_coefficients(beta):
    t = beta / 2
    t2 = t * t

    term = Fraction(1)
    e_lo = term
    for m in range(1, 161):
        term = term * beta / m
        e_lo += term
    term = term * beta / 161
    e_hi = e_lo + 2 * term

    s_lo = []
    s_hi = []
    base = Fraction(1)

    for i in range(29):
        term = base
        total = term
        for m in range(1, 81):
            term = term * t2 / (m * (m + i + 1))
            total += term
        term81 = term * t2 / (81 * (i + 82))
        s_lo.append(total)
        s_hi.append(total + 2 * term81)
        base = base * t / (i + 2)

    c_lo = []
    c_hi = []
    for i in range(29):
        scale = W * (i + 1)
        c_lo.append(floor_ratio(s_lo[i], e_hi, scale))
        c_hi.append(ceil_ratio(s_hi[i], e_lo, scale))

    a_lo = [W]
    a_hi = [W]
    for i in range(1, 7):
        a_lo.append(floor_ratio(s_lo[i], s_hi[0], W))
        a_hi.append(ceil_ratio(s_hi[i], s_lo[0], W))

    return c_lo, c_hi, a_lo, a_hi


def make_g(c):
    table = []
    for a, b in PAIRS:
        values = []
        for j in range(25):
            total = 0
            for r in range(abs(a - b), a + b + 1, 2):
                for i in range(abs(j - r), j + r + 1, 2):
                    total += c[i]
            values.append(total)
        table.append(values)
    return table


def build_pair_data():
    groups = defaultdict(list)

    for s in product(range(3), repeat=6):
        if sum(s) > 6:
            continue
        pairs = sorted(
            (min(s[z], s[z + 1]), max(s[z], s[z + 1]))
            for z in (0, 2, 4)
        )
        key = "".join(str(d) for pair in pairs for d in pair)
        groups[key].append(s)

    keys = sorted(groups)
    pair_data = []
    all_patterns = set()

    for ki, k in enumerate(keys):
        for l in keys[ki:]:
            patterns = defaultdict(int)
            left = groups[k]
            right = groups[l]

            for s in left:
                for t in right:
                    signature = tuple(sorted(
                        PAIR_ID[s[f]][t[f]] for f in range(6)
                    ))
                    patterns[signature] += 1

            pair_data.append((k, l, patterns, len(left) * len(right)))
            all_patterns.update(patterns)

    return pair_data, all_patterns


def main():
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)

    records = defaultdict(list)
    with open(sys.argv[1], "r") as f:
        for line in f:
            if line.strip():
                k, l, u, p, q = line.split()
                records[(k, l)].append((u, int(p), int(q)))

    pair_data, all_patterns = build_pair_data()
    denominators = [(j + 1)**4 * W6 for j in range(25)]
    write = sys.stdout.write

    for beta_index, beta in enumerate(BETAS):
        c_lo, c_hi, a_lo, a_hi = make_coefficients(beta)
        g_lo = make_g(c_lo)
        g_hi = make_g(c_hi)

        pattern_totals = {}
        for signature in all_patterns:
            total_lo = 0
            total_hi = 0

            for j in range(25):
                p_lo = 1
                p_hi = 1
                for pair_id in signature:
                    p_lo *= g_lo[pair_id][j]
                    p_hi *= g_hi[pair_id][j]

                n_lo = H * p_lo
                n_hi = H * p_hi
                d = denominators[j]
                total_lo += n_lo // d
                total_hi += ceil_div(n_hi, d)

            pattern_totals[signature] = (total_lo, total_hi)

        denominator_cache = {}

        for k, l, patterns, pair_count in pair_data:
            L = 0
            U = pair_count

            for signature, count in patterns.items():
                total_lo, total_hi = pattern_totals[signature]
                L += count * total_lo
                U += count * total_hi

            X = 0
            Y = 0

            for u, p, q in records.get((k, l), ()):
                cached = denominator_cache.get(u)
                if cached is None:
                    prod_lo = 1
                    prod_hi = 1
                    for ch in u:
                        label = ord(ch) - 48
                        prod_lo *= a_lo[label]
                        prod_hi *= a_hi[label]
                    cached = (prod_lo, prod_hi)
                    denominator_cache[u] = cached

                prod_lo, prod_hi = cached
                numerator = NBASE * p
                d_lo = q * prod_lo
                d_hi = q * prod_hi

                if p >= 0:
                    X += numerator // d_hi
                    Y += ceil_div(numerator, d_lo)
                else:
                    X += numerator // d_lo
                    Y += ceil_div(numerator, d_hi)

            write(f"{beta_index} {k} {l} {L} {U} {X} {Y}\n")


if __name__ == "__main__":
    main()
