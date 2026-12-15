"""L3c. Kimi K3.1 Pro via Pi, independent doubled-spin square formula."""
import sys
import struct
from fractions import Fraction
from functools import lru_cache


ZERO = Fraction(0, 1)

# All retained labels are at most 7 and s is at most 14; 64 is ample
# for every factorial occurring in the doubled-spin Racah formula.
FACT = [1]
for _n in range(1, 64):
    FACT.append(FACT[-1] * _n)

TRIANGLE_OK = [
    [
        [
            abs(a - b) <= c <= a + b and ((a + b + c) & 1) == 0
            for c in range(8)
        ]
        for b in range(8)
    ]
    for a in range(8)
]


@lru_cache(maxsize=None)
def triad_info(a, b, c):
    """Return (triad sum, delta numerator, delta denominator), all doubled-spin based."""
    if abs(a - b) > c or c > a + b or ((a + b + c) & 1):
        return None
    total = (a + b + c) // 2
    numerator = (
        FACT[(a + b - c) // 2]
        * FACT[(a - b + c) // 2]
        * FACT[(-a + b + c) // 2]
    )
    return total, numerator, FACT[total + 1]


@lru_cache(maxsize=None)
def corner_square(a, b, c, d, e, f):
    """
    Exact square of {a/2 b/2 c/2 ; d/2 e/2 f/2}, using the finite
    factorial Racah sum without evaluating any square roots or floats.
    """
    infos = (
        triad_info(a, b, c),
        triad_info(a, e, f),
        triad_info(d, b, f),
        triad_info(d, e, c),
    )
    if any(info is None for info in infos):
        return ZERO

    t0, t1, t2, t3 = (info[0] for info in infos)
    delta_num = (
        infos[0][1] * infos[1][1] * infos[2][1] * infos[3][1]
    )
    delta_den = (
        infos[0][2] * infos[1][2] * infos[2][2] * infos[3][2]
    )

    u1 = (a + b + d + e) // 2
    u2 = (a + c + d + f) // 2
    u3 = (b + c + e + f) // 2

    z_lo = max(t0, t1, t2, t3)
    z_hi = min(u1, u2, u3)
    if z_lo > z_hi:
        return ZERO

    racah_sum = ZERO
    for z in range(z_lo, z_hi + 1):
        denominator = (
            FACT[z - t0]
            * FACT[z - t1]
            * FACT[z - t2]
            * FACT[z - t3]
            * FACT[u1 - z]
            * FACT[u2 - z]
            * FACT[u3 - z]
        )
        term = Fraction(FACT[z + 1], denominator)
        if z & 1:
            racah_sum -= term
        else:
            racah_sum += term

    return Fraction(
        delta_num * racah_sum.numerator * racah_sum.numerator,
        delta_den * racah_sum.denominator * racah_sum.denominator,
    )


def four_digits(values):
    return "".join(str(v) for v in values)


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: recoupling.py INPUT")

    with open(sys.argv[1], "rb") as source:
        header = source.read(8)
        if len(header) != 8:
            raise ValueError("truncated input header")
        count = struct.unpack("<Q", header)[0]
        if count >= 800000:
            raise ValueError("N is outside the specified range")
        word_data = source.read(8 * count)
        if len(word_data) != 8 * count:
            raise ValueError("truncated input words")
        # Trailing records are deliberately neither read nor interpreted.

    states = {}

    for (word,) in struct.iter_unpack("<Q", word_data):
        labels = tuple(
            (word >> shift) & 15 for shift in range(0, 48, 4)
        )
        if sum(labels) > 28:
            continue
        if max(labels) > 7:
            raise ValueError("a retained word violates the l[e] <= 7 premise")

        r = labels[:4]
        x = (labels[4], labels[5], labels[8], labels[10])

        # Corners in (y,z) order: (0,0), (0,1), (1,0), (1,1).
        if not (
            TRIANGLE_OK[x[0]][x[2]][r[0]]
            and TRIANGLE_OK[x[1]][x[2]][r[2]]
            and TRIANGLE_OK[x[0]][x[3]][r[1]]
            and TRIANGLE_OK[x[1]][x[3]][r[3]]
        ):
            continue

        states.setdefault(r, set()).add(x)

    output = sys.stdout
    pending = []

    for r in sorted(states):
        xs = sorted(states[r])
        r_text = four_digits(r)
        x_text = [four_digits(x) for x in xs]
        dimensions = []
        for x in xs:
            dimension = 1
            for value in x:
                dimension *= value + 1
            dimensions.append(dimension)

        for i, x in enumerate(xs):
            for j in range(i, len(xs)):
                w = xs[j]

                # Intersect the four two-step arithmetic progressions.
                low = 0
                high = 14
                parity = -1
                nonempty = True

                for xe, we in zip(x, w):
                    channel_low = abs(xe - we)
                    channel_high = xe + we
                    channel_parity = channel_low & 1

                    if parity < 0:
                        parity = channel_parity
                    elif channel_parity != parity:
                        nonempty = False
                        break

                    if channel_low > low:
                        low = channel_low
                    if channel_high < high:
                        high = channel_high

                if not nonempty or low > high:
                    continue

                # First five entries of each corner key; s is appended below.
                corner_bases = (
                    (x[0], x[2], r[0], w[2], w[0]),
                    (x[1], x[2], r[2], w[2], w[1]),
                    (x[0], x[3], r[1], w[3], w[0]),
                    (x[1], x[3], r[3], w[3], w[1]),
                )
                pair_dimension = dimensions[i] * dimensions[j]

                for s in range(low, high + 1, 2):
                    p = Fraction(pair_dimension, 1)

                    for a, b, c, d, e in corner_bases:
                        square = corner_square(a, b, c, d, e, s)
                        if square == 0:
                            p = ZERO
                            break
                        p *= square

                    if p < 0 or p > 1:
                        raise ArithmeticError("recoupling probability outside [0,1]")
                    if s == 0 and (x != w or p != 1):
                        raise ArithmeticError("invalid s=0 recoupling value")
                    if r == (0, 0, 0, 0) and p != 1:
                        raise ArithmeticError("invalid r=0000 recoupling value")

                    pending.append(
                        f"{r_text} {x_text[i]} {x_text[j]} {s} "
                        f"{p.numerator} {p.denominator}\n"
                    )
                    if len(pending) == 8192:
                        output.write("".join(pending))
                        pending.clear()

    if pending:
        output.write("".join(pending))


if __name__ == "__main__":
    main()
