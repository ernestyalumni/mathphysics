import sys
from math import comb, factorial, gcd
from fractions import Fraction


def ceil_div(a, b):
    return -((-a) // b)


def make_bernstein_converter():
    n = 36
    rows = []
    for k in range(n + 1):
        coeffs = [1]
        degree = 0
        for j in range(n + 1):
            if j == k:
                continue
            new = [0] * (degree + 2)
            ct = n - j
            cu = -j
            for i, value in enumerate(coeffs):
                new[i] += cu * value
                new[i + 1] += ct * value
            coeffs = new
            degree += 1
        sign = -1 if ((n - k) & 1) else 1
        multiplier = sign * comb(n, k)
        rows.append([value * multiplier for value in coeffs])

    fact = factorial(n)
    common = 1
    for i in range(n + 1):
        c = comb(n, i)
        common = common * c // gcd(common, c)
    multipliers = [common // comb(n, i) for i in range(n + 1)]
    denominator_scale = fact * common

    def convert(samples, denominator):
        raw = [0] * 37
        for row, value in zip(rows, samples):
            if value:
                for i in range(37):
                    entry = row[i]
                    if entry:
                        raw[i] += entry * value
        return ([raw[i] * multipliers[i] for i in range(37)],
                denominator * denominator_scale)

    nums, den = convert([1] * 37, 1)
    assert all(value == den for value in nums)
    nums, den = convert(list(range(37)), 36)
    assert all(nums[i] * 36 == i * den for i in range(37))
    return convert


def make_interpolation_weights():
    base = 18 ** 8 * factorial(8)
    factorials = [factorial(i) for i in range(9)]
    weights = []
    for x in range(145):
        row = []
        for ell in range(9):
            product = 1
            for p in range(9):
                if p != ell:
                    product *= x - 18 * p
            sign = -1 if ((8 - ell) & 1) else 1
            multiplier = factorial(8) // (factorials[ell] * factorials[8 - ell])
            row.append(sign * product * multiplier)
        weights.append(row)
    return weights, base


def corner_quadratic(y, entries):
    total = 0
    for i, j, value in entries:
        if i == j:
            total += value * y[i] * y[i]
        else:
            total += 2 * value * y[i] * y[j]
    return total


def main():
    grams = {}
    with open(sys.argv[1], "r") as stream:
        for line in stream:
            parts = line.split()
            if not parts:
                continue
            j = int(parts[0])
            block = parts[1]
            h = int(parts[2])
            i = int(parts[3])
            k = int(parts[4])
            value = int(parts[5])
            grams.setdefault((j, block, h), []).append((i, k, value))

    polynomial_data = {}
    with open(sys.argv[2], "r") as stream:
        for line in stream:
            parts = line.split()
            if not parts:
                continue
            j = int(parts[0])
            tag = parts[1]
            values = [int(value) for value in parts[2:]]
            n = values[0]
            key = (j, tag)
            if key not in polynomial_data:
                polynomial_data[key] = [None] * 65
            polynomial_data[key][n] = tuple(values[1:])

    convert = make_bernstein_converter()
    weights, interpolation_denominator = make_interpolation_weights()

    U = 10 ** 18
    D = 420 ** 4
    RBASE = (factorial(10) * factorial(6) ** 3) ** 8
    M = 576
    M2 = M * M
    S = 10 ** 30 * interpolation_denominator
    S2 = S * S
    SM = S * M
    SM2 = S * M2
    OUT = 10 ** 24

    gram_cache = {}

    def get_gram(j, block):
        key = (j, block)
        if key in gram_cache:
            return gram_cache[key]

        m = 8 if block == "A" else 4
        length = 1 + 3 * m
        nscale = {"A": 6, "E": 4, "T": 2}[block]
        t = [2 * D] + [U] * (2 * m) + [2 * D * U] * m
        tmax2 = (2 * D * U) ** 2
        s0 = nscale * RBASE * tmax2

        zero_entries = []
        zero_row0 = [0] * length
        for i, k, value in grams.get((j, block, 0), []):
            value *= tmax2 // (t[i] * t[k])
            if value:
                zero_entries.append((i, k, value))
                if i == 0:
                    zero_row0[k] = value
                elif k == 0:
                    zero_row0[i] = value

        hs = sorted(h for jj, bb, h in grams
                    if jj == j and bb == block and h > 0)
        positive = []
        start = 2 * m + 1
        for h in hs:
            entries = []
            for i, k, value in grams[(j, block, h)]:
                if value:
                    entries.append((i - start, k - start, value))
            positive.append((h, entries))

        result = (s0, zero_entries, zero_row0, positive)
        gram_cache[key] = result
        return result

    output = []
    for j in (3, 4, 5):
        for tag in "GAET":
            block = "A" if tag in "GA" else tag
            m = 8 if block == "A" else 4
            length = 1 + 3 * m
            s0, zero_entries, zero_row0, positive = get_gram(j, block)
            data = polynomial_data[(j, tag)]
            is_g = tag == "G"

            rden = S2 * (M2 if is_g else M)
            qden = rden * rden * s0
            zfac = S2 * S * M2 * s0
            fden = 2 * S * qden
            hden = M2 * S2 * s0
            zden = S * M2 if is_g else S
            qfac = SM2 if is_g else SM
            pole_g = 3 * S * qden
            pole_a = S * qden // M2

            for piece in range(8):
                a_values = [0] * 145
                y_values = [None] * 145
                offset = 8 * piece
                for x in range(145):
                    avalue = 0
                    ys = [0] * m
                    for ell, weight in enumerate(weights[x]):
                        if weight:
                            record = data[offset + ell]
                            avalue += weight * record[0]
                            for u in range(m):
                                ys[u] += weight * record[u + 1]
                    a_values[x] = avalue
                    y_values[x] = ys

                corner_values = []
                for _, entries in positive:
                    corner_values.append([
                        corner_quadratic(y_values[x], entries)
                        for x in range(145)
                    ])

                for quarter in range(4):
                    index = 4 * piece + quarter
                    xs = [36 * quarter + k for k in range(37)]
                    cs = [36 * index + k for k in range(37)]
                    a_samples = []
                    z_samples = []
                    f_samples = []
                    e0_samples = []

                    for x, c in zip(xs, cs):
                        avalue = a_values[x]
                        ys = y_values[x]
                        c2 = c * c
                        r = [0] * length

                        if is_g:
                            r[0] = c * S2 * M
                            zvalue = -avalue * c2
                            for u in range(m):
                                y = ys[u]
                                r[1 + u] = -avalue * c2 * y
                                r[1 + m + u] = -y * SM2
                                r[1 + 2 * m + u] = c * y * SM
                        else:
                            r[0] = c * S2
                            zvalue = avalue
                            for u in range(m):
                                y = ys[u]
                                r[1 + u] = avalue * y * M
                                r[1 + m + u] = -y * SM
                                r[1 + 2 * m + u] = c * y * S

                        product = [0] * length
                        for ii, kk, value in zero_entries:
                            if ii == kk:
                                product[ii] += value * r[ii]
                            else:
                                product[ii] += value * r[kk]
                                product[kk] += value * r[ii]

                        quad = 0
                        for u in range(length):
                            quad += r[u] * product[u]

                        cross = 0
                        for u in range(m):
                            idx = 1 + u
                            cross += ys[u] * (
                                product[idx] + zero_row0[idx] * r[0]
                            )
                        cross *= qfac

                        hnum = 6 * qden - zvalue * zfac - cross
                        fnum = 2 * avalue * hnum
                        if tag == "G":
                            fnum -= pole_g
                        elif tag == "A":
                            fnum += 3 * c2 * pole_a

                        a_samples.append(avalue)
                        z_samples.append(zvalue)
                        f_samples.append(fnum)
                        e0_samples.append(quad)

                    an, ad = convert(a_samples, S)
                    zn, zd = convert(z_samples, zden)
                    fn, fd = convert(f_samples, fden)
                    e0n, e0d = convert(e0_samples, qden)

                    amin = min(an)
                    amax = max(an)
                    zmax = max(zn)
                    fmax = max(abs(value) for value in fn)
                    e0max = max(e0n)

                    e_value = Fraction(fmax * ad, fd * amin)
                    b0 = Fraction(
                        e0max * 64 * zd,
                        e0d * (411 * zd - 64 * zmax)
                    )
                    b1 = Fraction(0, 1)

                    for pos, (h, _) in enumerate(positive):
                        qvalues = corner_values[pos]
                        samples = [
                            c * c * qvalues[x]
                            for x, c in zip(xs, cs)
                        ]
                        en, ed = convert(samples, hden)
                        emax = max(en)
                        if emax:
                            denominator = (64 * h - 1701) * zd - 64 * zmax
                            b1 += Fraction(
                                emax * 64 * zd,
                                ed * denominator
                            )

                    values = (
                        (OUT * amin) // ad,
                        ceil_div(OUT * amax, ad),
                        ceil_div(OUT * zmax, zd),
                        ceil_div(OUT * e_value.numerator, e_value.denominator),
                        ceil_div(OUT * b0.numerator, b0.denominator),
                        ceil_div(OUT * b1.numerator, b1.denominator),
                    )
                    output.append(
                        f"{j} {tag} {index} " +
                        " ".join(str(value) for value in values)
                    )

    sys.stdout.write("\n".join(output) + "\n")


if __name__ == "__main__":
    main()
