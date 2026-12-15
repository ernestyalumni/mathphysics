"""Exact R508 path occurrence counts and finite flat spectral enclosures."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product


SCALE = 1 << 16
DIMENSION = 4
ORIGIN = (0, 0, 0, 0)
PAIRS = tuple(combinations(range(DIMENSION), 2))
ZERO = (0, 0)
ONE = (1, 0)
ZETA = (0, 1)
UNITS = (ONE, ZETA, (-1, -1))


def compare(condition, message):
    if not condition:
        raise ValueError(message)


def plus(x, mu, shape=None):
    result = list(x)
    result[mu] += 1
    if shape is not None:
        result[mu] %= shape[mu]
    return tuple(result)


def bit_parity(bits):
    return tuple((bits >> j) & 1 for j in range(DIMENSION))


def parity(x):
    return tuple(value % 2 for value in x)


def cell(x):
    return tuple(value // 2 for value in x)


def is_free(p, mu):
    forest = not any(p[:mu+1])
    prescribed = p[mu] == 1 and sum(p) == 1
    return not (forest or prescribed)


def face_boundary(x, mu, nu, shape=None):
    return ((x, mu, 1), (plus(x, mu, shape), nu, 1),
            (plus(x, nu, shape), mu, -1), (x, nu, -1))


def accumulate(target, entries, factor=1):
    for x, mu, sign in entries:
        target[x, mu] += factor * sign


def walk(path):
    x = ORIGIN
    links = []
    for mu in path:
        links.append((x, mu, 1))
        x = plus(x, mu)
    return links


def adjacent_swaps(before, after):
    path = list(before)
    faces = []
    for destination, direction in enumerate(after):
        source = path.index(direction, destination)
        while source > destination:
            a = path[source-1]
            b = path[source]
            prefix = ORIGIN
            for mu in path[:source-1]:
                prefix = plus(prefix, mu)
            faces.append((prefix, min(a, b), max(a, b), 1 if a < b else -1))
            path[source-1], path[source] = b, a
            source -= 1
    compare(tuple(path) == after, "path endpoint after swaps differs")
    return faces


def nonzero(entries):
    return {key: value for key, value in entries.items() if value != 0}


def check_local_path_counts():
    occurrences = Counter()
    weights = Counter()
    sizes = Counter()
    comparisons = 0
    for bits in range(1 << DIMENSION):
        p = bit_parity(bits)
        for mu in range(DIMENSION):
            if not is_free(p, mu):
                continue
            comparisons += 1
            descending = tuple(j for j in reversed(range(DIMENSION)) if p[j])
            before = descending + (mu,)
            if p[mu]:
                after = (mu, mu) + tuple(j for j in descending if j != mu)
            else:
                after = tuple(j for j in reversed(range(DIMENSION)) if p[j] or j == mu)
            faces = adjacent_swaps(before, after)
            delta = Counter()
            accumulate(delta, walk(before))
            accumulate(delta, walk(after), -1)
            tiled = Counter()
            for x, a, b, sign in faces:
                accumulate(tiled, face_boundary(x, a, b), sign)
                orbit = (parity(x), a, b)
                occurrences[orbit] += 1
                weights[orbit] += len(faces)
            compare(nonzero(delta) == nonzero(tiled), "signed path boundary identity failed")
            free = {(x, a): value for (x, a), value in nonzero(tiled).items()
                    if is_free(parity(x), a)}
            compare(free == {(p, mu): 1}, "path comparison did not isolate its free link")
            sizes[len(faces)] += 1
    max_weight = max(weights.values())
    compare(comparisons == 45 and max(sizes) <= 6 and 1 <= max_weight <= 1620,
            "path count gate failed")
    summary = " ".join(f"{swaps}:{count}" for swaps, count in sorted(sizes.items()))
    print("PATH", comparisons, max(sizes), max(occurrences.values()), max_weight, summary)
    for (p, mu, nu), weight in sorted(weights.items()):
        print("ORBIT", "".join(map(str, p)), mu, nu, occurrences[p, mu, nu], weight)
    return max_weight


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def subtract(a, b):
    return (a[0] - b[0], a[1] - b[1])


def multiply(a, b):
    x, y = a
    u, v = b
    if y == 0:
        return (x*u, x*v)
    if v == 0:
        return (x*u, y*u)
    yv = y*v
    return (x*u - yv, x*v + y*u - yv)


def scale(factor, a):
    return (factor*a[0], factor*a[1])


def conjugate(a):
    return (a[0] - a[1], -a[1])


def ring_real_norm(a):
    x, y = a
    return x*x - x*y + y*y


def exact_divide(a, divisor):
    q0, r0 = divmod(a[0], divisor)
    q1, r1 = divmod(a[1], divisor)
    compare(r0 == r1 == 0, "nonintegral Bareiss division")
    return (q0, q1)


def character(point, frequency, sides):
    sign = 1
    exponent = 0
    for coordinate, k, length in zip(point, frequency, sides):
        if length == 2:
            if (coordinate*k) % 2:
                sign = -sign
        elif length == 3:
            exponent += coordinate*k
        else:
            raise ValueError(f"unregistered coarse length {length}")
    return scale(sign, UNITS[exponent % 3])


def link_types():
    return {(p, mu): i for i, (p, mu) in enumerate(
        (p, mu) for p in map(bit_parity, range(16)) for mu in range(DIMENSION) if is_free(p, mu)
    )}


def gram_block(sides, frequency, types):
    size = len(types)
    gram = [[ZERO for _ in range(size)] for _ in range(size)]
    for anchor in product(range(2), repeat=DIMENSION):
        for mu, nu in PAIRS:
            row = {}
            for x, direction, sign in face_boundary(anchor, mu, nu):
                index = types.get((parity(x), direction))
                if index is not None:
                    phase = scale(sign, character(cell(x), frequency, sides))
                    row[index] = add(row.get(index, ZERO), phase)
            for i, u in row.items():
                for j, v in row.items():
                    gram[i][j] = add(gram[i][j], multiply(conjugate(u), v))
    compare(all(gram[i][i] == (6, 0) for i in range(size)), "Gram diagonal differs from six")
    compare(all(gram[i][j] == conjugate(gram[j][i]) for i in range(size) for j in range(i)),
            "non-Hermitian character block")
    return gram


def shifted(gram, numerator):
    matrix = [[scale(SCALE, value) for value in row] for row in gram]
    for j in range(len(matrix)):
        matrix[j][j] = subtract(matrix[j][j], (numerator, 0))
    return matrix


def bareiss_posdef(gram, numerator):
    matrix = shifted(gram, numerator)
    size = len(matrix)
    divisor = 1
    for k in range(size):
        pivot, imaginary = matrix[k][k]
        compare(imaginary == 0, "complex leading principal pivot")
        if pivot <= 0:
            return False, k
        top_row = matrix[k]
        for i in range(k+1, size):
            row = matrix[i]
            left = conjugate(top_row[i])
            for j in range(i, size):
                row[j] = exact_divide(
                    subtract(scale(pivot, row[j]), multiply(left, top_row[j])),
                    divisor,
                )
        divisor = pivot
    return True, size


def failing_block(blocks, numerator):
    for frequency, gram in blocks.items():
        positive, index = bareiss_posdef(gram, numerator)
        if not positive:
            return frequency, index
    return None


def rational_witness(gram, numerator, index):
    source = shifted(gram, numerator)
    matrix = [row[:index] for row in source[:index]]
    rhs = [scale(-1, row[index]) for row in source[:index]]
    for k in range(index):
        pivot, imaginary = matrix[k][k]
        compare(imaginary == 0 and pivot > 0, "leading rational solve not positive")
        for i in range(k+1, index):
            factor = scale(F(1, pivot), matrix[i][k])
            for j in range(k+1, index):
                matrix[i][j] = subtract(matrix[i][j], multiply(factor, matrix[k][j]))
            rhs[i] = subtract(rhs[i], multiply(factor, rhs[k]))
    result = [ZERO] * len(gram)
    result[index] = ONE
    for k in reversed(range(index)):
        value = rhs[k]
        for j in range(k+1, index):
            value = subtract(value, multiply(matrix[k][j], result[j]))
        result[k] = scale(F(1, matrix[k][k][0]), value)
    for i in range(index):
        residual = ZERO
        for a, b in zip(source[i], result):
            residual = add(residual, multiply(a, b))
        compare(residual == ZERO, "rational witness residual")
    return result


def rational_pivots(gram, numerator):
    matrix = shifted(gram, numerator)
    n = len(matrix)
    for k in range(n):
        pivot, imaginary = matrix[k][k]
        compare(imaginary == 0, "nonreal conventional Hermitian pivot")
        if pivot <= 0:
            return False, k
        for i in range(k+1, n):
            factor = scale(F(1, pivot), conjugate(matrix[k][i]))
            for j in range(i, n):
                matrix[i][j] = subtract(matrix[i][j], multiply(factor, matrix[k][j]))
    return True, n


def block_rayleigh(gram, witness):
    numerator = ZERO
    for i, a in enumerate(witness):
        for entry, b in zip(gram[i], witness):
            numerator = add(numerator, multiply(conjugate(a), multiply(entry, b)))
    compare(numerator[1] == 0, "nonreal character Rayleigh quotient")
    return F(numerator[0], sum(map(ring_real_norm, witness)))


def block_digest(gram):
    payload = "".join(" ".join(f"{a},{b}" for a, b in row) + "\n" for row in gram)
    return sha256(payload.encode("ascii")).hexdigest()


def full_real_space_rayleigh(shape, sides, frequency, types, witness):
    coordinates = list(product(*(range(length) for length in shape)))
    field = {}
    norm_squared = 0
    for x in coordinates:
        phase = character(cell(x), frequency, sides)
        for mu in range(DIMENSION):
            index = types.get((parity(x), mu))
            value = ZERO if index is None else multiply(phase, witness[index])
            field[x, mu] = value
            norm_squared += ring_real_norm(value)
    curl_squared = 0
    for x in coordinates:
        for mu, nu in PAIRS:
            value = ZERO
            for y, direction, sign in face_boundary(x, mu, nu, shape):
                value = add(value, scale(sign, field[y, direction]))
            curl_squared += ring_real_norm(value)
    compare(norm_squared > 0, "empty full-lattice witness")
    return F(curl_squared, norm_squared)


def shape_spectrum(shape_id, shape, floor):
    sides = tuple(length//2 for length in shape)
    types = link_types()
    blocks = {
        frequency: gram_block(sides, frequency, types)
        for frequency in product(*(range(length) for length in sides))
    }
    for frequency, gram in blocks.items():
        partner = tuple(-k % length for k, length in zip(frequency, sides))
        compare(blocks[partner] == [[conjugate(value) for value in row] for row in gram],
                "conjugate character matrices differ")
        print("BLOCK", shape_id, ",".join(map(str, frequency)), block_digest(gram))

    lower = SCALE//floor - 1
    upper = 6*SCALE
    compare(lower > 0 and failing_block(blocks, lower) is None, "path floor failed for blocks")
    compare(failing_block(blocks, upper) is not None, "initial diagonal upper witness failed")
    while upper - lower > 1:
        mid = (upper + lower)//2
        if failing_block(blocks, mid) is None:
            lower = mid
        else:
            upper = mid
    compare(upper - lower == 1, "unexpected interval width")
    compare(failing_block(blocks, lower) is None, "final lower threshold failed")
    failure = failing_block(blocks, upper)
    compare(failure is not None, "final upper threshold unexpectedly positive")
    frequency, index = failure
    limiting = blocks[frequency]
    compare(rational_pivots(limiting, lower) == (True, len(types)) and
            rational_pivots(limiting, upper) == (False, index),
            "ordinary rational pivot endpoints differ from Bareiss")
    witness = rational_witness(limiting, upper, index)
    rayleigh = full_real_space_rayleigh(shape, sides, frequency, types, witness)
    compare(rayleigh == block_rayleigh(limiting, witness),
            "full real-space quotient differs from character block")
    compare(F(lower, SCALE) <= rayleigh <= F(upper, SCALE), "direct real-space Rayleigh failed")
    print("SPECTRUM", shape_id, len(blocks), len(types), F(1, floor), F(lower, SCALE),
          F(upper, SCALE), ",".join(map(str, frequency)), index, rayleigh)


def main():
    floor = check_local_path_counts()
    for shape_id, shape in enumerate(((4, 4, 4, 4), (4, 6, 4, 4))):
        shape_spectrum(shape_id, shape, floor)
    print("R508 SPECTRAL STRETCH PASS")


if __name__ == "__main__":
    main()
