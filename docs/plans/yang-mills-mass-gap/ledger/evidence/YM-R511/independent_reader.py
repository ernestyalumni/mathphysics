"""Decode and audit a nested Wilson stream using independent complex matrices."""

import argparse
from itertools import product
from math import fsum, isfinite
from pathlib import Path
from struct import Struct

from qwen_moments import moment_row

FIELD = Struct("<4096d")
RELATIVE = Struct("<4d")
VALUES = Struct("<80d")
EPS = 2e-11
DIM = (4, 4, 4, 4)
COARSE = (2, 2, 2, 2)
AUDIT = (0, 31, 63)
NCONTEXT = 64
IDENTITY = (1+0j, 0j, 0j, 1+0j)


def mul(a, b):
    return (a[0]*b[0]+a[1]*b[2], a[0]*b[1]+a[1]*b[3],
            a[2]*b[0]+a[3]*b[2], a[2]*b[1]+a[3]*b[3])


def adj(a):
    return a[0].conjugate(), a[2].conjugate(), a[1].conjugate(), a[3].conjugate()


def to_matrix(q):
    s, x, y, z = q
    return complex(s, z), complex(y, x), complex(-y, x), complex(s, -z)


def to_quaternion(a):
    return a[0].real, a[1].imag, a[1].real, a[0].imag


def read_field(stream):
    payload = FIELD.unpack(stream.read(FIELD.size))
    result = []
    for q in zip(*(iter(payload),)*4):
        squared = fsum(v*v for v in q)
        if not isfinite(squared) or abs(squared-1) > 1e-10:
            raise ValueError("invalid quaternion norm")
        result.append(to_matrix(q))
    return result


def index(v, extents):
    result = 0
    for x, extent in reversed(tuple(zip(v, extents))):
        result = result*extent+x
    return result


def sites(extents):
    return [tuple(reversed(x)) for x in product(*(range(n) for n in reversed(extents)))]


def shift(v, axis, extents, delta=1):
    w = list(v)
    w[axis] = (w[axis]+delta) % extents[axis]
    return tuple(w)


def fine_index(v, direction):
    return 4*index(v, DIM)+direction


def product4(a, b, c, d):
    return mul(mul(a, b), mul(c, d))


def plaquette(field, v, mu, nu, extents):
    at_mu, at_nu = shift(v, mu, extents), shift(v, nu, extents)
    return product4(field[4*index(v, extents)+mu],
                    field[4*index(at_mu, extents)+nu],
                    adj(field[4*index(at_nu, extents)+mu]),
                    adj(field[4*index(v, extents)+nu]))


def observed(field):
    result = []
    for v in sites(COARSE):
        p = plaquette(field, tuple(2*x for x in v), 1, 2, DIM)
        scalar = max(-1, min(1, (p[0]+p[3]).real/2))
        result.append((1-scalar)/2)
    return result


def root_transports(original):
    result = []
    for v in sites(DIM):
        root = tuple(x-x%2 for x in v)
        walk, g = root, IDENTITY
        # The path from the root adds occupied parity coordinates from high to low.
        for mu in range(3, -1, -1):
            if v[mu] % 2:
                g = mul(g, original[fine_index(walk, mu)])
                walk = shift(walk, mu, DIM)
        if walk != v:
            raise RuntimeError("forest path did not reach its site")
        result.append(g)
    return result


def rooted_geometry(original):
    transports = root_transports(original)
    fixed = {}
    rooted, reference = [], []
    coarse = [
        mul(original[fine_index(root, mu)], original[fine_index(shift(root, mu, DIM), mu)])
        for v in sites(COARSE) for root in [tuple(2*x for x in v)] for mu in range(4)
    ]
    for v in sites(DIM):
        base = index(tuple(x//2 for x in v), COARSE)
        parity = [i for i, x in enumerate(v) if x % 2]
        for mu in range(4):
            k = fine_index(v, mu)
            end = index(shift(v, mu, DIM), DIM)
            rooted.append(mul(mul(transports[k//4], original[k]), adj(transports[end])))
            reference.append(coarse[4*base+mu] if v[mu] % 2 else IDENTITY)
            if not parity or mu < parity[0]:
                fixed[k] = IDENTITY
            elif parity == [mu]:
                fixed[k] = coarse[4*base+mu]
    if len(fixed) != 304:
        raise RuntimeError("wrong count of fixed links")
    return rooted, reference, fixed, coarse


def require(a, b, message):
    error = max(abs(x-y) for x, y in zip(a, b))
    if not isfinite(error) or error > EPS:
        raise ValueError((message, error))


def audit(stream, marks):
    original, rooted, ref, start_a, start_b, a0, b0, a1, b1 = [
        read_field(stream) for _ in range(9)
    ]
    relative_saved = RELATIVE.unpack(stream.read(RELATIVE.size))
    expected, expected_ref, fixed, coarse = rooted_geometry(original)
    for i in range(len(rooted)):
        require(rooted[i], expected[i], "rooted link")
        require(ref[i], expected_ref[i], "reference link")
        if i in fixed:
            for field in (rooted, start_a, start_b, a0, b0, a1, b1):
                require(field[i], fixed[i], "hard-prescribed link")
        else:
            require(start_a[i], IDENTITY, "cold-start free link")
            if max(abs(a-b) for a, b in zip(start_b[i], rooted[i])) <= EPS:
                raise ValueError("hot start copied the rooted outer free link")
    for v in sites(DIM):
        coarse_v = tuple(x//2 for x in v)
        for mu in range(4):
            for nu in range(mu+1, 4):
                theory = (
                    plaquette(coarse, coarse_v, mu, nu, COARSE)
                    if v[mu]%2 and v[nu]%2 else IDENTITY
                )
                require(plaquette(ref, v, mu, nu, DIM), theory, "lifted plaquette")
    i = fine_index((1, 1, 0, 0), 0)
    relative = to_quaternion(mul(rooted[i], adj(ref[i])))
    require(relative, relative_saved, "free crossing relative quaternion")
    recovered = [observed(v) for v in (original, a0, b0, a1, b1)]
    require(recovered[0], observed(rooted), "gauge-invariant original marks")
    for row, truth in zip(marks, recovered):
        require(row, truth, "recovered audited mark")
    return recovered, relative


def read_header(stream):
    fields = stream.readline().split()
    if len(fields) != 16 or fields[0] != b"R511":
        raise ValueError("malformed header")
    cell, beta, rep, seed, *other = map(int, fields[1:])
    if not 0 <= cell <= 1 or beta != (0, 8)[cell] or not 0 <= rep < 4:
        raise ValueError("wrong cell or replica")
    if seed != 9511000000+100000*cell+10000*rep:
        raise ValueError("wrong seed")
    if other != [4, 4, 4, 4, 4096, 64, 32, 256, 512, 16, 3]:
        raise ValueError("wrong acquisition metadata")
    return cell, rep


def emit(tag, head, tail):
    print(tag, *head, *(format(x, ".17e") for x in tail))


def run(stream):
    cell, rep = read_header(stream)
    offset = stream.tell()
    if stream.seek(0, 2) - offset != 925792:
        raise ValueError("wrong payload size")
    stream.seek(offset)
    for context in range(NCONTEXT):
        packed = VALUES.unpack(stream.read(VALUES.size))
        rows = [packed[16*s:16*(s+1)] for s in range(5)]
        if not all(0 <= v <= 1 for v in packed):
            raise ValueError("mark outside unit range")
        phases = [moment_row(rows[0], rows[1], rows[2]),
                  moment_row(rows[0], rows[3], rows[4])]
        outer = (phases[0][0], phases[0][3], phases[0][8])
        early_a = (phases[0][1], phases[0][4], phases[0][9])
        early_b = (phases[0][2], phases[0][5], phases[0][10])
        late_a = (phases[1][1], phases[1][4], phases[1][9])
        late_b = (phases[1][2], phases[1][5], phases[1][10])
        for i, data in enumerate((outer, early_a, early_b, late_a, late_b)):
            emit("R511ROW", (cell, rep, context, i), data)
        for i, values in enumerate(phases):
            emit("R511PAIR", (cell, rep, context, i),
                 (values[6], values[11], values[7], values[12]))
        if context in AUDIT:
            recovered, relative = audit(stream, rows)
            for snap, (stored, read) in enumerate(zip(rows, recovered)):
                for loc, (value, again) in enumerate(zip(stored, read)):
                    emit("R511MARK", (cell, rep, context, snap, loc), (value, again))
            emit("R511GEOM", (cell, rep, context), relative)
    if stream.read(1):
        raise ValueError("unexpected trailing bytes")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    args = parser.parse_args()
    with args.raw.open("rb") as stream:
        run(stream)


if __name__ == "__main__":
    main()
