"""Check R497 Wilson and Haar directions by Pauli matrix projectors."""
from math import atan2, cos, fsum, hypot, isfinite, sin, sqrt
from pathlib import Path
from struct import Struct
import argparse

from frechet_projectors import frechet, mul

FRAMES = (0, 1, 15, 31, 63, 127, 255, 511)
EPS = 2e-8
ZERO = (0j, 0j, 0j, 0j)


def dagger(a):
    return a[0].conjugate(), a[2].conjugate(), a[1].conjugate(), a[3].conjugate()


def matrix(q):
    a, b, c, d = q
    return complex(a, d), complex(c, b), complex(-c, b), complex(a, -d)


def dot(a, b):
    return fsum(x*y for x, y in zip(a, b))


def faces(d):
    offsets = [4**mu for mu in range(d)]

    def advance(x, mu):
        o = offsets[mu]
        return x - 3*o if (x // o) % 4 == 3 else x + o

    return [
        (d*x+mu, d*advance(x, mu)+nu, d*advance(x, nu)+mu, d*x+nu)
        for x in range(4**d) for mu in range(d) for nu in range(mu+1, d)
    ]


def free_links(d):
    active = set()
    for x in range(4**d):
        parity = sum((((x // 4**mu) % 4) % 2) << mu for mu in range(d))
        for mu in range(d):
            direction = 1 << mu
            if parity & (2*direction-1) and parity != direction:
                active.add(d*x+mu)
    return active


def read_audit(path, cell, replica, active):
    checks = {}
    directions = {frame: {} for frame in FRAMES}
    for line in path.read_text().splitlines():
        kind, c, r, f, *data = line.split()
        frame = int(f)
        if (int(c), int(r)) != (cell, replica) or frame not in directions:
            raise ValueError("invalid audit tags")
        if kind == "AUDIT" and len(data) == 5 and frame not in checks:
            checks[frame] = tuple(map(float, data))
        elif kind == "DIR" and len(data) == 4:
            index = int(data[0])
            if index in directions[frame]:
                raise ValueError("duplicate direction")
            directions[frame][index] = tuple(map(float, data[1:]))
        else:
            raise ValueError("invalid audit row")
    if set(checks) != set(FRAMES) or any(set(row) != active for row in directions.values()):
        raise ValueError("audit frame or link set differs")
    return checks, directions


def window_haar(q, v, root_beta):
    a, *vec = q
    norm = hypot(*vec)
    radius = atan2(norm, a)
    if radius >= 3.141592653589793:
        raise ValueError("principal logarithm cut")
    projection = dot(vec, v) * (radius/norm if norm else 1)
    if radius < 1e-3:
        r2 = radius*radius
        haar_factor = -1/3 - r2/45 - 2*r2*r2/945
    else:
        haar_factor = (cos(radius)/sin(radius) - 1/radius)/radius
    haar = 2*haar_factor*projection/root_beta
    if radius <= 1.5:
        return 1.0, 0.0, haar
    if radius >= 2.5:
        return 0.0, 0.0, haar
    u = radius-1.5
    return (
        (1-u)**3*(1+3*u+6*u*u),
        -30*u*u*(1-u)**2*projection/(radius*root_beta),
        haar,
    )


def force_from_four_links(geometry, field, tangents, root_beta):
    inverses = [dagger(u) for u in field]
    inverse_tangents = [dagger(du) for du in tangents]
    output = []
    for a, b, c, d in geometry:
        left = mul(field[a], field[b])
        right = mul(inverses[c], inverses[d])
        terms = (
            mul(mul(tangents[a], field[b]), right),
            mul(mul(field[a], tangents[b]), right),
            mul(left, mul(inverse_tangents[c], inverses[d])),
            mul(left, mul(inverses[c], inverse_tangents[d])),
        )
        output.append(fsum((term[0]+term[3]).real for term in terms))
    return 0.5 * root_beta * fsum(output)


def audit_frame(raw, dirs, geometry, root_beta):
    field = [matrix(q) for q in raw]
    tangents = [ZERO] * len(raw)
    weights, derivatives, haar = [], [], []
    for index, direction in dirs.items():
        q = raw[index]
        if abs(dot(q, q)-1) > 1e-8:
            raise ValueError("nonunit link")
        tangents[index] = frechet(q, direction)
        w, w_grad, j_grad = window_haar(q, direction, root_beta)
        weights.append(w)
        derivatives.append(w_grad)
        haar.append(j_grad)
    prefix = [1.0]
    for w in weights:
        prefix.append(prefix[-1]*w)
    suffix = 1.0
    contributions = []
    for i in range(len(weights)-1, -1, -1):
        contributions.append(prefix[i]*derivatives[i]*suffix)
        suffix *= weights[i]
    force = force_from_four_links(geometry, field, tangents, root_beta)
    return prefix[-1], force, fsum(haar), fsum(contributions)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("audit", type=Path)
    args = parser.parse_args()
    with args.raw.open("rb") as raw:
        tag, cell, d, beta, replica, _, _, count, _ = raw.readline().split()
        d, beta, cell, replica = int(d), float(beta), int(cell), int(replica)
        if tag != b"R491" or int(count) != 1024 or d not in (2, 4):
            raise ValueError("incompatible stream")
        q_list = Struct("<" + "dddd" * (d*4**d))
        offset = raw.tell()
        if args.raw.stat().st_size != offset + int(count)*q_list.size:
            raise ValueError("wrong binary payload size")
        geometry = faces(d)
        checks, dirs = read_audit(args.audit, cell, replica, free_links(d))
        for frame_id in FRAMES:
            raw.seek(offset+frame_id*q_list.size)
            entries = q_list.unpack(raw.read(q_list.size))
            values = tuple(zip(*(iter(entries),)*4))
            observed = audit_frame(values, dirs[frame_id], geometry, sqrt(beta))
            old = checks[frame_id]
            delta = max(abs(a-b) for a, b in zip((*old[:3], old[4]), observed))
            if not all(map(isfinite, (*old, *observed))) or delta > EPS:
                raise ArithmeticError((cell, replica, frame_id, old, observed))
            fields = tuple(format(x, ".17g") for x in (*observed, delta))
            print("MATRIX", cell, replica, frame_id, *fields)


if __name__ == "__main__":
    main()
