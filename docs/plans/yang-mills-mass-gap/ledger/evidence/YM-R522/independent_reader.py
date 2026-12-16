"""Independent matrix audit of the frozen R522 binary stream."""

import argparse
import json
import math
from pathlib import Path
import struct

from qwen_matrix import dagger, face_cost, left_step, mul

DENOMINATORS = (0, 64, 32, 16)
RANKS = (0, 1, 4, 17, 43, 101, 256, 390, 511, 642, 701, 719)
IDENTITY = ((1 + 0j, 0j), (0j, 1 + 0j))
NEGATIVE_IDENTITY = ((-1 + 0j, 0j), (0j, -1 + 0j))
SITES = 256
LINKS = 1024
CONTROLS = 7
PAYLOAD = 688592
H = 2.0 ** -14


def coords(index, length):
    result = []
    for _ in range(4):
        index, remainder = divmod(index, length)
        result.append(remainder)
    return tuple(result)


def pack_coord(x, length):
    return x[0] + length * (x[1] + length * (x[2] + length * x[3]))


def change(x, axis, delta, length):
    y = list(x)
    y[axis] = (y[axis] + delta) % length
    return tuple(y)


def link(x, axis):
    return 4 * pack_coord(x, 4) + axis


def root(x):
    return pack_coord(tuple(v // 2 for v in x), 2)


def build_geometry():
    root_forest, prescribed = set(), set()
    field_faces, incident = [], [[] for _ in range(LINKS)]
    for index in range(SITES):
        x = coords(index, 4)
        odd_axes = [axis for axis, value in enumerate(x) if value % 2]
        if odd_axes:
            axis = odd_axes[0]
            root_forest.add(link(change(x, axis, -1, 4), axis))
        else:
            prescribed.update(link(change(x, axis, 1, 4), axis) for axis in range(4))
        for mu in range(4):
            for nu in range(mu + 1, 4):
                p = (link(x, mu), link(change(x, mu, 1, 4), nu),
                     link(change(x, nu, 1, 4), mu), link(x, nu))
                field_faces.append(p)
                for slot, k in enumerate(p):
                    incident[k].append((p, slot))
    assert len(root_forest) == 240 and len(prescribed) == 64 and not root_forest & prescribed
    assert all(len(entries) == 6 for entries in incident)
    fixed = root_forest | prescribed
    return field_faces, incident, fixed, tuple(sorted(set(range(LINKS)) - fixed))


FACES, INCIDENT, FIXED, FREE = build_geometry()


def quaternion_matrix(q):
    w, x, y, z = q
    return ((complex(w, z), complex(y, x)), (complex(-y, x), complex(w, -z)))


def stereo(v):
    scaled = math.fsum(x*x for x in v)
    denom = 1.0 + scaled
    return quaternion_matrix(((1.0 - scaled) / denom, *(2.0*x / denom for x in v)))


def matrix_angle(u):
    a, b = u[0]
    c, d = u[1]
    real = ((a+d)/2.0).real
    vector = (((b+c)/2.0).imag, ((b-c)/2.0).real, ((a-d)/2.0).imag)
    return math.atan2(math.hypot(*vector), real)


def matrix_error(a, b):
    return max(max(abs((a[i][j]-b[i][j]).real), abs((a[i][j]-b[i][j]).imag))
               for i in range(2) for j in range(2))


def rotate(a, g):
    return mul(g, mul(a, dagger(g)))


def fixture(denominator, gauge_label):
    delta = 1.0 / denominator if denominator else 0.0
    gauges = [IDENTITY if gauge_label == 0 else
              stereo((((2*i) % 5 - 2)/2, ((3*i+1) % 7 - 3)/2, ((5*i+2) % 9 - 4)/2))
              for i in range(16)]
    constant = [stereo((0, 0, a)) for a in (1/3, -2/3, 1/2, -1/4)]
    sources = {(0, 0): (delta, 0, 0), (3, 1): (0, delta, 0),
               (5, 2): (delta / 2, -delta / 2, delta / 2)}
    coarse = []
    for i in range(16):
        links_at_root = []
        x = coords(i, 2)
        for axis in range(4):
            v = sources.get((i, axis), (0, 0, 0))
            neighbor = pack_coord(change(x, axis, 1, 2), 2)
            links_at_root.append(mul(gauges[i], mul(stereo(v), mul(constant[axis],
                                                                   dagger(gauges[neighbor])))))
        coarse.append(links_at_root)
    copied = [
        coarse[root(x)][axis] if x[axis] % 2 else IDENTITY
        for x in map(lambda i: coords(i, 4), range(SITES)) for axis in range(4)
    ]
    return gauges, coarse, copied


def loop(a, b, c, d):
    return mul(mul(a, b), mul(dagger(c), dagger(d)))


def coarse_maxima(coarse):
    maximum_link = max(matrix_angle(u) for edges in coarse for u in edges)
    plaquettes = []
    for index, at in enumerate(coarse):
        x = coords(index, 2)
        for mu in range(4):
            for nu in range(mu+1, 4):
                plus_mu = pack_coord(change(x, mu, 1, 2), 2)
                plus_nu = pack_coord(change(x, nu, 1, 2), 2)
                plaquettes.append(matrix_angle(loop(at[mu], coarse[plus_mu][nu],
                                                   coarse[plus_nu][mu], at[nu])))
    return maximum_link, max(plaquettes)


def displacement(control, k):
    v = (((3*k+1) % 9 - 4)/8, ((5*k+2) % 11 - 5)/8, ((7*k+3) % 13 - 6)/8)
    if control < 4:
        factor = (2**-8, 2**-6, 2**-4, 1.5)[control]
        return stereo(tuple(factor*x for x in v))
    if control == 5:
        return NEGATIVE_IDENTITY if k == 20 else IDENTITY
    if control == 4 or k % 7 == 0:
        return mul(NEGATIVE_IDENTITY, stereo(v))
    return stereo(tuple(x/2 for x in v))


def unpack(path):
    with path.open("rb") as file:
        tag, index, denominator, gauges, links, n_controls = file.readline().split()
        index = int(index)
        denominator = int(denominator)
        if (tag != b"R522" or not 0 <= index < len(DENOMINATORS)
                or denominator != DENOMINATORS[index] or tuple(map(int, (gauges, links, n_controls)))
                != (2, LINKS, CONTROLS)):
            raise ValueError("unexpected stream header")
        raw = file.read()
    if len(raw) != PAYLOAD:
        raise ValueError("unexpected payload size")
    cursor = 0

    def take(codec, count):
        nonlocal cursor
        size = codec.size * count
        items = tuple(item for item in codec.iter_unpack(raw[cursor:cursor+size]))
        cursor += size
        return items

    fields = []
    for _ in range(2):
        diag, = take(struct.Struct("<8d"), 1)
        case_fields = [take(struct.Struct("<4d"), LINKS) for _ in range(2 + CONTROLS)]
        derivatives = [take(struct.Struct("<3d"), LINKS) for _ in range(2)]
        probes = take(struct.Struct("<3d"), CONTROLS)
        fields.append((diag, case_fields, derivatives, probes))
    if cursor != PAYLOAD:
        raise ValueError("payload reader endpoint mismatch")
    if not all(math.isfinite(value) for (value,) in struct.iter_unpack("<d", raw)):
        raise ValueError("nonfinite exported datastream value")
    return index, denominator, fields


def energy(field):
    return math.fsum(face_cost(*(field[k] for k in p)) for p in FACES)


def local_energy(field, k, axis, h):
    shifted = left_step(field[k], axis, h)
    values = []
    for p, slot in INCIDENT[k]:
        terms = [field[i] for i in p]
        terms[slot] = shifted
        values.append(face_cost(*terms))
    return math.fsum(values)


def gradient_audit(field, gradient):
    error, convergence = 0.0, 0.0
    for rank in RANKS:
        k = FREE[rank]
        for axis in range(3):
            first = (local_energy(field, k, axis, H) - local_energy(field, k, axis, -H))/(2*H)
            second = (local_energy(field, k, axis, H/2) - local_energy(field, k, axis, -H/2))/H
            error = max(error, abs((4*second-first)/3.0 - gradient[k][axis]))
            convergence = max(convergence, abs(second-first))
    return error, convergence


def distance(a, b):
    return matrix_angle(mul(a, dagger(b)))


def fixed_bits(q):
    return struct.pack("<4d", *q)


def audit_gauge(den, label, raw):
    data, raw_fields, gradients, probes = raw
    updates, ref_energy, candidate_energy, ref_grad, candidate_grad, ref_gap, coarse_angle, fine_angle = data
    gauges, coarse, copied = fixture(den, label)
    fields = [tuple(map(quaternion_matrix, f)) for f in raw_fields]
    ref, candidate = fields[:2]
    actual_ref_energy = energy(ref)
    actual_candidate_energy = energy(candidate)
    angles = coarse_maxima(coarse)
    observed_ref_angle = max(distance(a, b) for a, b in zip(ref, candidate))
    observed_fine_angle = max(matrix_angle(loop(*(candidate[i] for i in p))) for p in FACES)
    relative_tol = lambda x: 2e-9 * (1 + abs(x))
    checked_norm = max(abs(math.fsum(a*a for a in q)-1) for field in raw_fields for q in field)
    fixed_exact = all(fixed_bits(field[k]) == fixed_bits(raw_fields[0][k])
                      for field in raw_fields[1:] for k in FIXED)
    fixed_grad = all(all(g == 0.0 for g in vec[k]) for vec in gradients for k in FIXED)
    error_ref = max(matrix_error(x, y) for x, y in zip(ref, copied))
    errors_at_gradient = [gradient_audit(field, g) for field, g in zip(fields, gradients)]
    largest_fd_error = max(a for a, _ in errors_at_gradient)
    largest_fd_step = max(b for _, b in errors_at_gradient)

    reconstruction = 0.0
    largest_ratio_error = 0.0
    control_gates, controls = [], []
    for index, (field, probe) in enumerate(zip(fields[2:], probes)):
        observed_energy, observed_norm, observed_ratio = probe
        recovered_energy = energy(field)
        recovered_norm = math.fsum(distance(field[k], candidate[k])**2 for k in FREE)
        recovered_ratio = (recovered_energy-actual_candidate_energy)/recovered_norm
        for k in FREE:
            g = gauges[root(coords(k // 4, 4))]
            expected = mul(rotate(displacement(index, k), g), candidate[k])
            reconstruction = max(reconstruction, matrix_error(expected, field[k]))
        largest_ratio_error = max(largest_ratio_error, abs(recovered_ratio-observed_ratio))
        control_gates.append(abs(recovered_energy-observed_energy) <= relative_tol(observed_energy)
                             and abs(recovered_norm-observed_norm) <= relative_tol(observed_norm)
                             and abs(recovered_ratio-observed_ratio) <= 2e-8)
        controls.append({"energy": observed_energy, "energy_excess": observed_energy-candidate_energy,
                         "squared_log_norm": observed_norm, "ratio": observed_ratio,
                         "matrix_ratio": recovered_ratio})

    first, second = [entry["energy_excess"] for entry in controls[:2]]
    power = math.log(second/first)/math.log(4) if min(first, second) > 0 else None
    exported_norms = [max(math.hypot(*v) for v in gradient) for gradient in gradients]
    gates = {
        "fixed_and_norm": fixed_exact and fixed_grad and checked_norm <= 1e-10,
        "reference_and_displacements": max(error_ref, reconstruction) <= 2e-9,
        "energy_and_norm": bool(all(control_gates)
                                and abs(actual_ref_energy-ref_energy) <= relative_tol(ref_energy)
                                and abs(actual_candidate_energy-candidate_energy)
                                    <= relative_tol(candidate_energy)),
        "geometry_metadata": max(abs(a-b) for a,b in zip(
            (ref_grad, candidate_grad, ref_gap, coarse_angle, fine_angle),
            (*exported_norms, observed_ref_angle, angles[1], observed_fine_angle))) <= 2e-9,
        "finite_differences": largest_fd_error <= 2e-8 and largest_fd_step <= 2e-7,
        "stationary": 0 <= updates <= 50000 and updates == int(updates)
                       and candidate_grad <= 2e-10 and candidate_energy <= ref_energy+2e-10,
        "lift_radius": ref_gap <= .30 and (label == 0 or angles[0] >= 1.0),
        "displacement_ratios": all(c["energy_excess"] > 0 and .01 <= c["ratio"] <= 12.01
                                   for c in controls),
        "small_ray_power": power is not None and 1.95 <= power <= 2.05,
    }
    if den == 0:
        gates["flat_control"] = max(abs(z) for z in (ref_energy, candidate_energy,
                                                      ref_grad, candidate_grad)) <= 2e-10
        cut = controls[5]
        gates["flat_cut_control"] = max(abs(cut["energy_excess"]-12),
                                         abs(cut["squared_log_norm"]-math.pi**2)) <= 2e-9
    result = {"updates": int(updates), "reference_energy": ref_energy, "candidate_energy": candidate_energy,
              "reference_gradient": ref_grad, "candidate_gradient": candidate_grad,
              "max_reference_displacement": ref_gap, "max_coarse_link_angle": angles[0],
              "max_coarse_plaquette_angle": coarse_angle, "max_candidate_fine_angle": fine_angle,
              "finite_difference_error": largest_fd_error, "finite_difference_step": largest_fd_step,
              "reference_rebuild_error": error_ref, "displacement_rebuild_error": reconstruction,
              "ratio_error": largest_ratio_error, "small_ray_power": power,
              "controls": controls, "gates": gates}
    return result, fields, gradients, gauges


def gauge_transport(a, b):
    fields_a, gradient_a = a[1:3]
    fields_b, gradient_b, gauges = b[1:4]
    field_error, gradient_error = 0.0, 0.0
    for k in range(LINKS):
        x = coords(k // 4, 4)
        axis = k % 4
        g = gauges[root(x)]
        target = gauges[root(change(x, axis, 1, 4))]
        for u, v in zip(fields_a, fields_b):
            field_error = max(field_error, matrix_error(mul(g, mul(u[k], dagger(target))), v[k]))
        for v, w in zip(gradient_a, gradient_b):
            imaginary_a = quaternion_matrix((0, *v[k]))
            imaginary_b = quaternion_matrix((0, *w[k]))
            gradient_error = max(gradient_error, matrix_error(rotate(imaginary_a, g), imaginary_b))
    return {"field_error": field_error, "gradient_error": gradient_error,
            "passed": max(field_error, gradient_error) <= 2e-7}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stream", type=Path)
    args = parser.parse_args()
    index, den, raw = unpack(args.stream)
    a, b = [audit_gauge(den, label, case) for label,case in enumerate(raw)]
    transport = gauge_transport(a, b)
    print(json.dumps({"case": index, "denominator": den, "gauges": [a[0], b[0]],
                      "transport": transport}, indent=2))


if __name__ == "__main__":
    main()
