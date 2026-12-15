"""Exact primary R508 reader in Hamilton quaternion coordinates."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import prod


ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)
I = (0, 1, 0, 0)
J = (0, 0, 1, 0)
K = (0, 0, 0, 1)
SHAPES = ((4, 4, 4, 4), (4, 6, 4, 4))
PAIRS = tuple(combinations(range(4), 2))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(n, a):
    return tuple(n * x for x in a)


def conjugate(a):
    return (a[0], -a[1], -a[2], -a[3])


def mul(a, b):
    if a == ZERO or b == ZERO:
        return ZERO
    if a == ONE:
        return b
    if b == ONE:
        return a
    s, x, y, z = a
    t, u, v, w = b
    return (s*t - x*u - y*v - z*w,
            s*u + x*t + y*w - z*v,
            s*v - x*w + y*t + z*u,
            s*w + x*v - y*u + z*t)


def adjoint(a, b):
    return mul(mul(a, b), conjugate(a))


def norm_squared(a):
    return sum(x*x for x in a)


def rotation(axis, slope):
    denominator = 1 + slope*slope
    values = [(1 - slope*slope) / denominator, 0, 0, 0]
    values[axis + 1] = 2 * slope / denominator
    return tuple(values)


UNITS = (ONE, I, J, K, scale(-1, ONE), scale(-1, I), scale(-1, J), scale(-1, K))


class Grid:
    def __init__(self, shape):
        self.shape = shape
        self.size = prod(shape)
        self.stride = tuple(prod(shape[:i]) for i in range(4))
        self.coords = [
            tuple((site // s) % length for s, length in zip(self.stride, shape))
            for site in range(self.size)
        ]
        self.plus = [
            tuple(site + step * (1 if coord[i] + 1 < length else 1 - length)
                  for i, (step, length) in enumerate(zip(self.stride, shape)))
            for site, coord in enumerate(self.coords)
        ]

    def index(self, point):
        return sum(x*s for x, s in zip(point, self.stride))

    def face(self, site, mu, nu):
        return (4*site + mu, 4*self.plus[site][mu] + nu,
                4*self.plus[site][nu] + mu, 4*site + nu)

    def word(self, field, site, mu, nu):
        a, b, c, d = (field[i] for i in self.face(site, mu, nu))
        return mul(mul(mul(a, b), conjugate(c)), conjugate(d))


def root_seed(coord):
    return sum(x * w for x, w in zip(coord, (3, 5, 7, 11)))


def frames(grid, mode):
    rotations = []
    for coord in grid.coords:
        h = root_seed(coord)
        rotations.append(mul(UNITS[(h + 2*mode) % 8],
                             rotation((h + mode) % 3, F((h + 3*mode) % 5 - 2, 5))))
    if mode == 0:
        return [ONE] * grid.size
    rotations[0] = ONE
    rotations[grid.stride[0]] = I if mode == 1 else rotation(0, F(2, 3))
    rotations[grid.stride[1]] = J if mode == 1 else rotation(2, F(-3, 5))
    return rotations


def extra_gauges(grid):
    result = []
    for coord in grid.coords:
        h = root_seed(coord)
        result.append(mul(UNITS[(3*h + 1) % 8],
                          rotation((h + 1) % 3, F((2*h + 1) % 7 - 3, 9))))
    return result


def change_gauge(field, lattice, gauges):
    return [
        mul(mul(gauges[site], field[4*site + mu]), conjugate(gauges[lattice.plus[site][mu]]))
        for site in range(lattice.size)
        for mu in range(4)
    ]


def replace_crossings(fine, root, coarse_links, drop_seam=False):
    return [
        coarse_links[4*root[site] + mu]
        if x[mu] % 2 and (not drop_seam or x[mu] + 1 != fine.shape[mu]) else ONE
        for site, x in enumerate(fine.coords)
        for mu in range(4)
    ]


def forest_kind(x, mu):
    parity = sum((v % 2) << a for a, v in enumerate(x))
    bit = 1 << mu
    if parity & (bit | (bit - 1)) == 0:
        return "forest"
    return "prescribed" if parity == bit else "free"


def check_reference(fine, coarse, root, lifted, links, mutant, frame):
    for site, x in enumerate(fine.coords):
        for mu in range(4):
            edge = 4*site + mu
            kind = forest_kind(x, mu)
            if kind == "forest":
                assert lifted[edge] == ONE
            elif kind == "prescribed":
                assert lifted[edge] == links[4*root[site] + mu]
            if all(v % 2 == 0 for v in x):
                assert mul(lifted[edge], lifted[4*fine.plus[site][mu]+mu]) == links[4*root[site]+mu]

    copied = curved = seam_curved = mutant_fails = 0
    for site, x in enumerate(fine.coords):
        for mu, nu in PAIRS:
            both = x[mu] % 2 and x[nu] % 2
            wanted = coarse.word(links, root[site], mu, nu) if both else ONE
            assert fine.word(lifted, site, mu, nu) == wanted
            copied += bool(both)
            curved += wanted != ONE
            mutant_fails += fine.word(mutant, site, mu, nu) != wanted
            if wanted != ONE and (x[mu] == fine.shape[mu]-1 or x[nu] == fine.shape[nu]-1):
                seam_curved += 1
    assert copied == 6*fine.size//4
    assert curved == (0, 0, 0, 24, 44)[frame]
    assert frame < 3 or seam_curved > 0
    return copied, curved, seam_curved, mutant_fails


def seed_directions(fine, type_name, seam_site, first_mark):
    if type_name == "hinge":
        edge = fine.plus[seam_site][0]
        directions = [ZERO] * (4*fine.size)
        directions[4*seam_site] = J
        directions[4*edge + 1] = adjoint(conjugate(first_mark), K)
        assert forest_kind(fine.coords[seam_site], 0) == "free"
        assert forest_kind(fine.coords[edge], 1) == "free"
        return directions
    directions = []
    for site, x in enumerate(fine.coords):
        for mu in range(4):
            p = (3*site + 7*mu) % 11
            if p < 3 and forest_kind(x, mu) == "free":
                directions.append((0, F(p+1, 7), F((-1)**(site+mu), 7), F(2-p, 7)))
            else:
                directions.append(ZERO)
    return directions


def left_jet(lifted, direction, edge, positive):
    field = lifted[edge]
    velocity = direction[edge]
    if not positive:
        field = conjugate(field)
        velocity = scale(-1, adjoint(field, velocity))
    return field, velocity, mul(velocity, field), scale(-norm_squared(velocity), field)


def differentiate_face(edges, field, direction):
    value, first, second = ONE, ZERO, ZERO
    curl, acceleration = ZERO, ZERO
    for j, edge in enumerate(edges):
        factor, incoming, factor_first, factor_second = left_jet(field, direction, edge, j < 2)
        transported = adjoint(value, incoming)
        acceleration = add(acceleration, add(mul(curl, transported),
                                             scale(-1, mul(transported, curl))))
        curl = add(curl, transported)
        second = add(add(mul(second, factor), scale(2, mul(first, factor_first))),
                     mul(value, factor_second))
        first = add(mul(first, factor), mul(value, factor_first))
        value = mul(value, factor)
    assert curl[0] == acceleration[0] == 0
    assert mul(first, conjugate(value)) == curl
    assert add(mul(second, conjugate(value)), scale(-1, mul(curl, curl))) == acceleration
    return value, first, second, curl, acceleration


def check_probe(fine, lifted, gauged, direction, rotated, transforms):
    digest = sha256()
    hessian = curl_norm = weighted = curvature = F(0)
    for site in range(fine.size):
        for mu, nu in PAIRS:
            face = fine.face(site, mu, nu)
            values = differentiate_face(face, lifted, direction)
            transformed = differentiate_face(face, gauged, rotated)
            assert transformed == tuple(adjoint(transforms[site], q) for q in values)
            value, _, second, curl, acceleration = values
            n2 = norm_squared(curl)
            face_weighted = n2 * value[0]
            face_curvature = -mul(acceleration, value)[0]
            assert -second[0] == face_weighted + face_curvature
            hessian -= second[0]
            curl_norm += n2
            weighted += face_weighted
            curvature += face_curvature
            digest.update((" ".join(str(v) for q in values for v in q) + "\n").encode("ascii"))
    return hessian, curl_norm, weighted, curvature, digest.hexdigest()


def run_shape(shape_id, extents):
    fine = Grid(extents)
    coarse = Grid(tuple(n//2 for n in extents))
    root = [coarse.index(tuple(x//2 for x in coord)) for coord in fine.coords]
    coarse_seam = coarse.index((coarse.shape[0]-1, coarse.shape[1]-1, 0, coarse.shape[3]-1))
    point = coarse.coords[coarse_seam]
    fine_seam = fine.index(tuple(2*x+y for x, y in zip(point, (1, 1, 1, 0))))
    h = extra_gauges(coarse)
    lifted_h = [h[i] for i in root]
    flat = {}
    pure_mutants = []
    for frame, mode in enumerate((0, 1, 2, 1, 2)):
        g = frames(coarse, mode)
        links = [ONE] * (4*coarse.size)
        first_mark = ONE
        if frame >= 3:
            first_mark = rotation(0, F(1, 29 if frame == 3 else 17))
            links[4*coarse_seam] = first_mark
        if frame == 4:
            links[4*coarse.plus[coarse_seam][0] + 1] = rotation(1, F(-1, 23))
        original = change_gauge(links, coarse, g)
        reoriented = change_gauge(original, coarse, h)
        if frame in (1, 2):
            assert mul(original[0], original[1]) != mul(original[1], original[0])
        u = replace_crossings(fine, root, original)
        uh = replace_crossings(fine, root, reoriented)
        assert uh == change_gauge(u, fine, lifted_h)
        wrong = replace_crossings(fine, root, original, drop_seam=True)
        counts = check_reference(fine, coarse, root, u, original, wrong, frame)
        if frame in (1, 2):
            pure_mutants.append(counts[-1])
        for type_name in ("dense", "hinge"):
            seed = seed_directions(fine, type_name, fine_seam, first_mark)
            direction = [adjoint(g[root[index//4]], value) for index, value in enumerate(seed)]
            rotated = [adjoint(h[root[index//4]], value) for index, value in enumerate(direction)]
            values = check_probe(fine, u, uh, direction, rotated, lifted_h)
            w, norm, weighted, curvature, _ = values
            if frame < 3:
                assert w == norm == weighted and curvature == 0
                if frame == 0:
                    flat[type_name] = w
                else:
                    assert flat[type_name] == w
            if type_name == "hinge":
                expected = 2*coarse.word(links, coarse_seam, 0, 1)[1]
                assert curvature == expected and (frame < 3 or expected > 0)
            print("CASE", shape_id, frame, type_name, 6*fine.size, *counts, *values)
    assert max(pure_mutants) > 0


if __name__ == "__main__":
    for shape_id, shape in enumerate(SHAPES):
        run_shape(shape_id, shape)
