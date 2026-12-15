"""Second R508 reader using exact Gaussian-rational matrix entries."""

from fractions import Fraction
from hashlib import sha256
from itertools import product


CZERO = (0, 0)
CONE = (1, 0)
MZERO = (CZERO, CZERO, CZERO, CZERO)
MID = (CONE, CZERO, CZERO, CONE)
POSITIVE = (True, True, False, False)
PAIRS = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def cadd(a, b):
    return (a[0]+b[0], a[1]+b[1])


def cscale(multiplier, a):
    return (multiplier*a[0], multiplier*a[1])


def cbar(value):
    return (value[0], -value[1])


def cmul(a, b):
    if a == CZERO or b == CZERO:
        return CZERO
    if a == CONE:
        return b
    if b == CONE:
        return a
    return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])


def mscale(multiplier, a):
    if multiplier == 0:
        return MZERO
    return tuple(cscale(multiplier, value) for value in a)


def madd(a, b):
    return tuple(cadd(x, y) for x, y in zip(a, b))


def mm(a, b):
    if a == MZERO or b == MZERO:
        return MZERO
    if a == MID:
        return b
    if b == MID:
        return a
    return (cadd(cmul(a[0], b[0]), cmul(a[1], b[2])),
            cadd(cmul(a[0], b[1]), cmul(a[1], b[3])),
            cadd(cmul(a[2], b[0]), cmul(a[3], b[2])),
            cadd(cmul(a[2], b[1]), cmul(a[3], b[3])))


def dag(a):
    return (cbar(a[0]), cbar(a[2]), cbar(a[1]), cbar(a[3]))


def product4(words):
    return mm(mm(words[0], words[1]), mm(words[2], words[3]))


def conjugator(a, x):
    return mm(mm(a, x), dag(a))


def matrix(s, x, y, z):
    return ((s, x), (y, z), (-y, z), (s, -x))


def coords(a):
    assert a[3] == cbar(a[0]) and a[2] == cscale(-1, cbar(a[1]))
    return (*a[0], *a[1])


def normalized_trace(a):
    trace = cadd(a[0], a[3])
    assert trace[1] == 0
    return Fraction(trace[0], 2)


def lie_norm_squared(a):
    return normalized_trace(mm(dag(a), a))


def rmat(axis, numerator, denominator):
    p = numerator
    q = denominator
    length2 = p*p + q*q
    parts = [Fraction(q*q-p*p, length2), 0, 0, 0]
    parts[axis+1] = Fraction(2*p*q, length2)
    return matrix(*parts)


MI = matrix(0, 1, 0, 0)
MJ = matrix(0, 0, 1, 0)
MK = matrix(0, 0, 0, 1)
UNITS = (MID, MI, MJ, MK, mscale(-1, MID), mscale(-1, MI), mscale(-1, MJ), mscale(-1, MK))


class Lattice:
    def __init__(self, sides):
        self.sides = sides
        self.sites = tuple(tuple(reversed(r)) for r in product(*(range(d) for d in reversed(sides))))
        self.successor = {}
        for site in self.sites:
            for d in range(4):
                p = list(site)
                p[d] = (p[d] + 1) % sides[d]
                self.successor[site, d] = tuple(p)

    def next(self, site, d):
        return self.successor[site, d]

    def face_edges(self, site, mu, nu):
        return ((site, mu), (self.next(site, mu), nu), (self.next(site, nu), mu), (site, nu))

    def plaquette(self, field, point, d, e):
        a, b, c, d = (field[key] for key in self.face_edges(point, d, e))
        return product4((a, b, dag(c), dag(d)))


def cell(site):
    return tuple(x//2 for x in site)


def coarse_tag(a):
    return 3*a[0] + 5*a[1] + 7*a[2] + 11*a[3]


def rotation_frame(site, mode):
    if mode == 0 or site == (0, 0, 0, 0):
        return MID
    if site == (1, 0, 0, 0):
        return MI if mode == 1 else rmat(0, 2, 3)
    if site == (0, 1, 0, 0):
        return MJ if mode == 1 else rmat(2, -3, 5)
    tag = coarse_tag(site)
    return mm(UNITS[(tag+2*mode) % 8], rmat((tag+mode) % 3, (tag+3*mode) % 5 - 2, 5))


def h_matrix(site):
    tag = coarse_tag(site)
    return mm(UNITS[(3*tag+1) % 8], rmat((tag+1) % 3, (2*tag+1) % 7 - 3, 9))


def gauge_links(field, lattice, roots):
    result = {}
    for key, u in field.items():
        point, d = key
        result[key] = mm(roots[point], mm(u, dag(roots[lattice.next(point, d)])))
    return result


def lifted_links(links, fine, drop_seam=False):
    result = {}
    for x, mu in fine.successor:
        y = fine.next(x, mu)
        crossing = cell(x) != cell(y)
        result[x, mu] = links[cell(x), mu] if crossing and (
            not drop_seam or y[mu] != 0) else MID
    return result


def edge_roles(site, mu):
    preceding_even = all(site[j] % 2 == 0 for j in range(mu))
    forest = site[mu] % 2 == 0 and preceding_even
    prescribed = site[mu] % 2 == 1 and all(site[j] % 2 == 0 for j in range(4) if j != mu)
    return forest, prescribed


def check_edges(fine, links, reference):
    for (x, d), u in reference.items():
        is_forest, is_prescribed = edge_roles(x, d)
        if is_forest:
            assert u == MID
        if is_prescribed:
            assert u == links[cell(x), d]
        if all(v % 2 == 0 for v in x):
            assert mm(u, reference[fine.next(x, d), d]) == links[cell(x), d]


def geometry_counts(fine, coarse, links, u, mutant):
    copied = curved = seam = mutant_fails = 0
    for x in fine.sites:
        first_roots = [cell(fine.next(x, mu)) for mu in range(4)]
        for mu, nu in PAIRS:
            both = first_roots[mu] != cell(x) and first_roots[nu] != cell(x)
            expected = coarse.plaquette(links, cell(x), mu, nu) if both else MID
            assert fine.plaquette(u, x, mu, nu) == expected
            copied += both
            curved += expected != MID
            seam += expected != MID and (fine.next(x, mu)[mu] == 0 or fine.next(x, nu)[nu] == 0)
            mutant_fails += fine.plaquette(mutant, x, mu, nu) != expected
    return copied, curved, seam, mutant_fails


def probe_matrices(fine, seam, first_mark, name):
    directions = dict.fromkeys(fine.successor, MZERO)
    if name == "hinge":
        entries = {(seam, 0): MJ, (fine.next(seam, 0), 1): conjugator(dag(first_mark), MK)}
        for (point, direction), value in entries.items():
            assert not any(edge_roles(point, direction))
            directions[point, direction] = value
        return directions
    for number, point in enumerate(fine.sites):
        for d in range(4):
            p = (3*number + 7*d) % 11
            forest, prescribed = edge_roles(point, d)
            if p <= 2 and not forest and not prescribed:
                directions[point, d] = matrix(0, Fraction(p+1, 7),
                                              Fraction((-1)**(number+d), 7), Fraction(2-p, 7))
    return directions


def oriented_data(field, variations):
    entries = {}
    for edge, a in field.items():
        x = variations[edge]
        inverse = dag(a)
        ix = mscale(-1, x)
        norm2 = lie_norm_squared(x)
        # Store reference, first insertion, right velocity, and |v|^2.
        entries[edge] = (
            (inverse, mm(inverse, ix), ix, norm2),
            (a, mm(x, a), conjugator(inverse, x), norm2),
        )
    return entries


def explicit_insertions(factors):
    raw = [entry[0] for entry in factors]
    active = [j for j, entry in enumerate(factors) if entry[1] != MZERO]
    word = product4(raw)
    if not active:
        return word, MZERO, MZERO, MZERO, MZERO
    first = MZERO
    second = mscale(-sum(factors[j][3] for j in active), word)
    for position, j in enumerate(active):
        inserted = list(raw)
        inserted[j] = factors[j][1]
        first = madd(first, product4(inserted))
        for k in active[position+1:]:
            inserted[k] = factors[k][1]
            second = madd(second, mscale(2, product4(inserted)))
            inserted[k] = raw[k]

    # A right velocity only sees factors later in the ordered product.
    suffix = MID
    right_velocity = MZERO
    right_acceleration = MZERO
    for u, _, y, _ in reversed(factors):
        transported = conjugator(dag(suffix), y)
        commutator = madd(mm(transported, right_velocity),
                          mscale(-1, mm(right_velocity, transported)))
        right_acceleration = madd(right_acceleration, commutator)
        right_velocity = madd(right_velocity, transported)
        suffix = mm(u, suffix)
    assert suffix == word
    velocity = conjugator(word, right_velocity)
    acceleration = conjugator(word, right_acceleration)
    assert mm(first, dag(word)) == velocity
    assert madd(mm(second, dag(word)), mscale(-1, mm(velocity, velocity))) == acceleration
    return word, first, second, velocity, acceleration


def read_probe(fine, field, changed, direction, doubled, rotation):
    raw = oriented_data(field, direction)
    gauged = oriented_data(changed, doubled)
    digest = sha256()
    hessian = curl = weighted = curvature = Fraction(0)
    for x in fine.sites:
        for mu, nu in PAIRS:
            keys = fine.face_edges(x, mu, nu)
            native = explicit_insertions([raw[key][p] for key, p in zip(keys, POSITIVE)])
            rotated = explicit_insertions([gauged[key][p] for key, p in zip(keys, POSITIVE)])
            assert rotated == tuple(conjugator(rotation[x], a) for a in native)
            word, _, derivative2, velocity, acceleration = native
            cost2 = -normalized_trace(derivative2)
            stiffness = lie_norm_squared(velocity)
            curv = -normalized_trace(mm(acceleration, word))
            corrected = stiffness * normalized_trace(word)
            assert cost2 == corrected + curv
            hessian += cost2
            curl += stiffness
            weighted += corrected
            curvature += curv
            digest.update((" ".join(str(v) for a in native for v in coords(a)) + "\n").encode("ascii"))
    return hessian, curl, weighted, curvature, digest.hexdigest()


def read_geometry(shape_id, extents):
    fine = Lattice(extents)
    coarse = Lattice(tuple(a//2 for a in extents))
    n0, n1, _, n3 = coarse.sides
    seam = (n0-1, n1-1, 0, n3-1)
    seam_fine = (2*n0-1, 2*n1-1, 1, 2*n3-2)
    h = {x: h_matrix(x) for x in coarse.sites}
    fine_h = {x: h[cell(x)] for x in fine.sites}
    flat = {}
    pure_mutants = []
    for frame in range(5):
        mode = (0, 1, 2, 1, 2)[frame]
        g = {x: rotation_frame(x, mode) for x in coarse.sites}
        base = dict.fromkeys(coarse.successor, MID)
        if frame == 3 or frame == 4:
            base[seam, 0] = rmat(0, 1, 29 if frame == 3 else 17)
        if frame == 4:
            base[coarse.next(seam, 0), 1] = rmat(1, -1, 23)
        links = gauge_links(base, coarse, g)
        changed = gauge_links(links, coarse, h)
        if frame == 1 or frame == 2:
            a, b = (links[(0, 0, 0, 0), i] for i in (0, 1))
            assert mm(a, b) != mm(b, a)
        field = lifted_links(links, fine)
        rotated = lifted_links(changed, fine)
        assert gauge_links(field, fine, fine_h) == rotated
        check_edges(fine, links, field)
        wrong = lifted_links(links, fine, drop_seam=True)
        counts = geometry_counts(fine, coarse, links, field, wrong)
        assert counts[0] == 6*len(fine.sites)//4
        assert counts[1] == (0, 0, 0, 24, 44)[frame]
        assert frame <= 2 or counts[2] > 0
        if frame in (1, 2):
            pure_mutants.append(counts[-1])

        for name in ("dense", "hinge"):
            seed = probe_matrices(fine, seam_fine, base[seam, 0], name)
            direction = {edge: conjugator(g[cell(edge[0])], u) for edge, u in seed.items()}
            transformed = {edge: conjugator(h[cell(edge[0])], u) for edge, u in direction.items()}
            result = read_probe(fine, field, rotated, direction, transformed, fine_h)
            hessian, norm, weighted, curv, _ = result
            if frame == 0:
                flat[name] = hessian
            if frame < 3:
                assert flat[name] == hessian == norm == weighted and curv == 0
            if name == "hinge":
                assert curv == 2*coarse.plaquette(base, seam, 0, 1)[0][1]
                assert frame < 3 or curv > 0
            print("CASE", shape_id, frame, name, 6*len(fine.sites), *counts, *result)
    assert max(pure_mutants) > 0


if __name__ == "__main__":
    for shape_id, shape in enumerate(((4, 4, 4, 4), (4, 6, 4, 4))):
        read_geometry(shape_id, shape)
