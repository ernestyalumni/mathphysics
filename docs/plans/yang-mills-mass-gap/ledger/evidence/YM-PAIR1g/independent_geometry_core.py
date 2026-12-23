"""Reference integer geometry only. Derives face corner sets and both centers."""
from itertools import combinations, product


def need(test, message):
    if not test:
        raise ValueError(message)


def gram(vertex):
    p, q, w = vertex
    lengths = p * p, q * q + w * w
    return max(lengths), min(lengths), p * q


def analytic(vertex):
    large, small, _ = gram(vertex)
    return large >= 427 or small >= 250


def fold(vertex):
    p, q, w = vertex
    if p < 0:
        p, q = -p, -q
    return p, q, abs(w)


def rectangular_vertices():
    vertices = set()
    for i in range(11):
        extent = i + 1 if i < 8 else 7
        for j, k in product(range(-extent, extent + 1), range(extent + 1)):
            vertices.add((2 * i, 2 * j, 2 * k))
    for i in range(10):
        top = 2 * i + 3 if i < 8 else 15
        for q, w in product(range(-top, top + 1, 2), range(1, top + 1, 2)):
            vertices.add((2 * i + 1, q, w))
    need(len(vertices) == 1708, "rectangular count")
    return vertices


def chosen_cubes():
    cubes = set()
    for i, j, k in product(range(11), range(-8, 8), range(8)):
        a = max(j, -j - 1)
        a2 = a * a + k * k
        if a2 <= (i + 1) ** 2 and 3844 * a2 <= 240100:
            cubes.add((i, j, k))
    return cubes


def corners(cube):
    return {
        tuple(2 * (a + b) for a, b in zip(cube, bits))
        for bits in product((0, 1), repeat=3)
    }


def face_sets(cubes):
    faces = set()
    for cube in cubes:
        vertices = corners(cube)
        for axis in range(3):
            for side in (0, 1):
                plane = 2 * (cube[axis] + side)
                face = tuple(sorted(v for v in vertices if v[axis] == plane))
                need(len(face) == 4, "face corner count")
                faces.add(face)
    return faces


def squared_distance(vertex, other):
    return sum((x - y) ** 2 for x, y in zip(vertex, other))


def determinant_of_tet(tet):
    a, b, c = (tuple(q - p for p, q in zip(tet[0], v)) for v in tet[1:])
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def tetrahedra(faces):
    tets = set()
    for face in faces:
        fixed = [axis for axis in range(3) if len({v[axis] for v in face}) == 1]
        need(len(fixed) == 1, "face orientation")
        axis = fixed[0]
        need(all(sum(v[a] for v in face) % 4 == 0 for a in range(3)),
             "integral face midpoint")
        midpoint = tuple(sum(v[a] for v in face) // 4 for a in range(3))
        centers = [
            tuple(x + (side if a == axis else 0) for a, x in enumerate(midpoint))
            for side in (-1, 1)
        ]
        edges = [
            (left, right) for left, right in combinations(face, 2)
            if squared_distance(left, right) == 4
        ]
        need(len(edges) == 4, "four face edges")
        for edge in edges:
            tet = tuple(sorted([*centers, *edge]))
            need(len(set(tet)) == 4, "distinct tetrahedron vertices")
            need(tet not in tets, "duplicate tetrahedron")
            distances = sorted(squared_distance(v, w) for v, w in combinations(tet, 2))
            need(distances == [3, 3, 3, 3, 4, 4], "tetrahedron side metric")
            need(abs(determinant_of_tet(tet)) == 4, "tetrahedron determinant")
            # In delta units the circumcenter is the centroid; its squared
            # radius 5/4 becomes 5 h^2/16 in physical units.
            center4 = tuple(sum(v[a] for v in tet) for a in range(3))
            need(all(sum((4 * v[a] - center4[a]) ** 2 for a in range(3)) == 20
                     for v in tet), "tetrahedron circumradius")
            tets.add(tet)
    need(len(tets) == 4 * len(faces), "tetrahedra per face")
    return tets


def bbox_kept(tet):
    lo = tuple(min(v[a] for v in tet) for a in range(3))
    hi = tuple(max(v[a] for v in tet) for a in range(3))
    if hi[0] < 0 or 31 * lo[0] > 640 or hi[2] < 0:
        return False
    minabs_u = 0 if lo[1] <= 0 <= hi[1] else min(abs(lo[1]), abs(hi[1]))
    min_v = max(lo[2], 0)
    return (
        961 * (minabs_u ** 2 + min_v ** 2)
        <= min(961 * hi[0] ** 2, 409600, 240100)
    )


def build():
    rectangle = rectangular_vertices()
    cubes = chosen_cubes()
    faces = face_sets(cubes)
    all_tets = tetrahedra(faces)
    kept_tets = {tet for tet in all_tets if bbox_kept(tet)}
    raw_vertices = set(v for tet in kept_tets for v in tet)
    need(all(len({x % 2 for x in v}) == 1 for v in raw_vertices),
         "lattice parity")
    missing_rectangle = {
        v for v in raw_vertices if not analytic(v) and fold(v) not in rectangle
    }
    rectangle_live = {v for v in rectangle if not analytic(v)}
    cover_live = {v for v in raw_vertices if not analytic(v)}
    rectangle_keys = {gram(v) for v in rectangle_live}
    cover_keys = {gram(v) for v in cover_live}
    need(not missing_rectangle, "unscreened vertex absent from folded rectangle")
    need(cover_keys <= rectangle_keys, "key containment")
    return {
        "rectangle": rectangle,
        "rectangle_live": rectangle_live,
        "rectangle_keys": rectangle_keys,
        "cubes": cubes,
        "faces": faces,
        "all_tets": all_tets,
        "kept_tets": kept_tets,
        "vertices": raw_vertices,
        "cover_live": cover_live,
        "cover_keys": cover_keys,
    }
