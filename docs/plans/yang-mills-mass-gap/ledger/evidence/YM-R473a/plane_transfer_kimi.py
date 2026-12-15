import sys
from math import gcd

PLANE_SITES = 4
STATES = 32
MATRIX_SIZE = STATES * STATES
ALLOCATIONS = (
    "off", "flat", "xstripe", "zstripe",
    "checker", "spike", "sparse", "mixed",
)


def allocation_value(name, x, y, z):
    if name == "off":
        return 0
    if name == "flat":
        return 2
    if name == "xstripe":
        return 1 + x
    if name == "zstripe":
        return 3 * z
    if name == "checker":
        return 1 + ((x + y + z) & 1)
    if name == "spike":
        return 3 if (x, y, z) == (0, 0, 0) else 1
    if name == "sparse":
        if (x, y, z) == (0, 0, 0):
            return 3
        if (x, y, z) == (1, 1, 1):
            return 2
        return 0
    if name == "mixed":
        return (17 * x + 5 * y + 11 * z + 3 * x * y) % 4
    raise ValueError(name)


def make_grid(shape, allocation):
    nx, ny, nz = shape
    return tuple(
        tuple(
            tuple(allocation_value(allocation, x, y, z) for z in range(nz))
            for y in range(ny)
        )
        for x in range(nx)
    )


def build_plane_geometry():
    # Site index is s = 2*y + z.  The fixed tree edges are y at s=0,
    # y at s=1, and z at s=0.  They connect (1,0)-(0,0)-(0,1)-(1,1).
    variable_edges = (
        ("y", 2), ("y", 3), ("z", 1), ("z", 2), ("z", 3),
    )
    states = []
    for representative in range(STATES):
        ay = 0
        az = 0
        for bit, (kind, s) in enumerate(variable_edges):
            if (representative >> bit) & 1:
                if kind == "y":
                    ay |= 1 << s
                else:
                    az |= 1 << s
        p = 0
        for s in range(PLANE_SITES):
            curvature = (
                ((ay >> s) & 1)
                ^ ((az >> (s ^ 2)) & 1)
                ^ ((ay >> (s ^ 1)) & 1)
                ^ ((az >> s) & 1)
            )
            if curvature:
                p |= 1 << s
        states.append((ay, az, p))

    # A crossing plaquette associated with an in-plane edge has the two
    # crossing site signs and the corresponding edge in both adjacent slices.
    crossing_masks = []
    for b in range(16):
        z_mask = 0
        y_mask = 0
        for s in range(PLANE_SITES):
            bs = (b >> s) & 1
            if bs ^ ((b >> (s ^ 1)) & 1):
                z_mask |= 1 << s
            if bs ^ ((b >> (s ^ 2)) & 1):
                y_mask |= 1 << s
        crossing_masks.append((z_mask << 8) | (y_mask << 12))

    # Face groups: current yz, next yz, crossing xz, crossing xy.
    base_masks = []
    for ay, az, p in states:
        for next_ay, next_az, next_p in states:
            base_masks.append(
                p
                | (next_p << 4)
                | ((az ^ next_az) << 8)
                | ((ay ^ next_ay) << 12)
            )

    # Unit-cube incidences, rather than separately postulated plaquette
    # coefficients.  For cube s, the opposite y and z faces are obtained by
    # toggling the corresponding coordinate bit.
    cube_faces = []
    face_cubes = [[] for _ in range(16)]
    for s in range(PLANE_SITES):
        faces = (
            s,
            4 + s,
            8 + s,
            8 + (s ^ 2),
            12 + s,
            12 + (s ^ 1),
        )
        cube_faces.append(faces)
        for face in faces:
            face_cubes[face].append(s)

    return states, crossing_masks, base_masks, cube_faces, face_cubes


(
    PLANE_STATES,
    CROSSING_MASKS,
    BASE_MASKS,
    CUBE_FACES,
    FACE_CUBES,
) = build_plane_geometry()


def trace_two(a, b):
    total = 0
    for i in range(STATES):
        ai = i * STATES
        for j in range(STATES):
            total += a[ai + j] * b[j * STATES + i]
    return total


def trace_three(a, b, c):
    product = [0] * MATRIX_SIZE
    for i in range(STATES):
        pi = i * STATES
        for j in range(STATES):
            aij = a[pi + j]
            bj = j * STATES
            for k in range(STATES):
                product[pi + k] += aij * bj_value(b, bj + k)
    return trace_two(product, c)


def bj_value(matrix, index):
    return matrix[index]


class PlaneTransfer:
    def __init__(self, q_numerator, q_denominator):
        self.qn = q_numerator
        self.qd = q_denominator
        self.table_cache = {}
        self.matrix_cache = {}
        self.value_cache = {}

    def coefficient_tables(self, row):
        cached = self.table_cache.get(row)
        if cached is not None:
            return cached

        coefficients = [
            sum(row[cube] for cube in FACE_CUBES[face])
            for face in range(16)
        ]
        tables = []
        for group in range(4):
            table = []
            for mask in range(16):
                table.append(sum(
                    coefficients[4 * group + bit]
                    for bit in range(4)
                    if (mask >> bit) & 1
                ))
            tables.append(table)
        tables = tuple(tables)
        self.table_cache[row] = tables
        return tables

    def matrices(self, row):
        cached = self.matrix_cache.get(row)
        if cached is not None:
            return cached

        tables = self.coefficient_tables(row)
        t0, t1, t2, t3 = tables
        max_energy = 6 * sum(row)
        powers = [
            self.qn ** energy * self.qd ** (max_energy - energy)
            for energy in range(max_energy + 1)
        ]

        root_fixed = [0] * MATRIX_SIZE
        root_free = [0] * MATRIX_SIZE

        for index, base_mask in enumerate(BASE_MASKS):
            fixed_sum = 0
            full_sum = 0
            for b, crossing_mask in enumerate(CROSSING_MASKS):
                mask = base_mask ^ crossing_mask
                energy = (
                    t0[mask & 15]
                    + t1[(mask >> 4) & 15]
                    + t2[(mask >> 8) & 15]
                    + t3[(mask >> 12) & 15]
                )
                term = powers[energy]
                full_sum += term
                if (b & 1) == 0:
                    fixed_sum += term
            root_fixed[index] = fixed_sum
            root_free[index] = full_sum

        common_power = self.qd ** max_energy
        # The first L-1 slabs average eight crossing signs with the root
        # fixed.  The closing slab averages all sixteen and carries the root
        # holonomy.  Each matrix is also divided by the 32 slice orbit reps.
        fixed_denominator = 8 * STATES * common_power
        free_denominator = 16 * STATES * common_power
        result = (
            (root_fixed, fixed_denominator),
            (root_free, free_denominator),
        )
        self.matrix_cache[row] = result
        return result

    def value(self, rows):
        rows = tuple(rows)
        cached = self.value_cache.get(rows)
        if cached is not None:
            return cached

        length = len(rows)
        matrices = []
        denominators = []
        for x, row in enumerate(rows):
            pair = self.matrices(row)
            matrix, denominator = pair[1 if x == length - 1 else 0]
            matrices.append(matrix)
            denominators.append(denominator)

        if length == 2:
            numerator = trace_two(matrices[0], matrices[1])
        elif length == 3:
            numerator = trace_three(matrices[0], matrices[1], matrices[2])
        else:
            raise ValueError("transfer length must be two or three")

        denominator = 1
        for factor in denominators:
            denominator *= factor

        divisor = gcd(numerator, denominator)
        numerator //= divisor
        denominator //= divisor
        if not 0 < numerator <= denominator:
            raise AssertionError("invalid Haar-mean normalization")

        result = (numerator, denominator)
        self.value_cache[rows] = result
        return result


def base_rows(grid):
    return tuple(
        tuple(grid[x][y][z] for y in range(2) for z in range(2))
        for x in range(len(grid))
    )


def repeated_rows(grid, original_rows, axis, index):
    nx = len(grid)
    if axis == "x":
        row = original_rows[index]
        return tuple(row for _ in range(nx))
    if axis == "y":
        return tuple(
            tuple(grid[x][index][z] for _y in range(2) for z in range(2))
            for x in range(nx)
        )
    if axis == "z":
        return tuple(
            tuple(grid[x][y][index] for y in range(2) for _z in range(2))
            for x in range(nx)
        )
    raise ValueError(axis)


def uniform_rows(nx, value):
    row = (value, value, value, value)
    return tuple(row for _ in range(nx))


def compare_power_product(base, exponent, factors):
    left_numerator = base[0] ** exponent
    left_denominator = base[1] ** exponent
    right_numerator = 1
    right_denominator = 1
    for numerator, denominator in factors:
        right_numerator *= numerator
        right_denominator *= denominator

    left = left_numerator * right_denominator
    right = right_numerator * left_denominator
    if left < right:
        return "LT"
    if left == right:
        return "EQ"
    return "GT"


def process(shape, q_numerator, q_denominator, q_label, output):
    nx, ny, nz = shape
    volume = nx * ny * nz

    for allocation in ALLOCATIONS:
        grid = make_grid(shape, allocation)
        original_rows = base_rows(grid)
        variants = [("base", original_rows)]

        for axis, length in (("x", nx), ("y", ny), ("z", nz)):
            for index in range(length):
                variants.append((
                    "%s%d" % (axis, index),
                    repeated_rows(grid, original_rows, axis, index),
                ))
        for value in range(4):
            variants.append(("u%d" % value, uniform_rows(nx, value)))

        transfer = PlaneTransfer(q_numerator, q_denominator)
        values = {}
        for variant, rows in variants:
            numerator, denominator = transfer.value(rows)
            values[variant] = (numerator, denominator)
            output.write(
                "Z %d %d %d %s %s %s %d %d\n"
                % (
                    nx, ny, nz, q_label, allocation, variant,
                    numerator, denominator,
                )
            )

        for axis, length in (("x", nx), ("y", ny), ("z", nz)):
            factors = [
                values["%s%d" % (axis, index)] for index in range(length)
            ]
            relation = compare_power_product(values["base"], length, factors)
            output.write(
                "SLAB %d %d %d %s %s %s %s\n"
                % (nx, ny, nz, q_label, allocation, axis, relation)
            )

        cube_factors = []
        for x in range(nx):
            for y in range(ny):
                for z in range(nz):
                    cube_factors.append(values["u%d" % grid[x][y][z]])
        relation = compare_power_product(values["base"], volume, cube_factors)
        output.write(
            "CUBE %d %d %d %s %s %s\n"
            % (nx, ny, nz, q_label, allocation, relation)
        )


def main():
    output = sys.stdout
    for shape in ((3, 2, 2), (2, 2, 2)):
        for q_numerator, q_denominator, q_label in (
            (1, 2, "1/2"),
            (2, 3, "2/3"),
        ):
            process(shape, q_numerator, q_denominator, q_label, output)


if __name__ == "__main__":
    main()
