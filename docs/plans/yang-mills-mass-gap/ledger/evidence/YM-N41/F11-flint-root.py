"""Native FLINT acceleration of the existing F3 homogeneous root transform."""
from fractions import Fraction
from functools import lru_cache
from math import factorial, lcm, prod
import subprocess

import product_simplex_bernstein as psb


def require(condition, message):
    if not condition:
        raise ValueError(message)


@lru_cache(maxsize=12)
def homogeneous_matrix(vertices, degree, group):
    layouts, positions, widths, _ = psb.index_layout(degree)
    width = widths[group]
    matrix = [0]*(width*width)
    # The same layout indexes both control exponents and source monomials.
    # Source monomial exponents are the last d entries, with leading slack.
    for column, index in enumerate(layouts[group]):
        for control, value in psb.homogeneous_transform(vertices, degree, index[1:]):
            row = positions[group][control]
            matrix[row*width+column] = value
    return tuple(matrix)


def multiply(helper, transform, data, width, other):
    require(len(transform) == width*width and len(data) == width*other, "matrix shape")
    payload = (f"{width} {width} {other}\n"
               + "\n".join(map(str, transform)) + "\n"
               + "\n".join(map(str, data)) + "\n")
    result = subprocess.run([str(helper)], input=payload, text=True, capture_output=True,
                            timeout=120, check=False)
    require(result.returncode == 0, f"FLINT helper exit {result.returncode}: {result.stderr[:200]}")
    output = result.stdout.splitlines()
    require(len(output) == width*other, "FLINT output shape")
    return [int(value) for value in output]


def convert(polynomial, vertices, degree, helper):
    """Exactly match F3 convert, changing only the integer linear algebra."""
    require(degree == 8, "registered FLINT path is cap-two degree eight")
    require(len(vertices) == 3 and all(type(x) is int for group in vertices for v in group for x in v),
            "integer product root vertices required")
    layouts, positions, widths, strides = psb.index_layout(degree)
    size = prod(widths)
    require(widths == (9,45,165) and size == 66825, "registered cap-two array")
    scale = lcm(*(Fraction(value).denominator for value in polynomial.values()))
    data = [0]*size
    for exponents, value in polynomial.items():
        require(len(exponents) == 6 and min(exponents) >= 0, "power key")
        index = 0
        for g in range(3):
            powers = exponents[psb.OFFSETS[g]:psb.OFFSETS[g+1]]
            require(sum(powers) <= degree, "separate group degree")
            index += positions[g][(degree-sum(powers), *powers)]*strides[g]
        integer = Fraction(value)*scale
        require(integer.denominator == 1, "integer common scale")
        data[index] = int(integer)

    for group, width in enumerate(widths):
        stride = strides[group]
        block = width*stride
        other = size//width
        # Bring the transformed group axis to the leading matrix index.
        gathered = []
        for i in range(width):
            for start in range(0, size, block):
                begin = start + i*stride
                gathered.extend(data[begin:begin+stride])
        matrix = homogeneous_matrix(vertices[group], degree, group)
        converted = multiply(helper, matrix, gathered, width, other)
        del gathered
        # Restore the original product layout after each mode multiplication.
        cursor = 0
        for i in range(width):
            for start in range(0, size, block):
                begin = start+i*stride
                data[begin:begin+stride] = converted[cursor:cursor+stride]
                cursor += stride
        require(cursor == size, "tensor scatter coverage")
        del converted
    return psb.Controls(degree, tuple(data), scale*factorial(degree)**3)
