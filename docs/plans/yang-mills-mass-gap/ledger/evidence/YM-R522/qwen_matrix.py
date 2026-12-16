"""Offline model complex matrix kernels for R522."""

import math

def mul(a, b):
    """Multiply two 2x2 complex matrices represented as nested tuples."""
    return (
        (a[0][0] * b[0][0] + a[0][1] * b[1][0],
         a[0][0] * b[0][1] + a[0][1] * b[1][1]),
        (a[1][0] * b[0][0] + a[1][1] * b[1][0],
         a[1][0] * b[0][1] + a[1][1] * b[1][1])
    )

def dagger(a):
    """Return the Hermitian (conjugate transpose) of a 2x2 complex matrix."""
    return (
        (a[0][0].conjugate(), a[1][0].conjugate()),
        (a[0][1].conjugate(), a[1][1].conjugate())
    )

def face_cost(a, b, c, d):
    ab = mul(a, b)
    c_star = dagger(c)
    d_star = dagger(d)
    word = mul(mul(ab, c_star), d_star)
    return 1.0 - (word[0][0] + word[1][1]).real / 2.0

def left_step(u, axis, h):
    """Left-multiply u by exp(i * h * sigma_axis)."""
    if axis == 0:
        sigma = ((0, 1), (1, 0))
    elif axis == 1:
        sigma = ((0, -1j), (1j, 0))
    elif axis == 2:
        sigma = ((1, 0), (0, -1))
    else:
        raise ValueError("axis must be 0, 1, or 2")

    cos_h = math.cos(h)
    sin_h = math.sin(h)

    return (
        (cos_h * u[0][0] + 1j * sin_h * sigma[0][0] * u[0][0] +
         1j * sin_h * sigma[0][1] * u[1][0],
         cos_h * u[0][1] + 1j * sin_h * sigma[0][0] * u[0][1] +
         1j * sin_h * sigma[0][1] * u[1][1]),
        (cos_h * u[1][0] + 1j * sin_h * sigma[1][0] * u[0][0] +
         1j * sin_h * sigma[1][1] * u[1][0],
         cos_h * u[1][1] + 1j * sin_h * sigma[1][0] * u[0][1] +
         1j * sin_h * sigma[1][1] * u[1][1])
    )
