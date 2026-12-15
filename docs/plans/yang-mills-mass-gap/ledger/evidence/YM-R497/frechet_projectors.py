"""Locally generated spectral-projector derivative with tuple arithmetic fixed."""
import math


def mul(a, b):
    return (a[0]*b[0] + a[1]*b[2],
            a[0]*b[1] + a[1]*b[3],
            a[2]*b[0] + a[3]*b[2],
            a[2]*b[1] + a[3]*b[3])


def frechet(q, v):
    a, b, c, d = q
    x, y, z = v
    w = (1j*z, y+1j*x, -y+1j*x, -1j*z)
    ell = math.hypot(b, c, d)
    if ell == 0:
        if a <= 0:
            raise ValueError("Principal logarithm requires a > 0 when ell == 0")
        return w
    r = math.atan2(ell, a)
    n = (d/ell, (b-1j*c)/ell, (b+1j*c)/ell, -d/ell)
    identity = (1, 0, 0, 1)
    p = tuple((i+k)/2 for i, k in zip(identity, n))
    q_projector = tuple((i-k)/2 for i, k in zip(identity, n))
    pw = mul(p, w)
    qw = mul(q_projector, w)
    pwp = mul(pw, p)
    qwq = mul(qw, q_projector)
    pwq = mul(pw, q_projector)
    qwp = mul(qw, p)
    return tuple((a+1j*ell)*pp + (a-1j*ell)*qq + (ell/r)*(pq+qp)
                 for pp, qq, pq, qp in zip(pwp, qwq, pwq, qwp))
