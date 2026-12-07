"""Independent local Wilson staple check and radial integration of the time chain."""
from itertools import product
from math import cos, factorial, pi, sin
import numpy as np
from numpy.polynomial.legendre import leggauss


I = np.array([1., 0., 0., 0.])


def mul(q, u):
    return np.r_[q[0]*u[0]-q[1:]@u[1:], q[0]*u[1:]+u[0]*q[1:]+np.cross(q[1:],u[1:])]


def adj(q):
    return q * np.array([1, -1, -1, -1])


def shift(site, axis, direction):
    v = list(site)
    v[axis] = (v[axis] + direction) % 4
    return tuple(v)


def oriented(site, axis, direction):
    end = shift(site, axis, direction)
    return ((site if direction > 0 else end, axis), direction), end


def loops():
    origin = (0, 0, 0)
    faces = []
    for axis, direction in product([1, 2], [-1, 1]):
        path = []
        current = origin
        for a, d in [(0,1), (axis,direction), (0,-1), (axis,-direction)]:
            edge, current = oriented(current, a, d)
            path.append(edge)
        assert current == origin
        faces.append(path)
    return faces


def action(path, cfg):
    value = I
    for edge, sign in path:
        q = cfg.get(edge, I)
        value = mul(value, q if sign == 1 else adj(q))
    return value[0]


def check_geometry():
    faces = loops()
    assert len({e for face in faces for e, _ in face[1:]}) == 12
    central = faces[0][0][0]
    points = np.eye(4).tolist() + [[0.5]*4]
    settings = 0
    for j, face in enumerate(faces):
        for edited, _ in face[1:]:
            for sign in [-1, 1]:
                cfg = {edited: sign*I}
                other = [i for i in range(4) if i != j]
                for i, theta in zip(other, [0., 2*pi/3, -2*pi/3]):
                    edge, orientation = faces[i][1]
                    cfg[edge] = np.array([cos(theta), sin(theta)*orientation, 0., 0.])
                for q in points:
                    cfg[central] = np.array(q)
                    assert abs(sum(action(p, cfg) for p in faces) - sign*q[0]) < 1e-14
                    assert abs(action(faces[other[0]], cfg)-q[0]) < 1e-15
                settings += 1
    print(f'four oriented faces, twelve distinct neighbors, {settings} signed edits, {len(points)} target values per edit')


def grid(size):
    gx, gw = leggauss(size)
    th = pi/4*(gx+1)
    w = pi/4*gw*2/pi*np.sin(th)**2
    return np.r_[np.cos(th),-np.cos(th)], np.r_[w,w]


def kernel(t, x, w):
    radial = np.sqrt(1-x*x)
    v = t * radial[:,None] * radial[None,:]
    k = np.exp(t*x[:,None]*x[None,:]) * np.sinh(v)/v
    z = w @ np.exp(t*x)
    return k*w[None,:]/z


def spectral(s, t, n):
    def bessel(d, x):
        term = (x/2)**d/factorial(d)
        total = term
        for j in range(1, 80):
            term *= x*x/(4*j*(d+j))
            total += term
        return total
    result = 0.
    for d in range(2, 34, 2):
        coefficient = (-1)**(d//2-1)*4*d*d/(pi*(d*d-1))
        result += coefficient*bessel(d,s)/bessel(1,s)*(bessel(d,t)/bessel(1,t))**n
    return result


def check_quadrature():
    x, w = grid(64)
    I0 = np.ones(len(x))
    for s,t in [(0.18,0.18), (0.2,3.), (2.,16.)]:
        k = kernel(t, x, w)
        assert np.max(np.abs(k@I0-I0)) < 3e-14
        f = np.sinh(s*x)/(w@np.exp(s*x))
        error = 0.
        for n in range(24):
            assert np.min(f*x) > -2e-16
            error = max(error, abs(w@np.abs(f)-spectral(s,t,n)))
            f = k@f
        assert error < 3e-14
        print(f's={s:g} t={t:g} direct Haar chain vs character series, n=0..23, max error {error:.2g}')
    # Same fixed endpoint at both sides of a genuine finite bridge, with the
    # seven interior sites carrying just one nonzero external field.
    s,t=0.8,1.4
    k=kernel(t,x,w)
    pin=np.exp(t*x)/(w@np.exp(t*x))
    h=pin.copy()
    for _ in range(3):
        h=k@h
    plus=h*h*np.exp(s*x)
    minus=h*h*np.exp(-s*x)
    midpoint_tv=(w@np.abs(plus/(w@plus)-minus/(w@minus)))/2
    for _ in range(16):
        h=k@h
    plus=h*h*np.exp(s*x)
    minus=h*h*np.exp(-s*x)
    long_tv=(w@np.abs(plus/(w@plus)-minus/(w@minus)))/2
    ref=spectral(s,t,0)
    assert abs(long_tv-ref) < 1e-13 and abs(midpoint_tv-ref)>1e-7
    print(f'fixed equal endpoint bridge: radius 4 TV {midpoint_tv:.10f}, radius 20 {long_tv:.10f}, bulk {ref:.10f}')


if __name__ == '__main__':
    check_geometry()
    check_quadrature()
