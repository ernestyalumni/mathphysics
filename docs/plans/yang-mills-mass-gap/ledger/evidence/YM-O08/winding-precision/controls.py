"""Independent rational references for the Rust interval and quaternion operations."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import nextafter
from random import Random
from struct import pack, unpack
import subprocess


def encode(value):
    return pack(">d", value).hex()


def decode(bits):
    return unpack(">d", bytes.fromhex(bits))[0]


def exact_half_trace(line):
    """Multiply the four real components exactly in the observer's Pauli convention."""
    a, b, c, d = map(Fraction, (1, 0, 0, 0))
    for link in line:
        w, x, y, z = map(Fraction.from_float, link)
        a, b, c, d = (
            a*w - b*x - c*y - d*z,
            a*x + b*w - c*z + d*y,
            a*y + c*w - d*x + b*z,
            a*z + d*w - b*y + c*x,
        )
    return a


def path_case(name, paths, expected_sign=None):
    reference = sum(map(exact_half_trace, paths))
    if expected_sign is not None:
        assert (reference > 0) - (reference < 0) == expected_sign
    words = [encode(x) for path in paths for link in path for x in link]
    command = f"sum {len(paths)} {len(paths[0])} " + " ".join(words)
    return command, reference, name


def cases():
    small = float.fromhex("0x0.0000000000001p-1022")
    scales = [
        0., small, -small, 1., -1., .5, nextafter(1., 2.), nextafter(1., 0.),
        2.**-53, 2.**-52, -.3,
    ]
    for a, b, op in product(scales, scales, ("add", "sub", "mul")):
        x, y = Fraction.from_float(a), Fraction.from_float(b)
        value = {"add": x+y, "sub": x-y, "mul": x*y}[op]
        yield f"{op} {encode(a)} {encode(b)}", value, "primitive"

    one = (1., 0., 0., 0.)
    minus = (-1., 0., 0., 0.)
    x = (0., 1., 0., 0.)
    y = (0., 0., 1., 0.)
    z = (0., 0., 0., 1.)
    yield path_case("positive", [[one, one]], 1)
    yield path_case("negative", [[minus, one]], -1)
    yield path_case("exact-zero", [[one], [minus]], 0)
    yield path_case("noncommute-XYZ", [[x, y, z]], 1)
    yield path_case("noncommute-YXZ", [[y, x, z]], -1)
    yield path_case("small-positive", [[one], [(nextafter(-1., 0.), 0., 0., 0.)]], 1)
    yield path_case("small-negative", [[one], [(nextafter(-1., -2.), 0., 0., 0.)]], -1)

    rng = Random(20261201)
    for length in (2, 4, 8, 12):
        for _ in range(30):
            paths = [
                [tuple(rng.uniform(-1., 1.) for _ in range(4)) for _ in range(length)]
                for _ in range(3)
            ]
            yield path_case("random", paths)


def verify_controls(observer):
    suite = list(cases())
    payload = ("\n".join(command for command, _, _ in suite) + "\n").encode()
    result = subprocess.run([observer, "controls"], input=payload, capture_output=True, check=True)
    lines = result.stdout.decode().splitlines()
    if len(lines) != len(suite):
        raise ValueError("incomplete interval control output")
    for (_, reference, name), row in zip(suite, lines):
        lo, hi = (Fraction.from_float(decode(v)) for v in row.split())
        if not lo <= reference <= hi:
            raise ValueError(f"{name} lost its exact reference")
        if name in {"positive", "noncommute-XYZ"} and lo <= 0:
            raise ValueError(f"{name} failed to certify positive")
        if name in {"negative", "noncommute-YXZ"} and hi >= 0:
            raise ValueError(f"{name} failed to certify negative")
    return {
        "cases": len(suite),
        "input_sha256": sha256(payload).hexdigest(),
        "output_sha256": sha256(result.stdout).hexdigest(),
    }
