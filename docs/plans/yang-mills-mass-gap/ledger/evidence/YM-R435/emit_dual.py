#!/usr/bin/env python3
"""Emit the registered dual GPU arrays using the independent CPU geometry."""

from array import array
from sys import byteorder, stdout

from integer_opus import (
    GEOMETRIES, PRIMES, SECTORS, Geometry, electric_weights, fwht, magnetic_coefficients,
)


def write_words(values):
    words = array("I", values)
    if words.itemsize != 4:
        raise RuntimeError("dual format requires unsigned 32-bit words")
    if byteorder != "little":
        words.byteswap()
    stdout.buffer.write(words.tobytes())


def main():
    spec = next(spec for spec in GEOMETRIES if spec["name"] == "cube")
    geometry = Geometry(spec, "mixed").validate()
    mhat = fwht(magnetic_coefficients(geometry, "interacting"))
    vectors = []
    for sector in SECTORS:
        diagonal, retained = electric_weights(geometry, geometry.sector_states(sector))
        vectors.extend((fwht(diagonal), fwht(retained)))
    write_words((len(mhat), len(PRIMES), len(SECTORS)))
    for prime in PRIMES:
        write_words((prime,))
        write_words(value % prime for value in mhat)
        for vector in vectors:
            write_words(value % prime for value in vector)


if __name__ == "__main__":
    main()
