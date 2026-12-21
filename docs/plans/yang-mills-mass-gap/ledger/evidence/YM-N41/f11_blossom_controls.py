"""Prospective full-array oracle against independent leaf affine substitution."""
import argparse
from fractions import Fraction as F
from pathlib import Path

from f11_blossom import Blossom, root_coordinates
from f11_independent_certificate import (
    integer_tensor, mapped_controls, require, root_layouts, scaled_integer, split,
)

# The shared independent/primary degree-eight control in the F11 registration.
POLY = {(0,0,0,0,0,0): F(5,7), (8,0,0,0,0,0): F(-3,5),
        (1,3,5,2,1,5): F(2,11), (4,2,1,4,2,2): F(13,17),
        (0,0,8,0,8,0): F(-2), (2,0,0,1,1,2): F(3),
        (7,0,4,0,0,7): F(-19,23)}


def check_array(engine, root, cell, tensor, coeff_scale, parent):
    actual, a_scale = engine.restrict(root, cell, *parent)
    direct, d_factor = mapped_controls(cell, tensor)
    d_scale = coeff_scale*d_factor
    require(actual.nrows() == direct.nrows() == 165 and actual.ncols() == direct.ncols() == 405,
            "array dimensions changed")
    least = None
    for k in range(165):
        for ij in range(405):
            x, y = actual[k, ij], direct[k, ij]
            require(x*d_scale == y*a_scale, f"control mismatch at {k},{ij}")
            if least is None or y < least:
                least = y
    require(engine.minimum(actual, a_scale) == F(least, d_scale), "native minimum mismatch")


def controls(library):
    engine = Blossom(library)
    coeff_scale, poly = scaled_integer(POLY)
    tensor = integer_tensor(poly)
    counts = 0
    for root_id in (0, 7):
        root = root_layouts()[root_id]
        initial, factor = mapped_controls(root, tensor)
        parent = initial, coeff_scale*factor
        cells = [root, split(root, 2, 0, 3, 0), split(root, 2, 0, 3, 1)]
        # A repeated tetrahedral split and changed factors in all three slots.
        nested = split(split(split(cells[2], 2, 0, 1, 1), 0, 0, 1, 0), 1, 1, 2, 1)
        cells.append(nested)
        # Nonmidpoint descendant, rational third weights, distinct root permutations.
        custom = list(root)
        group = list(custom[1])
        group[1] = tuple((a+2*b)/3 for a,b in zip(group[0],group[1]))
        custom[1] = tuple(group)
        cells.append(tuple(custom))
        for cell in cells:
            check_array(engine, root, cell, tensor, coeff_scale, parent)
            counts += 1
    root = root_layouts()[0]
    negative = engine.checker(root, integer_tensor({(0,)*6:-1}), 1)
    try:
        negative(split(root, 0, 0, 1, 1))
    except ValueError as exc:
        require("negative exact Bernstein" in str(exc), "wrong negative-leaf error")
    else:
        raise AssertionError("negative leaf accepted")
    require(engine.checker(root, integer_tensor({(0,)*6:0}), 1)(root) == 0,
            "zero boundary control rejected")
    try:
        root_coordinates(root[0], (F(2),))
    except ValueError as exc:
        require("outside root" in str(exc), "wrong exterior error")
    else:
        raise AssertionError("outside-root vertex accepted")
    print(f"PASS {counts} full arrays, {counts*66825} exact entries, native minima and sign controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    controls(parser.parse_args().library)
