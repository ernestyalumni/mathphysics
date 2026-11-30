"""Build the pinned-toolchain companion from the independent finite-variance source."""
from pathlib import Path

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parents[2]/"formal"/"YMFormal"/"SlabComparison.lean"


def portable_source():
    body=SOURCE.read_text()
    first=body[body.index("namespace YMFormal"):body.index("/-- Countably many excited levels")]
    finite=body[body.index("/-- An explicit finite transfer"):body.index("/-- A widened physical seed")]
    return ("import Mathlib\nset_option format.width 200\n" + first + finite +
            "\n#print axioms finite_complex_cauchy\n#print axioms thermal_variance_algebra\n"
            "#print axioms diagonal_le_double_sum\n#print axioms finite_thermal_slab\nend YMFormal\n")
