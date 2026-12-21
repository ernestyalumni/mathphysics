"""Minimal exact integer matrix adapter to the installed native FLINT 2.8 ABI.

The C declarations follow fmpz_mat.h/fmpz.h. All scalars traverse exact
signed long or decimal-string interfaces; no floating conversion.
"""
import ctypes as C
from ctypes.util import find_library


class _Matrix(C.Structure):
    _fields_ = [("entries", C.POINTER(C.c_long)),
                ("r", C.c_long), ("c", C.c_long),
                ("rows", C.POINTER(C.POINTER(C.c_long)))]


name = find_library("flint")
if name is None:
    raise RuntimeError("installed FLINT library required")
lib = C.CDLL(name)
MatrixPtr = C.POINTER(_Matrix)
ScalarPtr = C.POINTER(C.c_long)


def api(name, argument_types, result_type=None):
    function = getattr(lib, name)
    function.argtypes = argument_types
    function.restype = result_type
    return function


init = api("fmpz_mat_init", (MatrixPtr, C.c_long, C.c_long))
clear = api("fmpz_mat_clear", (MatrixPtr,))
entry = api("fmpz_mat_entry", (MatrixPtr, C.c_long, C.c_long), ScalarPtr)
multiply = api("fmpz_mat_mul", (MatrixPtr, MatrixPtr, MatrixPtr))
nrows = api("fmpz_mat_nrows", (MatrixPtr,), C.c_long)
ncols = api("fmpz_mat_ncols", (MatrixPtr,), C.c_long)
set_si = api("fmpz_set_si", (ScalarPtr, C.c_long))
get_si = api("fmpz_get_si", (ScalarPtr,), C.c_long)
fits_si = api("fmpz_fits_si", (ScalarPtr,), C.c_int)
set_str = api("fmpz_set_str", (ScalarPtr, C.c_char_p, C.c_int), C.c_int)
get_str = api("fmpz_get_str", (C.c_void_p, C.c_int, ScalarPtr), C.c_void_p)
free = api("flint_free", (C.c_void_p,))
api("flint_set_num_threads", (C.c_int,))(1)

BITS = C.sizeof(C.c_long)*8
MIN_LONG = -(1 << (BITS-1))
MAX_LONG = (1 << (BITS-1))-1


class fmpz_mat:
    def _empty(self, r, c):
        self._matrix = _Matrix()
        self._live = False
        init(C.byref(self._matrix), r, c)
        self._live = True
        if self.nrows() != r or self.ncols() != c:
            raise RuntimeError("FLINT matrix ABI dimension mismatch")

    def __init__(self, rows):
        if not rows or not rows[0]:
            raise ValueError("nonempty matrix required")
        r, c = len(rows), len(rows[0])
        self._empty(r, c)
        for i,row in enumerate(rows):
            if len(row) != c:
                raise ValueError("ragged matrix")
            for j,value in enumerate(row):
                value = int(value)
                if not value:
                    continue
                target = entry(C.byref(self._matrix), i, j)
                if MIN_LONG <= value <= MAX_LONG:
                    set_si(target, value)
                elif set_str(target, str(value).encode("ascii"), 10):
                    raise RuntimeError("FLINT exact integer conversion failed")

    def __del__(self):
        if getattr(self, "_live", False):
            clear(C.byref(self._matrix))
            self._live = False

    def nrows(self):
        return nrows(C.byref(self._matrix))

    def ncols(self):
        return ncols(C.byref(self._matrix))

    def __getitem__(self, index):
        i, j = index
        if not 0 <= i < self.nrows() or not 0 <= j < self.ncols():
            raise IndexError(index)
        scalar = entry(C.byref(self._matrix), i, j)
        if fits_si(scalar):
            return int(get_si(scalar))
        text = get_str(None, 10, scalar)
        if not text:
            raise RuntimeError("FLINT integer output allocation failed")
        try:
            return int(C.string_at(text))
        finally:
            free(text)

    def __mul__(self, other):
        if self.ncols() != other.nrows():
            raise ValueError("matrix product dimension mismatch")
        result = self.__class__.__new__(self.__class__)
        result._empty(self.nrows(), other.ncols())
        multiply(C.byref(result._matrix), C.byref(self._matrix), C.byref(other._matrix))
        return result
