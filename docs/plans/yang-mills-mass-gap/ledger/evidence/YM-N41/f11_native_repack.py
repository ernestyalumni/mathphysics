"""Native exact tensor repacking and minimum via FLINT fmpz operations."""
import ctypes as C
from os import environ
from f11_native_flint import MatrixPtr, fmpz_mat


lib=C.CDLL(environ["YM_F11_REPACK_LIBRARY"])
rank_args=(MatrixPtr, MatrixPtr, C.c_long, C.c_long, C.c_long)
second_fn=lib.ym_f11_repack_second
second_fn.argtypes=rank_args
second_fn.restype=C.c_int
third_fn=lib.ym_f11_repack_third
third_fn.argtypes=rank_args
third_fn.restype=C.c_int
minimum_fn=lib.ym_f11_minimum_index
minimum_fn.argtypes=(MatrixPtr,C.POINTER(C.c_long),C.POINTER(C.c_long))
minimum_fn.restype=C.c_int


def repack(fn, src, rows, cols, n1,n2,n3):
    dst=fmpz_mat.__new__(fmpz_mat)
    dst._empty(rows,cols)
    if fn(C.byref(dst._matrix),C.byref(src._matrix),n1,n2,n3):
        raise ValueError("native exact repack shape mismatch")
    return dst


def repack_second(src,n1,n2,n3):
    return repack(second_fn,src,n2,n1*n3,n1,n2,n3)


def repack_third(src,n1,n2,n3):
    return repack(third_fn,src,n3,n1*n2,n1,n2,n3)


def minimum(matrix):
    i,j=C.c_long(),C.c_long()
    if minimum_fn(C.byref(matrix._matrix),C.byref(i),C.byref(j)):
        raise ValueError("native exact minimum shape mismatch")
    return matrix[i.value,j.value]
