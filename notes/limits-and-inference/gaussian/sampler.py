"""NumPy interface to the two kernels and exact G(n,M) moments."""
import ctypes as ct
from fractions import Fraction
from math import comb
from pathlib import Path
import subprocess
import sys
import shutil

import numpy as np

HERE = Path(__file__).resolve().parent
WORK = HERE / ".work"
ORBITS = ("P3", "K3", "K13", "P4", "P3+K2", "2K2")


# Import I4 without creating a cache in the parent directory.
sys.path.insert(0, str(HERE.parent))
_old_flag = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    from I4_test_simulation import cond_means, stats_from_bitsets
finally:
    sys.dont_write_bytecode = _old_flag
    sys.path.pop(0)


def compile_library(plain=False):
    WORK.mkdir(exist_ok=True)
    if plain or not shutil.which("g++"):
        return None
    subprocess.run(["g++", "-std=c++17", "-Wall", "-Wextra", "-O3",
                    "-march=native", "-shared", "-fPIC", str(HERE / "kernels.cpp"),
                    "-o", str(WORK / "kernels.so")], check=True)
    return library()


def library():
    if not (WORK / "kernels.so").exists():
        return None
    lib = ct.CDLL(str(WORK / "kernels.so"))
    for fun in (lib.kawasaki, lib.glauber):
        fun.argtypes = [ct.c_int, ct.c_void_p, ct.c_void_p, ct.c_uint64,
                        ct.c_int, ct.c_int, ct.c_int, ct.c_void_p]
        fun.restype = ct.c_double
    return lib


def sample(lib, n, state, coefficients, seed, burn, stride, draws, fixed=True):
    """Update an upper triangle in place. Times are proposals or complete Gibbs scans.

    Fixed M returns M,W,T,H,P,P3+K2 (-1 for unused higher counts).
    Free M returns M,W and takes coefficients (beta1, beta_w, beta_m).
    """
    if not (3 <= n <= 2000 and state.shape == (comb(n, 2),) and
            state.dtype == np.uint8 and state.flags.c_contiguous and
            state.flags.writeable and state.max() <= 1):
        raise ValueError("invalid graph buffer")
    if fixed and not 0 < state.sum() < len(state):
        raise ValueError("swaps require both edges and nonedges")
    b = np.ascontiguousarray(coefficients, dtype=np.float64)
    if b.shape != ((6,) if fixed else (3,)) or not np.isfinite(b).all():
        raise ValueError("invalid coefficients")
    if not (0 <= burn < 2**31 and 1 <= stride < 2**31 and 1 <= draws < 2**31):
        raise ValueError("invalid chain length")
    if lib is None:
        from numpy_kernel import numpy_sample
        return numpy_sample(n, state, b.tolist(), seed, burn, stride, draws, fixed)
    out = np.empty((draws, 6 if fixed else 2), dtype=np.int64)
    fun = lib.kawasaki if fixed else lib.glauber
    rate = fun(n, state.ctypes.data, b.ctypes.data, seed, burn, stride, draws, out.ctypes.data)
    return out, rate


def null_moments(n, m):
    """Exact E and Var of W by counting ordered wedge pairs with 2,3,4 distinct edges."""
    size = comb(n, 2)
    wedges = n * comb(n-1, 2)
    # Choose the common edge, then two different incident wedges in order.
    shared = size * (2*n-4) * (2*n-5)
    disjoint = wedges**2 - wedges - shared
    p2, p3, p4 = (Fraction(comb(m, k), comb(size, k)) for k in (2, 3, 4))
    mean = wedges*p2
    assert float(mean) == cond_means(n, m)[0]
    return mean, mean + shared*p3 + disjoint*p4 - mean**2
