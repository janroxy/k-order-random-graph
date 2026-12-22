"""Seeded free and conditional chains. No writes in gaussian/."""
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
from math import comb
from time import perf_counter
import subprocess
import sys
import numpy as np
from model import HERE, WORK, parameters, connected

sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent/"gaussian"))
import sampler
sys.path.pop(0)
sampler.WORK = WORK
SIZES = {25:8192, 50:6144, 100:4096, 200:2048}
EVERY = 4
CHAINS = 2
CELLS = [(name, rho, n) for n in SIZES for name in ("D1","D2","D3","D4","D5")
         for rho in (.3, .5)]


def compile_lib():
    WORK.mkdir(exist_ok=True)
    subprocess.run(["g++", "-std=c++17", "-Wall", "-Wextra", "-O3", "-march=native",
                    "-shared", "-fPIC", str(HERE/"random_scan.cpp"), "-o", str(WORK/"kernels.so")],
                   check=True)


def load():
    lib = sampler.library()
    lib.scan.argtypes = [ct.c_int, ct.c_void_p, ct.c_void_p, ct.c_uint64, ct.c_int,
                         ct.c_int, ct.c_int, ct.c_void_p]
    lib.scan.restype = None
    return lib


def free(lib, n, state, b, seed, burn, draws, every):
    out = np.empty((draws,4))
    lib.scan(n, state.ctypes.data, b.ctypes.data, seed, burn, draws, every, out.ctypes.data)
    return out


def filename(name, rho, n):
    return WORK/f"{name}-{rho}-{n}.npz"


def sample_cell(cell):
    name, rho, n = cell
    start = perf_counter()
    lib = load()
    b = parameters(name, rho)
    N = comb(n,2)
    m = round(N*rho)
    # The earlier fixed sampler accepts six coefficients, with no free edge field.
    swap_b = np.r_[connected(b,n,m), 0., 0.]
    free_draws, fixed, rates = [], [], []
    for c in range(CHAINS):
        seed = 93742100 + 100*CELLS.index(cell)+10*c
        state = np.full(N, c, np.uint8)
        draws = SIZES[n]
        free_draws.append(free(lib, n, state, b, seed, 64, draws, EVERY))
        state = np.zeros(N, np.uint8)
        if c:
            state[np.random.default_rng(seed+1).choice(N, m, replace=False)] = 1
        else:
            state[:m] = 1
        data, rate = sampler.sample(lib,n,state,swap_b,seed+2,24*N,max(1,N//3),draws)
        fixed.append(data[:,1])
        rates.append(rate)
    np.savez(filename(*cell), free=free_draws, fixed=fixed, rates=rates)
    return cell, round(perf_counter()-start,2)


def main(build=True):
    start = perf_counter()
    if build:
        compile_lib()
    with ThreadPoolExecutor(2) as pool:
        for cell, elapsed in pool.map(sample_cell, CELLS, chunksize=1):
            print(cell, elapsed, "seconds", round(perf_counter()-start,2), "wall",flush=True)
    print("D seconds",perf_counter()-start)


if __name__ == "__main__":
    main()
