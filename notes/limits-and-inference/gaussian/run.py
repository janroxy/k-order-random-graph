"""Reproduce the numeric results and figures from this directory or the repo root."""
import argparse
import os
from time import perf_counter
import unittest

start = perf_counter()
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import constants
import test_sampler
from analysis import analyze
from figures import draw
from sampler import compile_library
from simulate import simulate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--numpy", action="store_true", help="disable C++ acceleration")
    parser.add_argument("--resume", action="store_true",
                        help="reuse complete .work traces from this same code and seed")
    args = parser.parse_args()
    lib = compile_library(args.numpy)
    test_sampler.Checks.lib = lib
    tests = unittest.defaultTestLoader.loadTestsFromModule(test_sampler)
    if not unittest.TextTestRunner(verbosity=2).run(tests).wasSuccessful():
        raise SystemExit(1)
    print(constants.check(), flush=True)
    print("Sampler", "NumPy" if lib is None else "NumPy with C++ acceleration")
    simulate(lib, resume=args.resume)
    diagnostics, _, _, _, fits, qq, hist = analyze()
    draw(qq, fits, hist)
    dropped = [row['setting'] for row in diagnostics if not row['kept']]
    print(f"Discarded {len(dropped)} of {len(diagnostics)} settings", *dropped)
    print(f"Total runtime {perf_counter()-start:.2f} seconds")


if __name__ == "__main__":
    main()
