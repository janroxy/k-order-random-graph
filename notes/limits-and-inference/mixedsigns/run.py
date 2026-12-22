"""Run from mixedsigns with python3 -B run.py."""
import argparse
import os
import sys
import unittest
from time import perf_counter

os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
sys.dont_write_bytecode = True
import analyze
import exact
import figures
import simulate
import test_mixed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume", action="store_true",
                        help="Reuse a complete set of local traces and exact.csv after a full run.")
    args = parser.parse_args()
    start = perf_counter()
    if args.resume:
        if not (simulate.HERE/"exact.csv").exists() or not all(
                simulate.filename(*c).exists() for c in simulate.CELLS):
            parser.error("Incomplete cache. Run without --resume.")
    simulate.compile_lib()
    suite = unittest.defaultTestLoader.loadTestsFromModule(test_mixed)
    if not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful():
        raise SystemExit(1)
    if not args.resume:
        exact.main()
        simulate.main(build=False)
    analyze.main()
    figures.main()
    print("Elapsed seconds", round(perf_counter()-start,2))


if __name__ == "__main__":
    main()
