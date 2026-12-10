"""
Build and solve the test110 benchmark model once and print the elapsed time.

Used by compare_benchmark.py, which runs this script with the Python of each environment being
compared (pyISSM from main, pyISSM from the PR). Import time is not counted.
"""

import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_benchmark_test110 import run_once  # noqa: E402  (uses the pyissm of this interpreter)


def main():
    # Run from test/general, as the parameter files load their data with paths relative to it
    # (e.g. '../assets/Data/SquareShelfConstrained.arch'). Runs are sequential, so they can share it.
    os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    t0 = time.perf_counter()
    md = run_once()
    elapsed = time.perf_counter() - t0
    assert md.results.TransientSolution[2].IceVolume is not None
    print(f"elapsed: {elapsed:.6f}")


if __name__ == '__main__':
    main()
