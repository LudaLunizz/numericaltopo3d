# SPDX-License-Identifier: MIT
# Copyright (c) 2026 LudaLunizz
"""CLI: python -m numericaltopo3d CASE [--verbose]"""

import argparse
import time

from . import CASES, solve


def main(argv=None):
    ap = argparse.ArgumentParser(prog="numericaltopo3d")
    ap.add_argument("case", choices=sorted(CASES) + ["all"])
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args(argv)
    for name in sorted(CASES) if a.case == "all" else [a.case]:
        t = time.perf_counter()
        r = solve(CASES[name], log=print if a.verbose else None)
        print(f"{name}: c0 {r.compliance[0]:.9e}  c_final {r.compliance[-1]:.9e}  "
              f"vol {r.volume[-1]:.9f}  its {len(r.compliance)}  kept {r.kept_cells}  "
              f"{time.perf_counter() - t:.1f} s")


if __name__ == "__main__":
    main()
