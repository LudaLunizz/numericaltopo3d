# SPDX-License-Identifier: MIT
# Copyright (c) 2026 LudaLunizz
"""Run the 4 reference cases and compare with reference3d.json (0.4 % band)."""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "src"))
from numericaltopo3d import CASES, solve  # noqa: E402

ref = json.loads((Path(__file__).parent / "reference3d.json").read_text())
bad = 0
print(f"{'case':34s} {'quantity':17s} {'ours':>16s} {'reference':>16s} {'diff %':>10s}")
for name, pb in CASES.items():
    t = time.perf_counter()
    r = solve(pb)
    dt = time.perf_counter() - t
    got = {"compliance_iter0": r.compliance[0], "compliance_final": r.compliance[-1],
           "volume_final": r.volume[-1], "iterations": len(r.compliance), "kept_cells": r.kept_cells}
    for k, v in got.items():
        rv = ref[name][k]
        d = 100 * (v - rv) / rv
        exact = k in ("iterations", "kept_cells")
        out = (v != rv) if exact else abs(d) > 0.4
        bad += out
        print(f"{name:34s} {k:17s} {v:16.9e} {rv:16.9e} {d:+10.2e}{'  OUT' if out else ''}")
    print(f"{name:34s} run time {dt:.1f} s")
print(f"{bad} outside 0.4 %")
