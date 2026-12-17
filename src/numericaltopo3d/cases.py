# SPDX-License-Identifier: MIT
# Copyright (c) 2026 LudaLunizz
"""The four reference cases (see README, "Reference cases")."""

from .core import Ball, Problem, Side, Union

CASES = {
    "cantilever_30x10x10": Problem(
        (30, 10, 10), 0.33, Side(0, False, 0.01),
        [(Ball((30, 5, 0), 1.01), (0, 0, -100))], 0.3, 1.5, 50),
    "cantilever_30x10x10_heaviside16": Problem(
        (30, 10, 10), 0.33, Side(0, False, 0.01),
        [(Ball((30, 5, 0), 1.01), (0, 0, -100))], 0.3, 1.5, 90, 16, 15),
    "bridge_40x10x8_two_cases": Problem(
        (40, 10, 8), 0.33, Union((Side(0, False, 0.01), Side(0, True, 0.01))),
        [(Ball((13, 5, 8), 1.01), (0, 0, -50)), (Ball((27, 5, 8), 1.01), (0, 0, -50))],
        0.2, 2.0, 50),
    "tower_16x16x16_oblique": Problem(
        (16, 16, 16), 0.3, Side(2, False, 0.01),
        [(Ball((8, 8, 16), 1.01), (100, 0, -50))], 0.15, 1.8, 50),
}
