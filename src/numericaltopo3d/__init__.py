# SPDX-License-Identifier: MIT
# Copyright (c) 2026 LudaLunizz
"""numericaltopo3d: clean-room 3D SIMP minimum-compliance referee."""

from .cases import CASES
from .core import Ball, Model, Problem, Result, Side, Union, build_filter, element_stiffness, solve

__all__ = ["CASES", "Ball", "Model", "Problem", "Result", "Side", "Union",
           "build_filter", "element_stiffness", "solve"]
