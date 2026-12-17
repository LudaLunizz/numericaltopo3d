# SPDX-License-Identifier: MIT
# Copyright (c) 2026 LudaLunizz
import dataclasses
import json
from pathlib import Path

import numpy as np
import pytest

from numericaltopo3d import CASES, Ball, Model, Problem, Side, build_filter, element_stiffness, solve

REF = json.loads((Path(__file__).parents[1] / "reference3d.json").read_text())


def test_element_stiffness():
    ke = element_stiffness(0.3)
    assert np.allclose(ke, ke.T, atol=1e-14)
    w = np.linalg.eigvalsh(ke)
    assert w.min() > -1e-12
    assert np.sum(w < 1e-10 * w.max()) == 6


def test_slender_cantilever_tip_deflection():
    # solid 40x4x4 bar, clamped at x=0, end load spread over the x=40 face
    pb = Problem((40, 4, 4), 0.0, Side(0, False, 0.01), [(Side(0, True, 0.01), (0, 0, -1.0))],
                 1.0, 1.1, 1)
    m = Model(pb)
    c, _ = m.analyse(np.ones(40 * 4 * 4))
    tip = c / 1.0  # c = F * mean tip deflection for an evenly spread load
    beam = 1.0 * 40**3 / (3 * pb.E * 4**4 / 12)
    # full-integration hex8 is stiff in bending; loose band only
    assert 0.7 * beam < tip < 1.1 * beam


def test_filter_rows_sum_to_one():
    h, hs = build_filter((5, 4, 3), 1.8)
    assert np.allclose((h.multiply(1 / hs[:, None])).sum(axis=1), 1.0)
    assert np.allclose(h.toarray(), h.toarray().T)


def test_oc_meets_volume():
    pb = Problem((8, 4, 4), 0.3, Side(0, False, 0.01), [(Ball((8, 2, 0), 1.01), (0, 0, -1))], 0.3, 1.5, 1)
    m = Model(pb)
    x = np.where(m.kept, 1.0, pb.volfrac)
    rho, slope = m.physical(x, 4.0)
    _, dcr = m.analyse(rho)
    dc = m.chain(dcr, slope)
    dv = np.maximum(m.chain(m.free.astype(float), slope), 1e-12)
    xn = m.oc(x, dc, dv, 4.0)
    assert abs(m.volume(m.physical(xn, 4.0)[0]) - pb.volfrac) < 1e-6
    assert np.all(xn[m.kept] == 1.0) and xn.min() >= 0 and xn.max() <= 1


@pytest.mark.parametrize("name", sorted(CASES))
def test_case_iter0(name):
    r = solve(dataclasses.replace(CASES[name], iterations=1))
    assert r.kept_cells == REF[name]["kept_cells"]
    assert r.compliance[0] == pytest.approx(REF[name]["compliance_iter0"], rel=1e-5)


@pytest.mark.slow
@pytest.mark.parametrize("name", sorted(CASES))
def test_case_full(name):
    r = solve(CASES[name])
    ref = REF[name]
    assert len(r.compliance) == ref["iterations"]
    assert r.compliance[-1] == pytest.approx(ref["compliance_final"], rel=4e-3)
    assert r.volume[-1] == pytest.approx(ref["volume_final"], rel=4e-3)
