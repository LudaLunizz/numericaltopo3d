# SPDX-License-Identifier: MIT
# Copyright (c) 2026 LudaLunizz
"""3D SIMP minimum-compliance referee: hex8 FE, density filter, Heaviside, OC."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

EMIN = 1e-9
PENAL = 3.0
ETA = 0.5
MOVE = 0.2

# Local node corners of the unit cube, in (x, y, z) order of the 8 nodes.
CORNERS = np.array(
    [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
     [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]
)


def element_stiffness(nu: float) -> np.ndarray:
    """24x24 stiffness of a unit cube trilinear hexahedron, E = 1, 2x2x2 Gauss."""
    lam = nu / ((1 + nu) * (1 - 2 * nu))
    mu = 1 / (2 * (1 + nu))
    d = np.zeros((6, 6))
    d[:3, :3] = lam
    d[np.arange(3), np.arange(3)] += 2 * mu
    d[np.arange(3, 6), np.arange(3, 6)] = mu
    sgn = 2 * CORNERS - 1  # natural coordinates of the nodes, +-1
    g = 1 / np.sqrt(3)
    ke = np.zeros((24, 24))
    for gp in np.array(np.meshgrid([-g, g], [-g, g], [-g, g])).reshape(3, -1).T:
        # dN/dxi for N_a = prod(1 + s_a,i xi_i)/8, then dx = dxi/2 (h = 1)
        f = 1 + sgn * gp  # (8, 3)
        dn = np.empty((8, 3))
        for i in range(3):
            o = [k for k in range(3) if k != i]
            dn[:, i] = sgn[:, i] * f[:, o[0]] * f[:, o[1]] / 8
        dn *= 2.0  # inverse Jacobian
        b = np.zeros((6, 24))
        for a in range(8):
            bx, by, bz = dn[a]
            c = 3 * a
            b[0, c], b[1, c + 1], b[2, c + 2] = bx, by, bz
            b[3, c], b[3, c + 1] = by, bx  # gamma_xy
            b[4, c + 1], b[4, c + 2] = bz, by  # gamma_yz
            b[5, c], b[5, c + 2] = bz, bx  # gamma_xz
        ke += b.T @ d @ b * 0.125  # weight 1, det J = 1/8
    return 0.5 * (ke + ke.T)


@dataclass(frozen=True)
class Side:
    axis: int
    max: bool
    depth: float

    def inside(self, q: np.ndarray, lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
        if self.max:
            return q[:, self.axis] >= hi[self.axis] - self.depth
        return q[:, self.axis] <= lo[self.axis] + self.depth


@dataclass(frozen=True)
class Ball:
    centre: tuple[float, float, float]
    r: float

    def inside(self, q, lo, hi):
        return np.linalg.norm(q - np.asarray(self.centre, float), axis=1) <= self.r


@dataclass(frozen=True)
class Union:
    parts: tuple

    def inside(self, q, lo, hi):
        return np.any([p.inside(q, lo, hi) for p in self.parts], axis=0)


@dataclass
class Problem:
    n: tuple[int, int, int]
    nu: float
    support: object
    loads: list  # [(region, (fx, fy, fz)), ...], one load case each
    volfrac: float
    rmin: float
    iterations: int
    beta_final: float = 1.0
    beta_every: int = 0
    E: float = 70000.0


@dataclass
class Result:
    compliance: list[float] = field(default_factory=list)
    volume: list[float] = field(default_factory=list)
    beta: list[float] = field(default_factory=list)
    kept_cells: int = 0
    rho: np.ndarray | None = None


def grid(n):
    """Node coordinates, cell->dof map and cell centres."""
    nx, ny, nz = n
    ii, jj, kk = np.meshgrid(np.arange(nx + 1), np.arange(ny + 1), np.arange(nz + 1), indexing="ij")
    nodes = np.column_stack([ii.ravel("F"), jj.ravel("F"), kk.ravel("F")]).astype(float)
    ex, ey, ez = (a.ravel("F") for a in np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij"))
    cn = np.column_stack([
        (ex + c[0]) + (nx + 1) * ((ey + c[1]) + (ny + 1) * (ez + c[2])) for c in CORNERS
    ])  # node id = i + (nx+1)(j + (ny+1)k), cell id = ex + nx(ey + ny ez)
    edof = (3 * cn[:, :, None] + np.arange(3)).reshape(-1, 24)
    centres = np.column_stack([ex, ey, ez]) + 0.5
    return nodes, cn, edof, centres


def build_filter(n, rmin):
    """Cone filter H (weights rmin - d > 0, cut at box edges) and its row sums."""
    nx, ny, nz = n
    ex, ey, ez = (a.ravel("F") for a in np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij"))
    reach = int(np.ceil(rmin))
    rows, cols, vals = [], [], []
    for dx in range(-reach, reach + 1):
        for dy in range(-reach, reach + 1):
            for dz in range(-reach, reach + 1):
                w = rmin - np.sqrt(dx * dx + dy * dy + dz * dz)
                if w <= 0:
                    continue
                jx, jy, jz = ex + dx, ey + dy, ez + dz
                ok = (jx >= 0) & (jx < nx) & (jy >= 0) & (jy < ny) & (jz >= 0) & (jz < nz)
                rows.append(np.flatnonzero(ok))
                cols.append(jx[ok] + nx * (jy[ok] + ny * jz[ok]))
                vals.append(np.full(ok.sum(), w))
    nel = nx * ny * nz
    h = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nel, nel))
    return h, np.asarray(h.sum(axis=1)).ravel()


def project(v, beta):
    a, den = np.tanh(beta * ETA), np.tanh(beta * ETA) + np.tanh(beta * (1 - ETA))
    t = np.tanh(beta * (v - ETA))
    return (a + t) / den, beta * (1 - t * t) / den


class Model:
    """Everything fixed for a problem: FE mesh, BCs, loads, kept cells, filter."""

    def __init__(self, pb: Problem):
        self.pb = pb
        nodes, cn, self.edof, _ = grid(pb.n)
        lo, hi = np.zeros(3), np.asarray(pb.n, float)
        nnode = len(nodes)
        sup = pb.support.inside(nodes, lo, hi)
        fixed = np.flatnonzero(np.repeat(sup, 3))
        self.free_dof = np.setdiff1d(np.arange(3 * nnode), fixed)
        self.F = np.zeros((3 * nnode, len(pb.loads)))
        in_load = np.zeros(nnode, bool)
        for c, (region, force) in enumerate(pb.loads):
            inside = region.inside(nodes, lo, hi)
            in_load |= inside
            ln = np.flatnonzero(inside & ~sup)
            if len(ln) == 0:
                raise ValueError(f"load case {c} has no load nodes")
            for a in range(3):
                self.F[3 * ln + a, c] = force[a] / len(ln)
        self.kept = in_load[cn].any(axis=1)
        self.free = ~self.kept
        self.ke = element_stiffness(pb.nu)
        self.iK = np.repeat(self.edof, 24, axis=1).ravel()
        self.jK = np.tile(self.edof, (1, 24)).ravel()
        self.H, self.Hs = build_filter(pb.n, pb.rmin)
        self.ndof = 3 * nnode

    def physical(self, x, beta):
        v = self.H @ x / self.Hs
        rho, slope = project(v, beta)
        rho[self.kept] = 1.0
        return rho, slope

    def volume(self, rho):
        return rho[self.free].mean()

    def analyse(self, rho):
        """Total compliance and its derivative w.r.t. rho (zero on kept cells)."""
        pb = self.pb
        e = pb.E * (EMIN + (1 - EMIN) * rho**PENAL)
        K = sp.csc_matrix((np.kron(e, self.ke.ravel()), (self.iK, self.jK)), shape=(self.ndof,) * 2)
        f = self.free_dof
        Kf = K[f][:, f]
        Kf = (Kf + Kf.T) * 0.5
        U = np.zeros_like(self.F)
        U[f] = spla.splu(
            Kf.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True}
        ).solve(self.F[f])
        c = float(np.sum(self.F * U))
        ue = U[self.edof]  # (nel, 24, cases)
        ce = np.einsum("eic,ij,ejc->e", ue, self.ke, ue)
        dc = -PENAL * (1 - EMIN) * pb.E * rho ** (PENAL - 1) * ce
        dc[self.kept] = 0.0
        return c, dc

    def chain(self, g, slope):
        """Derivative w.r.t. rho -> derivative w.r.t. design x (projection, filter^T)."""
        return self.H.T @ (g * slope / self.Hs)

    def oc(self, x, dc, dv, beta):
        """OC update with bisection on lambda against the projected volume."""
        pb, fr = self.pb, self.free
        gain = np.maximum(-dc[fr], 0.0) / dv[fr]
        lo, hi = np.maximum(x[fr] - MOVE, 0.0), np.minimum(x[fr] + MOVE, 1.0)

        def update(lam):
            xn = x.copy()
            xn[fr] = np.clip(x[fr] * np.sqrt(gain / lam), lo, hi)
            return xn

        l1, l2 = 0.0, 1e4 * gain.max() + 1e-30
        xn = None
        for _ in range(200):
            if l2 - l1 <= 1e-9 * (l1 + l2):
                break
            mid = 0.5 * (l1 + l2)
            xn = update(mid)
            if self.volume(self.physical(xn, beta)[0]) > pb.volfrac:
                l1 = mid
            else:
                l2 = mid
        return xn if xn is not None else update(l2)


def solve(pb: Problem, log=None) -> Result:
    m = Model(pb)
    res = Result(kept_cells=int(m.kept.sum()))
    x = np.where(m.kept, 1.0, pb.volfrac)
    beta = 1.0
    for it in range(pb.iterations):
        if pb.beta_every > 0 and it > 0 and it % pb.beta_every == 0 and beta < pb.beta_final:
            beta = min(2 * beta, pb.beta_final)
        rho, slope = m.physical(x, beta)
        c, dc_rho = m.analyse(rho)
        dc = m.chain(dc_rho, slope)
        dv = np.maximum(m.chain(m.free.astype(float), slope), 1e-12)
        x = m.oc(x, dc, dv, beta)
        rho_new = m.physical(x, beta)[0]
        res.compliance.append(c)
        res.volume.append(m.volume(rho_new))
        res.beta.append(beta)
        res.rho = rho_new
        if log:
            log(f"it {it:3d}  beta {beta:5.1f}  c {c:.9e}  vol {res.volume[-1]:.6f}")
    return res
