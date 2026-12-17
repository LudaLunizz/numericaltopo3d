// SPDX-License-Identifier: MIT
// Copyright (c) 2026 LudaLunizz
//! 3D SIMP minimum-compliance referee: hex8 FE, density filter, Heaviside, OC.
//!
//! A port of the clean-room Python referee in `src/numericaltopo3d/core.py`: the same maths, with a
//! Jacobi-preconditioned conjugate gradient (matrix-free, element by element) in place of SuperLU.

use std::time::Instant;

pub const EMIN: f64 = 1e-9;
pub const PENAL: f64 = 3.0;
const ETA: f64 = 0.5;
const MOVE: f64 = 0.2;
/// The CG stops when |r| <= CG_TOL |f| (relative residual).
pub const CG_TOL: f64 = 1e-12;
const CG_MAX_ITER: usize = 100_000;

/// Local node corners of the unit cube, in (x, y, z) order of the 8 nodes.
const CORNERS: [[usize; 3]; 8] = [
    [0, 0, 0],
    [1, 0, 0],
    [1, 1, 0],
    [0, 1, 0],
    [0, 0, 1],
    [1, 0, 1],
    [1, 1, 1],
    [0, 1, 1],
];

pub type Ke = [[f64; 24]; 24];

fn at(m: &Ke, i: usize, j: usize) -> f64 {
    m.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0)
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// 24x24 stiffness of a unit cube trilinear hexahedron, E = 1, 2x2x2 Gauss.
pub fn element_stiffness(nu: f64) -> Ke {
    let lam = nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mu = 1.0 / (2.0 * (1.0 + nu));
    let d = |v: [f64; 6]| {
        let t = lam * (v[0] + v[1] + v[2]);
        [
            t + 2.0 * mu * v[0],
            t + 2.0 * mu * v[1],
            t + 2.0 * mu * v[2],
            mu * v[3],
            mu * v[4],
            mu * v[5],
        ]
    };
    let g = 1.0 / 3f64.sqrt();
    let mut ke = [[0.0; 24]; 24];
    for gx in [-g, g] {
        for gy in [-g, g] {
            for gz in [-g, g] {
                // rows of B^T: the strain (xx, yy, zz, xy, yz, xz) of one unit dof
                let mut bt = [[0.0; 6]; 24];
                for (rows, c) in bt.as_chunks_mut::<3>().0.iter_mut().zip(CORNERS) {
                    let s = c.map(|v| 2.0 * v as f64 - 1.0);
                    let f = [1.0 + s[0] * gx, 1.0 + s[1] * gy, 1.0 + s[2] * gz];
                    // dN/dxi_i = s_i prod_{k != i} f_k / 8, times 2 for the inverse Jacobian (h = 1)
                    let bx = s[0] * f[1] * f[2] / 8.0 * 2.0;
                    let by = s[1] * f[0] * f[2] / 8.0 * 2.0;
                    let bz = s[2] * f[0] * f[1] / 8.0 * 2.0;
                    *rows = [
                        [bx, 0.0, 0.0, by, 0.0, bz],
                        [0.0, by, 0.0, bx, bz, 0.0],
                        [0.0, 0.0, bz, 0.0, by, bx],
                    ];
                }
                let dbt = bt.map(d);
                for (krow, bp) in ke.iter_mut().zip(&bt) {
                    for (k, dbq) in krow.iter_mut().zip(&dbt) {
                        *k += dot(bp, dbq) * 0.125; // weight 1, det J = 1/8
                    }
                }
            }
        }
    }
    std::array::from_fn(|i| std::array::from_fn(|j| 0.5 * (at(&ke, i, j) + at(&ke, j, i))))
}

/// A set of nodes, tested on node coordinates in a box from 0 to `hi`.
#[derive(Clone, Debug)]
pub enum Region {
    /// Nodes within `depth` of the min (or max) face across `axis`.
    Side {
        axis: usize,
        max: bool,
        depth: f64,
    },
    Ball {
        centre: [f64; 3],
        r: f64,
    },
    Union(Vec<Region>),
}

impl Region {
    pub fn inside(&self, q: [f64; 3], hi: [f64; 3]) -> bool {
        match self {
            Self::Side { axis, max, depth } => {
                let (Some(&v), Some(&h)) = (q.get(*axis), hi.get(*axis)) else {
                    return false;
                };
                if *max {
                    v >= h - depth
                } else {
                    v <= 0.0 + depth
                }
            }
            Self::Ball { centre, r } => {
                q.iter()
                    .zip(centre)
                    .map(|(a, b)| (a - b) * (a - b))
                    .sum::<f64>()
                    .sqrt()
                    <= *r
            }
            Self::Union(parts) => parts.iter().any(|p| p.inside(q, hi)),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Problem {
    pub n: [usize; 3],
    pub nu: f64,
    pub support: Region,
    /// One load case each: (region, total force).
    pub loads: Vec<(Region, [f64; 3])>,
    pub volfrac: f64,
    pub rmin: f64,
    pub iterations: usize,
    pub beta_final: f64,
    pub beta_every: usize,
    pub e: f64,
}

#[derive(Clone, Debug, Default)]
pub struct Res {
    pub compliance: Vec<f64>,
    pub volume: Vec<f64>,
    pub beta: Vec<f64>,
    pub kept_cells: usize,
    pub rho: Vec<f64>,
}

/// Cone filter rows (neighbour cell, weight rmin - d > 0, cut at box edges) and their sums.
/// The weights depend only on distance, so the matrix is symmetric: H^T = H.
pub fn build_filter(n: [usize; 3], rmin: f64) -> (Vec<Vec<(usize, f64)>>, Vec<f64>) {
    let [nx, ny, nz] = n.map(|v| v as i64);
    let reach = rmin.ceil() as i64;
    let mut h = Vec::new();
    for ez in 0..nz {
        for ey in 0..ny {
            for ex in 0..nx {
                let mut row = Vec::new();
                for dx in -reach..=reach {
                    for dy in -reach..=reach {
                        for dz in -reach..=reach {
                            let w = rmin - ((dx * dx + dy * dy + dz * dz) as f64).sqrt();
                            let (jx, jy, jz) = (ex + dx, ey + dy, ez + dz);
                            if w > 0.0
                                && (0..nx).contains(&jx)
                                && (0..ny).contains(&jy)
                                && (0..nz).contains(&jz)
                            {
                                row.push(((jx + nx * (jy + ny * jz)) as usize, w));
                            }
                        }
                    }
                }
                h.push(row);
            }
        }
    }
    let hs = h.iter().map(|r| r.iter().map(|(_, w)| w).sum()).collect();
    (h, hs)
}

/// Everything fixed for a problem: FE mesh, BCs, loads, kept cells, filter.
pub struct Model<'a> {
    pb: &'a Problem,
    edof: Vec<[usize; 24]>,
    fixed: Vec<bool>,
    f: Vec<Vec<f64>>,
    pub kept: Vec<bool>,
    ke: Ke,
    h: Vec<Vec<(usize, f64)>>,
    hs: Vec<f64>,
}

impl<'a> Model<'a> {
    pub fn new(pb: &'a Problem) -> Result<Self, String> {
        let [nx, ny, nz] = pb.n;
        let (sx, sy) = (nx + 1, ny + 1);
        let nn = sx * sy * (nz + 1);
        let hi = pb.n.map(|v| v as f64);
        // node id = i + (nx+1)(j + (ny+1)k), cell id = ex + nx(ey + ny ez)
        let coord = |id: usize| {
            [
                (id % sx) as f64,
                (id / sx % sy) as f64,
                (id / (sx * sy)) as f64,
            ]
        };
        let sup: Vec<bool> = (0..nn).map(|i| pb.support.inside(coord(i), hi)).collect();
        let fixed = sup.iter().flat_map(|&s| [s; 3]).collect();
        let mut in_load = vec![false; nn];
        let mut f = Vec::new();
        for (c, (region, force)) in pb.loads.iter().enumerate() {
            let mut ln = Vec::new();
            for (i, (l, s)) in in_load.iter_mut().zip(&sup).enumerate() {
                let inside = region.inside(coord(i), hi);
                *l |= inside;
                if inside && !s {
                    ln.push(i);
                }
            }
            if ln.is_empty() {
                return Err(format!("load case {c} has no load nodes"));
            }
            let mut fc = vec![0.0; 3 * nn];
            for node in &ln {
                for (a, fa) in force.iter().enumerate() {
                    if let Some(v) = fc.get_mut(3 * node + a) {
                        *v = fa / ln.len() as f64;
                    }
                }
            }
            f.push(fc);
        }
        let mut edof = Vec::with_capacity(nx * ny * nz);
        for ez in 0..nz {
            for ey in 0..ny {
                for ex in 0..nx {
                    let mut d = [0; 24];
                    for (ch, c) in d.as_chunks_mut::<3>().0.iter_mut().zip(CORNERS) {
                        let node = ex + c[0] + sx * (ey + c[1] + sy * (ez + c[2]));
                        for (a, v) in ch.iter_mut().enumerate() {
                            *v = 3 * node + a;
                        }
                    }
                    edof.push(d);
                }
            }
        }
        let kept = edof
            .iter()
            .map(|d| {
                d.iter()
                    .step_by(3)
                    .any(|&dof| in_load.get(dof / 3).copied().unwrap_or(false))
            })
            .collect();
        let (h, hs) = build_filter(pb.n, pb.rmin);
        Ok(Self {
            pb,
            edof,
            fixed,
            f,
            kept,
            ke: element_stiffness(pb.nu),
            h,
            hs,
        })
    }

    pub fn ndof(&self) -> usize {
        self.fixed.len()
    }

    /// Filter, then project; kept cells are 1. Returns (rho, d rho / d filtered).
    pub fn physical(&self, x: &[f64], beta: f64) -> (Vec<f64>, Vec<f64>) {
        let a = (beta * ETA).tanh();
        let den = a + (beta * (1.0 - ETA)).tanh();
        self.h
            .iter()
            .zip(&self.hs)
            .zip(&self.kept)
            .map(|((row, hs), &k)| {
                let v = row
                    .iter()
                    .map(|&(j, w)| w * x.get(j).copied().unwrap_or(0.0))
                    .sum::<f64>()
                    / hs;
                let t = (beta * (v - ETA)).tanh();
                (
                    if k { 1.0 } else { (a + t) / den },
                    beta * (1.0 - t * t) / den,
                )
            })
            .unzip()
    }

    /// Mean density over the free (not kept) cells.
    pub fn volume(&self, rho: &[f64]) -> f64 {
        let (s, n) = rho
            .iter()
            .zip(&self.kept)
            .filter(|(_, k)| !**k)
            .fold((0.0, 0usize), |(s, n), (r, _)| (s + r, n + 1));
        s / n as f64
    }

    /// y = K p on the free dofs (p is zero on the fixed ones), element by element.
    fn apply(&self, e: &[f64], p: &[f64], y: &mut [f64]) {
        y.fill(0.0);
        for (dofs, &ee) in self.edof.iter().zip(e) {
            let pe = dofs.map(|d| p.get(d).copied().unwrap_or(0.0));
            for (&d, krow) in dofs.iter().zip(&self.ke) {
                if let Some(yd) = y.get_mut(d) {
                    *yd += ee * dot(krow, &pe);
                }
            }
        }
        for (yi, &fx) in y.iter_mut().zip(&self.fixed) {
            if fx {
                *yi = 0.0;
            }
        }
    }

    /// Jacobi-preconditioned CG for K u = b on the free dofs, warm started from `u`.
    fn pcg(&self, e: &[f64], b: &[f64], u: &mut [f64]) -> Result<usize, String> {
        let n = self.ndof();
        let mut diag = vec![0.0; n];
        for (dofs, &ee) in self.edof.iter().zip(e) {
            for (i, &d) in dofs.iter().enumerate() {
                if let Some(v) = diag.get_mut(d) {
                    *v += ee * at(&self.ke, i, i);
                }
            }
        }
        for ((v, &fx), ui) in diag.iter_mut().zip(&self.fixed).zip(u.iter_mut()) {
            if fx {
                *v = 1.0;
                *ui = 0.0;
            }
        }
        let mut q = vec![0.0; n];
        self.apply(e, u, &mut q);
        let mut r: Vec<f64> = b
            .iter()
            .zip(&q)
            .zip(&self.fixed)
            .map(|((b, q), &fx)| if fx { 0.0 } else { b - q })
            .collect();
        let mut z: Vec<f64> = r.iter().zip(&diag).map(|(r, d)| r / d).collect();
        let mut p = z.clone();
        let mut rz = dot(&r, &z);
        let stop = CG_TOL * dot(b, b).sqrt();
        for it in 0..CG_MAX_ITER {
            if dot(&r, &r).sqrt() <= stop {
                return Ok(it);
            }
            self.apply(e, &p, &mut q);
            let alpha = rz / dot(&p, &q);
            for (((ui, ri), pi), qi) in u.iter_mut().zip(r.iter_mut()).zip(&p).zip(&q) {
                *ui += alpha * pi;
                *ri -= alpha * qi;
            }
            for ((zi, ri), di) in z.iter_mut().zip(&r).zip(&diag) {
                *zi = ri / di;
            }
            let rz_new = dot(&r, &z);
            let beta = rz_new / rz;
            rz = rz_new;
            for (pi, zi) in p.iter_mut().zip(&z) {
                *pi = zi + beta * *pi;
            }
        }
        Err(format!(
            "CG did not reach {CG_TOL:e} in {CG_MAX_ITER} iterations"
        ))
    }

    /// Total compliance and its derivative w.r.t. rho (zero on kept cells). `u` holds one
    /// displacement vector per load case; it is the warm start and is overwritten.
    pub fn analyse(&self, rho: &[f64], u: &mut [Vec<f64>]) -> Result<(f64, Vec<f64>), String> {
        let pb = self.pb;
        let e: Vec<f64> = rho
            .iter()
            .map(|r| pb.e * (EMIN + (1.0 - EMIN) * r.powf(PENAL)))
            .collect();
        let mut c = 0.0;
        let mut ce = vec![0.0; rho.len()];
        for (f, uc) in self.f.iter().zip(u.iter_mut()) {
            self.pcg(&e, f, uc)?;
            c += dot(f, uc);
            for (cei, dofs) in ce.iter_mut().zip(&self.edof) {
                let ue = dofs.map(|d| uc.get(d).copied().unwrap_or(0.0));
                *cei += self
                    .ke
                    .iter()
                    .zip(&ue)
                    .map(|(krow, ui)| ui * dot(krow, &ue))
                    .sum::<f64>();
            }
        }
        let dc = rho
            .iter()
            .zip(&ce)
            .zip(&self.kept)
            .map(|((r, ce), &k)| {
                if k {
                    0.0
                } else {
                    -PENAL * (1.0 - EMIN) * pb.e * r.powf(PENAL - 1.0) * ce
                }
            })
            .collect();
        Ok((c, dc))
    }

    /// Derivative w.r.t. rho -> derivative w.r.t. design x (projection, filter^T = filter).
    pub fn chain(&self, g: &[f64], slope: &[f64]) -> Vec<f64> {
        let y: Vec<f64> = g
            .iter()
            .zip(slope)
            .zip(&self.hs)
            .map(|((g, s), h)| g * s / h)
            .collect();
        self.h
            .iter()
            .map(|row| {
                row.iter()
                    .map(|&(i, w)| w * y.get(i).copied().unwrap_or(0.0))
                    .sum()
            })
            .collect()
    }

    /// OC update with bisection on lambda against the projected volume.
    pub fn oc(&self, x: &[f64], dc: &[f64], dv: &[f64], beta: f64) -> Vec<f64> {
        let gain: Vec<f64> = dc.iter().zip(dv).map(|(d, v)| (-d).max(0.0) / v).collect();
        let gmax = gain
            .iter()
            .zip(&self.kept)
            .filter(|(_, k)| !**k)
            .fold(f64::NEG_INFINITY, |m, (g, _)| m.max(*g));
        let update = |lam: f64| -> Vec<f64> {
            x.iter()
                .zip(&gain)
                .zip(&self.kept)
                .map(|((&xi, g), &k)| {
                    if k {
                        xi
                    } else {
                        (xi * (g / lam).sqrt())
                            .max((xi - MOVE).max(0.0))
                            .min((xi + MOVE).min(1.0))
                    }
                })
                .collect()
        };
        let (mut l1, mut l2) = (0.0, 1e4 * gmax + 1e-30);
        let mut xn = None;
        for _ in 0..200 {
            if l2 - l1 <= 1e-9 * (l1 + l2) {
                break;
            }
            let mid = 0.5 * (l1 + l2);
            let cand = update(mid);
            if self.volume(&self.physical(&cand, beta).0) > self.pb.volfrac {
                l1 = mid;
            } else {
                l2 = mid;
            }
            xn = Some(cand);
        }
        xn.unwrap_or_else(|| update(l2))
    }
}

pub fn solve(pb: &Problem, log: Option<&dyn Fn(&str)>) -> Result<Res, String> {
    let m = Model::new(pb)?;
    let mut res = Res {
        kept_cells: m.kept.iter().filter(|k| **k).count(),
        ..Res::default()
    };
    let mut x: Vec<f64> = m
        .kept
        .iter()
        .map(|&k| if k { 1.0 } else { pb.volfrac })
        .collect();
    let free: Vec<f64> = m.kept.iter().map(|&k| if k { 0.0 } else { 1.0 }).collect();
    let mut u = vec![vec![0.0; m.ndof()]; pb.loads.len()];
    let mut beta: f64 = 1.0;
    for it in 0..pb.iterations {
        if pb.beta_every > 0 && it > 0 && it % pb.beta_every == 0 && beta < pb.beta_final {
            beta = (2.0 * beta).min(pb.beta_final);
        }
        let (rho, slope) = m.physical(&x, beta);
        let (c, dc_rho) = m.analyse(&rho, &mut u)?;
        let dc = m.chain(&dc_rho, &slope);
        let dv: Vec<f64> = m
            .chain(&free, &slope)
            .into_iter()
            .map(|v| v.max(1e-12))
            .collect();
        x = m.oc(&x, &dc, &dv, beta);
        let rho_new = m.physical(&x, beta).0;
        res.compliance.push(c);
        res.volume.push(m.volume(&rho_new));
        res.beta.push(beta);
        res.rho = rho_new;
        if let Some(log) = log {
            log(&format!(
                "it {it:3}  beta {beta:5.1}  c {}  vol {:.6}",
                py_e(c, 9),
                m.volume(&res.rho)
            ));
        }
    }
    Ok(res)
}

/// The four reference cases, in the order of `cases.py`.
pub fn cases() -> Vec<(&'static str, Problem)> {
    let side = |axis, max| Region::Side {
        axis,
        max,
        depth: 0.01,
    };
    let ball = |x, y, z| Region::Ball {
        centre: [x, y, z],
        r: 1.01,
    };
    let cantilever = Problem {
        n: [30, 10, 10],
        nu: 0.33,
        support: side(0, false),
        loads: vec![(ball(30.0, 5.0, 0.0), [0.0, 0.0, -100.0])],
        volfrac: 0.3,
        rmin: 1.5,
        iterations: 50,
        beta_final: 1.0,
        beta_every: 0,
        e: 70000.0,
    };
    vec![
        ("cantilever_30x10x10", cantilever.clone()),
        (
            "cantilever_30x10x10_heaviside16",
            Problem {
                iterations: 90,
                beta_final: 16.0,
                beta_every: 15,
                ..cantilever.clone()
            },
        ),
        (
            "bridge_40x10x8_two_cases",
            Problem {
                n: [40, 10, 8],
                support: Region::Union(vec![side(0, false), side(0, true)]),
                loads: vec![
                    (ball(13.0, 5.0, 8.0), [0.0, 0.0, -50.0]),
                    (ball(27.0, 5.0, 8.0), [0.0, 0.0, -50.0]),
                ],
                volfrac: 0.2,
                rmin: 2.0,
                ..cantilever.clone()
            },
        ),
        (
            "tower_16x16x16_oblique",
            Problem {
                n: [16, 16, 16],
                nu: 0.3,
                support: side(2, false),
                loads: vec![(ball(8.0, 8.0, 16.0), [100.0, 0.0, -50.0])],
                volfrac: 0.15,
                rmin: 1.8,
                ..cantilever
            },
        ),
    ]
}

/// Python-style exponent format: 6.888255535e+01.
pub fn py_e(v: f64, prec: usize) -> String {
    let s = format!("{v:.prec$e}");
    match s.split_once('e') {
        Some((m, ex)) => {
            let n: i32 = ex.parse().unwrap_or(0);
            format!("{m}e{}{:02}", if n < 0 { '-' } else { '+' }, n.abs())
        }
        None => s,
    }
}

/// Runs the four cases (one thread each) and compares them with a reference JSON file.
/// Returns the report and the number of quantities outside the 0.4 % band.
pub fn run_check(path: &str) -> Result<(String, usize), String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let reference: serde_json::Value =
        serde_json::from_str(&text).map_err(|e| format!("{path}: {e}"))?;
    let cases = cases();
    let runs: Vec<Result<(Res, f64), String>> = std::thread::scope(|s| {
        let handles: Vec<_> = cases
            .iter()
            .map(|(_, pb)| {
                s.spawn(move || {
                    let t = Instant::now();
                    solve(pb, None).map(|r| (r, t.elapsed().as_secs_f64()))
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| {
                h.join()
                    .unwrap_or_else(|_| Err("case thread panicked".into()))
            })
            .collect()
    });
    let mut out = format!(
        "{:34} {:17} {:>16} {:>16} {:>10}\n",
        "case", "quantity", "ours", "reference", "diff %"
    );
    let mut bad = 0;
    for ((name, _), run) in cases.iter().zip(runs) {
        let (r, dt) = run.map_err(|e| format!("{name}: {e}"))?;
        let got = [
            (
                "compliance_iter0",
                r.compliance.first().copied().unwrap_or(f64::NAN),
            ),
            (
                "compliance_final",
                r.compliance.last().copied().unwrap_or(f64::NAN),
            ),
            ("volume_final", r.volume.last().copied().unwrap_or(f64::NAN)),
            ("iterations", r.compliance.len() as f64),
            ("kept_cells", r.kept_cells as f64),
        ];
        for (k, v) in got {
            let rv = reference
                .get(name)
                .and_then(|c| c.get(k))
                .and_then(serde_json::Value::as_f64)
                .ok_or_else(|| format!("{path}: no {name}.{k}"))?;
            let d = 100.0 * (v - rv) / rv;
            let exact = k == "iterations" || k == "kept_cells";
            let is_out = if exact {
                v != rv
            } else {
                d.abs() > 0.4 || d.is_nan()
            };
            bad += usize::from(is_out);
            let ds = if d >= 0.0 {
                format!("+{}", py_e(d, 2))
            } else {
                py_e(d, 2)
            };
            out += &format!(
                "{name:34} {k:17} {:>16} {:>16} {ds:>10}{}\n",
                py_e(v, 9),
                py_e(rv, 9),
                if is_out { "  OUT" } else { "" }
            );
        }
        out += &format!("{name:34} run time {dt:.1} s\n");
    }
    out += &format!("{bad} outside 0.4 %");
    Ok((out, bad))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn element_stiffness_symmetric_with_rigid_modes() {
        let ke = element_stiffness(0.3);
        for (i, row) in ke.iter().enumerate() {
            assert!(row[i] > 0.0);
            for (j, v) in row.iter().enumerate() {
                assert!((v - ke[j][i]).abs() < 1e-14);
            }
        }
        // 3 translations and 3 rotations (omega x X) give zero force
        let mut modes = Vec::new();
        for a in 0..3 {
            let mut t = [0.0; 24];
            let mut w = [0.0; 3];
            w[a] = 1.0;
            let mut r = [0.0; 24];
            for (n, c) in CORNERS.iter().enumerate() {
                t[3 * n + a] = 1.0;
                let p = c.map(|v| v as f64);
                let rot = [
                    w[1] * p[2] - w[2] * p[1],
                    w[2] * p[0] - w[0] * p[2],
                    w[0] * p[1] - w[1] * p[0],
                ];
                r[3 * n..3 * n + 3].copy_from_slice(&rot);
            }
            modes.push(t);
            modes.push(r);
        }
        for m in modes {
            for row in &ke {
                assert!(dot(row, &m).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn filter_rows_sum_to_one_and_symmetric() {
        let (h, hs) = build_filter([5, 4, 3], 1.8);
        for (i, (row, s)) in h.iter().zip(&hs).enumerate() {
            assert!((row.iter().map(|(_, w)| w / s).sum::<f64>() - 1.0).abs() < 1e-14);
            for &(j, w) in row {
                assert!(h[j].iter().any(|&(k, v)| k == i && v == w));
            }
        }
    }

    fn small() -> Problem {
        Problem {
            n: [8, 4, 4],
            nu: 0.3,
            support: Region::Side {
                axis: 0,
                max: false,
                depth: 0.01,
            },
            loads: vec![(
                Region::Ball {
                    centre: [8.0, 2.0, 0.0],
                    r: 1.01,
                },
                [0.0, 0.0, -1.0],
            )],
            volfrac: 0.3,
            rmin: 1.5,
            iterations: 20,
            beta_final: 4.0,
            beta_every: 5,
            e: 70000.0,
        }
    }

    #[test]
    fn oc_meets_volume() {
        let pb = small();
        let m = Model::new(&pb).unwrap();
        let x: Vec<f64> = m
            .kept
            .iter()
            .map(|&k| if k { 1.0 } else { pb.volfrac })
            .collect();
        let (rho, slope) = m.physical(&x, 4.0);
        let mut u = vec![vec![0.0; m.ndof()]];
        let (_, dcr) = m.analyse(&rho, &mut u).unwrap();
        let free: Vec<f64> = m.kept.iter().map(|&k| if k { 0.0 } else { 1.0 }).collect();
        let dc = m.chain(&dcr, &slope);
        let dv: Vec<f64> = m
            .chain(&free, &slope)
            .into_iter()
            .map(|v| v.max(1e-12))
            .collect();
        let xn = m.oc(&x, &dc, &dv, 4.0);
        assert!((m.volume(&m.physical(&xn, 4.0).0) - pb.volfrac).abs() < 1e-6);
        assert!(
            xn.iter()
                .zip(&m.kept)
                .all(|(&v, &k)| (0.0..=1.0).contains(&v) && (!k || v == 1.0))
        );
    }

    #[test]
    fn small_problem_converges() {
        let r = solve(&small(), None).unwrap();
        assert_eq!(r.compliance.len(), 20);
        assert_eq!(r.beta.last(), Some(&4.0));
        assert!(r.compliance[19] < 0.5 * r.compliance[0]);
        assert!((r.volume[19] - 0.3).abs() < 1e-6);
    }

    #[test]
    fn python_exponent_format() {
        assert_eq!(py_e(68.88255535, 9), "6.888255535e+01");
        assert_eq!(py_e(-4.8e-7, 2), "-4.80e-07");
    }

    #[test]
    #[ignore = "full reference run, about a minute in release mode"]
    fn reference_cases_within_band() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/reference3d.json");
        let (report, bad) = run_check(path).unwrap();
        println!("{report}");
        assert_eq!(bad, 0);
    }
}
