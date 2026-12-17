# Clean-room record

The writing agent's own notes, kept as written, with local folder names replaced by
descriptions.

## What I read

Files:
- the task description (problem, method, rules)
- `reference3d.json`
- a research note, `Density Filters, Heaviside Projection and Beta-Continuation in Topology Optimisation, December 2026.pdf` (first ~3000 characters via `pdftotext`; the task description was complete)
- our own earlier clean-room 2D Python solver: `pyproject.toml`, `LICENSE`, the file list of `src/` and `tests/`, and the first ~30 lines of the modules in `src/simp_topopt/`, read for style only. `LICENSE` here is that file with the copyright holder changed.

URLs: none. I did no web searches.

## Clean-room statement

I did not open, read, grep or search any file of the Generative Design Engine plugin (no `topo3d.rs`,
no local copy of the plugin, no git history, no GitHub copies). I did not open the held-back per-iteration numbers. I did not look
at any published topology-optimisation code or port (top3d/169-line, top88, top99, top71, PolyTop, the
Python ports). I fitted no constants to the reference numbers. The code was written from the method in
the task description and textbook hex8 finite elements.

## Design

- `core.py`: hex8 stiffness from 2x2x2 Gauss (B^T D B, unit cube, Jacobian h/2 I); regions
  `Side`/`Ball`/`Union`; `Model` builds the node/cell numbering, supports, evenly spread loads per case,
  kept cells, and the cone filter H with row sums Hs.
- The analysis puts together the global K in COO form, takes out the free DOFs and factors once with
  SuperLU (MMD on A^T+A, symmetric mode, no pivoting because K is SPD). It then solves all load cases
  against that factor. Compliance is f.u summed over the cases.
- The sensitivity chain is dC/drho (zeroed on kept cells), times the projection slope, divided by Hs,
  then multiplied by H^T. The volume sensitivity is the indicator of the free cells, chained the same
  way and floored at 1e-12.
- The OC step follows the task description exactly: the bisection bracket, the 1e-9 relative stop, at most 200
  halvings, and the volume of the new design taken through the filter and the projection at the current
  beta. The design is the one from the last mid. Kept cells stay at 1.
- beta doubles at it = k*beta_every (it > 0), capped at beta_final, before that iteration's analysis.
- `cases.py` holds the four cases. The CLI is `python -m numericaltopo3d <case|all> [-v]`.

## Run times (nice, OMP/OPENBLAS threads = 4)

| case | its | time |
|---|---|---|
| cantilever_30x10x10 | 50 | 35.8 s |
| cantilever_30x10x10_heaviside16 | 90 | 78.8 s |
| bridge_40x10x8_two_cases | 50 | 65.8 s |
| tower_16x16x16_oblique | 50 | 126.7 s |

The full `check.py` run takes 5 min 7 s. The full `pytest` run, slow cases included, takes 5 min 0 s:
12 passed.

## Final comparison (ours vs reference3d.json)

| case | quantity | ours | reference | diff % |
|---|---|---|---|---|
| cantilever_30x10x10 | compliance_iter0 | 6.888255535e1 | 6.888255535e1 | -5.8e-09 |
| | compliance_final | 6.071624108e0 | 6.071624079e0 | +4.8e-07 |
| | volume_final | 0.300000000 | 0.3 | 0 |
| | iterations / kept | 50 / 8 | 50 / 8 | equal |
| cantilever_30x10x10_heaviside16 | compliance_iter0 | 6.888255535e1 | 6.888255535e1 | -5.8e-09 |
| | compliance_final | 3.879071119e0 | 3.879069709e0 | +3.6e-05 |
| | volume_final | 0.300000000 | 0.3 | 0 |
| | iterations / kept | 90 / 8 | 90 / 8 | equal |
| bridge_40x10x8_two_cases | compliance_iter0 | 8.598259072e0 | 8.598259072e0 | +6.2e-10 |
| | compliance_final | 5.590674428e-1 | 5.590674450e-1 | -3.9e-07 |
| | volume_final | 0.200000000 | 0.2 | 0 |
| | iterations / kept | 50 / 32 | 50 / 32 | equal |
| tower_16x16x16_oblique | compliance_iter0 | 2.744533407e1 | 2.744533407e1 | -1.5e-08 |
| | compliance_final | 5.648222329e-1 | 5.648222322e-1 | +1.2e-07 |
| | volume_final | 0.150000000 | 0.15 | 0 |
| | iterations / kept | 50 / 16 | 50 / 16 | equal |

`check.py`: **0 outside 0.4 %**. All four cases agree to better than 1e-4 %.

## Rust port (0.2.0)

The Rust port (`Cargo.toml`, `src/lib.rs`, `src/main.rs`) was written by an AI coding agent from this
repository's Python referee only: `src/numericaltopo3d/` (`core.py`, `cases.py`, `__main__.py`),
`check.py`, `tests/test_referee.py`, `reference3d.json` and the README, plus the original task
description for the method. For crate conventions only (the `[lints]` block, `rust-toolchain.toml`,
`clippy.toml`, the CI layout, `.gitignore`) it read the config files of our own sibling crate
numericaltopo2d and grepped its sources for how it avoids indexing; it did not read its solver code.
It did not open, grep or list `topo3d.rs`, `stress3d.rs` or any other file of the Generative Design
Engine plugin, the held-back folder, or any published topology-optimisation code (top3d, top88,
top99, top71, PolyTop or ports), and it did no web searches. The one change of method is the linear
solver: SuperLU is replaced by a Jacobi-preconditioned CG to a relative residual of 1e-12.
