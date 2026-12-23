# numericaltopo3d

Clean-room Python reference implementation (with a Rust port, see "Rust" below) of 3D SIMP (Solid Isotropic Material with Penalisation)
topology optimisation on a regular grid of cubic cells. MIT licensed: free for anyone to use, also
commercially.

<img src="docs/demo.gif" width="860" alt="numericaltopo3d optimising a 3D cantilever: voxels thinning into a sharp truss as the projection sharpens">

It is a *referee*: a second, independent implementation used to check the numbers of another 3D
optimiser, the `topo3d.rs` module of the
[Generative Design Engine plugin for SolidCraft](https://github.com/LudaLunizz/Generative-design-plugin-for-SolidCraft).
It shares no code with that optimiser and none with any published topology-optimisation code. Its 2D
siblings are [numericaltop](https://github.com/LudaLunizz/numericaltop) (Python) and
[numericaltopo2d](https://github.com/LudaLunizz/numericaltopo2d) (Rust).

The method:

- 8-node trilinear hexahedra (cube cells), isotropic linear elasticity, full 2 x 2 x 2 Gauss
  integration;
- SIMP interpolation `E(rho) = E (Emin + (1 - Emin) rho^3)`, `Emin = 1e-9`;
- a sparse direct solve (SuperLU, factored once per iteration and reused for every load case);
- several load cases: the objective is the sum of their compliances;
- cells touching a load are held solid ("kept cells");
- a cone density filter (`w = rmin - distance`), then a smoothed Heaviside projection about 0.5 whose
  sharpness `beta` doubles every `beta_every` iterations up to `beta_final`;
- an optimality-criteria update with move limit 0.2 and a bisection on the multiplier, so the volume
  of the new design, through the filter and the projection, meets the target.

## Install

```bash
python3 -m venv .venv
.venv/bin/pip install .
```

NumPy and SciPy are the only dependencies.

## Usage

Command line (runs one of the reference cases, or all of them):

```bash
numericaltopo3d cantilever_30x10x10 --verbose
numericaltopo3d all
```

As a library:

```python
from numericaltopo3d import Ball, Problem, Side, solve

pb = Problem(
    n=(30, 10, 10),                 # cells along x, y, z (cell edge 1 mm, origin at 0)
    nu=0.33,
    support=Side(0, False, 0.01),   # nodes on the x = 0 face held
    loads=[(Ball((30, 5, 0), 1.01), (0, 0, -100))],  # one load case: 100 N down, spread evenly
    volfrac=0.3,
    rmin=1.5,
    iterations=50,
    beta_final=1.0, beta_every=0,   # 16 / 15 sharpens the result towards solid/void
)
r = solve(pb)
print(r.compliance[-1], r.volume[-1], r.kept_cells)
print(r.rho.shape)  # physical density per cell
```

Regions: `Side(axis, max, depth)` (nodes within `depth` of a face of the box), `Ball(centre, r)` and
`Union((a, b, ...))`.

## Reference cases

All with `E = 70000` MPa, penal 3 and a fixed number of iterations (no early stop).

| case | grid | nu | support | load(s) | volfrac | rmin | its | beta |
|---|---|---|---|---|---|---|---|---|
| `cantilever_30x10x10` | 30x10x10 | 0.33 | x = 0 face | 100 N down at the tip, bottom middle | 0.3 | 1.5 | 50 | 1 |
| `cantilever_30x10x10_heaviside16` | 30x10x10 | 0.33 | x = 0 face | same | 0.3 | 1.5 | 90 | to 16, doubled every 15 |
| `bridge_40x10x8_two_cases` | 40x10x8 | 0.33 | both x end faces | two load cases, 50 N down on top at x = 13 and x = 27 | 0.2 | 2.0 | 50 | 1 |
| `tower_16x16x16_oblique` | 16x16x16 | 0.3 | z = 0 face | 100 N sideways + 50 N down, top middle | 0.15 | 1.8 | 50 | 1 |

`reference3d.json` holds the results of `topo3d.rs` (Generative Design Engine plugin, main `182074e`)
on these cases, run as a black box. `python check.py` runs all four and compares:

| case | final compliance, numericaltopo3d | `topo3d.rs` | difference |
|---|---|---|---|
| cantilever_30x10x10 | 6.071624108 | 6.071624079 | +4.8e-7 % |
| cantilever_30x10x10_heaviside16 | 3.879071119 | 3.879069709 | +3.6e-5 % |
| bridge_40x10x8_two_cases | 0.5590674428 | 0.5590674450 | -3.9e-7 % |
| tower_16x16x16_oblique | 0.5648222329 | 0.5648222322 | +1.2e-7 % |

The compliance of the uniform start (a pure finite-element check) agrees to about 1e-8 %, and the
volumes, iteration counts and kept cells are equal. The band `check.py` allows is 0.4 %. A full run
takes about 5 minutes on 4 threads.

## Tests

```bash
pip install pytest
python -m pytest -q              # everything, about 5 minutes
python -m pytest -q -m "not slow"  # without the four full runs
```

Element stiffness (symmetric, positive semi-definite, exactly 6 rigid-body modes), a slender solid
cantilever against beam theory (loose band: full-integration hexahedra are stiff in bending), filter
rows summing to 1, the optimality-criteria step meeting the volume, and the four reference cases.

## Rust

A Rust port of the referee sits next to the Python package (`src/lib.rs`, `src/main.rs`): the same
maths as `core.py`, with a Jacobi-preconditioned conjugate gradient (matrix-free, element by element,
warm started, relative residual 1e-12) in place of SuperLU. Its only dependency is `serde_json`.

```bash
cargo build --release
cargo run --release -- cantilever_30x10x10 --verbose   # one case (or `all`), same summary as the Python CLI
cargo run --release -- --check reference3d.json        # the four cases against the reference, exit 1 if any is outside 0.4 %
cargo test                                             # fast unit tests
cargo test --release -- --ignored                      # the full check as a test
```

The check runs the four cases in parallel (one thread each) and takes about 30 s (65 s CPU); the
numbers equal the Python ones to the digits shown above (final compliance within 4e-5 % of the
reference, the start compliance within 2e-8 %).

The Rust port was written from the clean-room Python referee in this repository only, see
[docs/CLEAN-ROOM.md](docs/CLEAN-ROOM.md).

## Clean room

The code was written by an AI coding agent in a separate sandbox. It worked from a written description
of the problem and the method, textbook finite elements, and the papers' text (Bendsøe & Sigmund 2003;
Sigmund 2007; Wang, Lazarov & Sigmund 2011). It did not open `topo3d.rs`, any other file of the plugin,
or any published topology-optimisation code or port (top3d / the 169-line code, top88, top99, top71,
PolyTop), and it did no web searches. Its full tool-call transcript was checked afterwards for reads
of those sources; there were none.

The written description was prepared by someone who had read `topo3d.rs`, so both implement the same
method on purpose. That is what makes the numbers comparable. It also means numericaltopo3d catches
coding mistakes in `topo3d.rs`, not a wrong choice of method. See [docs/CLEAN-ROOM.md](docs/CLEAN-ROOM.md)
for the agent's own record.

Not covered yet: the build-plate (overhang) layer filter of `topo3d.rs`.

## Licence

Copyright © 2026 LudaLunizz.

MIT, see [LICENSE](LICENSE).

Contact: hello@ludalunizz.com.
