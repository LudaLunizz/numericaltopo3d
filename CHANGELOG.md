# Changelog

## 0.2.2 (2026-12-25)

- The README now opens with a demo GIF of the solver. No change in the code.

## 0.2.1 (2026-12-22)

- The README now ends with a copyright line. No change in the code since 0.2.0.

## 0.2.0 (2026-12-17)

- Rust port: a `numericaltopo3d` crate next to the Python package, with the same maths as `core.py`
  and a Jacobi-preconditioned conjugate gradient (matrix-free, relative residual 1e-12) in place of
  SuperLU. `cargo run --release -- --check reference3d.json` runs the four cases: all within 4e-5 %
  of the reference, matching the Python numbers, in about 30 s.
- CI: a Rust job (tests, clippy, the full check) next to the Python job.

## 0.1.0 (2026-12-17)

- First release: clean-room 3D SIMP referee. Hexahedral finite elements, several load cases, kept
  cells at the loads, cone density filter, Heaviside projection with beta doubling, optimality
  criteria with a volume bisection through the filter and the projection.
- `solve(Problem)` library function and a `numericaltopo3d` command that runs the reference cases.
- Four reference cases matching `topo3d.rs` of the Generative Design Engine plugin within 4e-5 %
  (`check.py`, band 0.4 %).
- Tests: element stiffness, beam-theory check, filter, OC volume, the four cases (12 tests).
