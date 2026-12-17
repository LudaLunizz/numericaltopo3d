# Changelog

## 0.1.0 (2026-12-17)

- First release: clean-room 3D SIMP referee. Hexahedral finite elements, several load cases, kept
  cells at the loads, cone density filter, Heaviside projection with beta doubling, optimality
  criteria with a volume bisection through the filter and the projection.
- `solve(Problem)` library function and a `numericaltopo3d` command that runs the reference cases.
- Four reference cases matching `topo3d.rs` of the Generative Design Engine plugin within 4e-5 %
  (`check.py`, band 0.4 %).
- Tests: element stiffness, beam-theory check, filter, OC volume, the four cases (12 tests).
