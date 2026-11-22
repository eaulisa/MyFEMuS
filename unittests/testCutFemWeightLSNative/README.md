# Native CutFEM tests

The active tests execute the library through `applications/MultiPhase/ex47`.
They cover all six enriched elements, prepared data, fitted weights, independent
analytic references, and degree-13 spatial moments.

Build this directory independently or enable `BUILD_TESTING` in the main build,
then run `ctest --output-on-failure`.

The `cutfem_hex27_elements` test replays the original 28 HEX27 cells, the budget retry on 12972, and the face tangency on 74158 through the combined physical-weight API at order 5 and tolerance `1e-8`. Each fixture record contains the element number, its 27 original rows of `psi x y z`, and 56 rows of reference moments in the order `volume tangential nx ny nz`. The original 28 references use a separate graph integrator with 64-point Gauss–Legendre quadrature. The two later references use tighter fixed-axis integrations. Unit-cube monomials are ordered by increasing total degree, then decreasing x and y exponents. The checks use absolute error for volume, relative error for the tangential weight, and error divided by `1 + abs(reference)` for signed normals.

Element 74158 also checks that an independent volume-and-tangential call completes without a warning and returns the same two weight vectors as the combined call.

The previous primitive-interface suite is retained in `old/` for reference.
It belongs to the implementation archived under `src/quadrature/cutfem_ls/old/`
and is excluded from the active build.

Run `MultiPhase_ex47 --test-nodal-families` for unit-domain, FEMuS basis, mixed geometry, and rounding checks. Use `--benchmark-nodal-families` for paired degree-five timings on planar, curved, and boundary-crossing cuts. The HEX fixture test also replays each cut with HEX8 and HEX20 fields on its recorded geometry.
