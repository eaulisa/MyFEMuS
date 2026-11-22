# Native CutFEM tests

Build this directory independently or enable `BUILD_TESTING` in the main build, then run `ctest --output-on-failure`.

The active tests use the public library from `applications/MultiPhase/ex47` on all 17 FEMuS nodal families. The linear and serendipity suites repeat the seeded basis, derivative, Bernstein, restriction, chart and fiber checks. Physical-weight tests cover unit-domain moments, all integration axes, small caps, two planar interfaces, circles and spheres where representable, and independent level-set and mapping orders.

The three recorded HEX tests run the same 47 cells through separate two-weight and five-weight rule instances at degree 5 and absolute and relative tolerances of `1e-8`. HEX8 retains the first eight level-set values, HEX20 the first twenty, and all three retain the 27 recorded mapping coordinates. All 56 unit-cube monomials are checked for every returned component, including equality of the two shared weight vectors and the predicted-budget retry on HEX27 element 12972.

The HEX27 fixture contains 27 rows of `psi x y z` and 56 rows of `volume tangential nx ny nz` per cell. The reduced fixtures contain only the moment rows. Rows increase in total degree, then decrease in x and y exponent. The original 28 HEX27 references use independent 64-point graph quadrature. The remaining HEX27 and HEX20 references use tighter fixed-axis integration. HEX8 uses independent trilinear graph quadrature with the original physical mapping. Run `python reference_hex8.py data/hex27_degree5.txt --element ID` to regenerate a HEX8 reference with NumPy and SciPy. Its default is 96 Gauss points per transformed half interval. For 17139 and 1744 use `--order 192`, and for 67750 use `--order 256 --orientation 1`. The replay reports absolute volume error, surface error divided by `1 + abs(reference)`, and the additional original relative tangential criterion.

Run `MultiPhase_ex47 --benchmark-nodal-families` for the planar, curved-formula and boundary-crossing synthetic cases. Run `MultiPhase_ex47 --benchmark-hex-elements data/hex27_degree5.txt` from this directory for per-cell CSV timings, including each lower polynomial evaluated in HEX27. The HEX timer starts after fitting-matrix and level-set object construction and stops when the requested physical weights return.

The previous primitive-interface suite remains in `old/` alongside the implementation archived under `src/quadrature/cutfem_ls/old/`.
