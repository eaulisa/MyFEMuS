# Native CutFEM tests

Build this directory independently or enable `BUILD_TESTING` in the main build, then run `ctest --output-on-failure`.

The active tests use the public library from `applications/MultiPhase/ex47` on all 17 FEMuS nodal families. The linear and serendipity suites repeat the seeded basis, derivative, Bernstein, restriction, chart and fiber checks. Physical-weight tests cover unit-domain moments, all integration axes, small caps, two planar interfaces, circles and spheres where representable, and independent level-set and mapping orders.

The three recorded HEX tests run the same 49 cells through separate two-weight and five-weight rule instances at degree 5 and absolute and relative tolerances of `1e-8`. HEX8 retains the first eight level-set values, HEX20 the first twenty, and all three retain the 27 recorded mapping coordinates. All 56 unit-cube monomials are checked for every returned component, including equality of the two shared weight vectors and the predicted-budget retry on HEX27 element 12972.

The HEX27 fixture contains 27 rows of `psi x y z` and 56 rows of `volume tangential nx ny nz` per cell. The reduced fixtures contain only the moment rows. Rows increase in total degree, then decrease in x and y exponent. The original 28 HEX27 references use independent 64-point graph quadrature. The remaining HEX27 and HEX20 references use tighter fixed-axis integration. HEX8 uses independent trilinear graph quadrature with the original physical mapping. Run `python reference_hex8.py data/hex27_degree5.txt --element ID` to regenerate a HEX8 reference with NumPy and SciPy. Its default is 96 Gauss points per transformed half interval. For 17139 and 1744 use `--order 192`, and for 67750 use `--order 256 --orientation 1`. The replay reports absolute volume error, surface error divided by `1 + abs(reference)`, and the additional original relative tangential criterion.

For level-3 elements 6357 and 74161, the HEX27 and HEX20 reference runs requested `1e-10` on the x and y outer axes, and HEX8 was cross-checked in two graph orientations.

Run `MultiPhase_ex47 --benchmark-nodal-families` for the planar, curved-formula and boundary-crossing synthetic cases. Run `MultiPhase_ex47 --benchmark-hex-elements data/hex27_degree5.txt` from this directory for per-cell CSV timings, including each lower polynomial evaluated in HEX27. The HEX timer starts after fitting-matrix and level-set object construction and stops when the requested physical weights return.

The three capped replays use `--benchmark-capped-hex-elements` with the same fixtures, report the work and forecast on the preferred axis, and time level-set preparation through the final fitted weights. An over-budget forecast switches directly to the fixed rule. The fixed approximation sums three 128 × 128 Gauss sweeps and uses 64 interior Gauss points per positive interval for volume. The fixed-rule regression compares its errors against the standalone three-sweep calculation in `hex_fixed_degree5_errors.txt`. Each row lists the element ID followed by the worst volume, tangential and signed-normal errors for HEX8, HEX20 and HEX27, in that order.

The previous primitive-interface suite remains in `old/` alongside the implementation archived under `src/quadrature/cutfem_ls/old/`.

Use `--test-fixed-hex-elements` with the same fixtures to exercise the zero-budget path and `--benchmark-curved-nodal-families` to time all 17 families on the distorted mapping.

Use `--test-spatial-fallback tet|wedge` for the bounded and fixed 3D rules at all three orders, including tilted and curved cuts, two interfaces, boundary and enclosed components, affine and distorted coordinates. `--benchmark-spatial-fallback tet|wedge` reports per-weight errors against independent vertical graph integration, work and time. Passing `data/hex27_degree5.txt` after the shape replays the 49 recorded cube fields at the native simplex or prism nodes and checks finite weights and the 50,000-evaluation policy at every order.
