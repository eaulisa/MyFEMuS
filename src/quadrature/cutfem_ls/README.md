# Native level-set quadrature

`CutFemWeight_LS.hpp` is the global native weight class. `CutFemLevelSetData.hpp` infers the native FIRST, SERENDIPITY or SECOND space independently for level-set and geometry data from their FEMuS nodal counts. Each uses unit coordinates on the tensor cell, simplex or triangular prism. The implementation was promoted from ex47 at baseline `e7f9724713afcb6bab24d5ec388d84b244e14b3b`.

For HEX8/20/27, TET4/10/15 and WEDGE6/15/21, `rule.SetSpatialFallback(true,50000)` enables a bounded adaptive attempt for volume with tangential or signed normal weights. A forecast above the cap, exhausted work or an unresolved adaptive accuracy check switches to three fixed 128 × 128 Gauss sweeps with GL64 on positive fiber intervals. Exact phase and affine-simplex formulas can finish without spending this budget. `rule.GetLastSpatialFallbackWork()` reports the adaptive axis (0–2, 3 unused), evaluations, triggering forecast and fixed-rule work. The default is disabled and `SetHexFallback` retains its HEX-only meaning.

On TET and WEDGE the fixed sweeps follow native simplex or prism fibers. Edge crossings, face tangencies and interior critical heights delimit the outer panels. Fiber-boundary crossings and discriminant roots delimit middle panels, with quadratic endpoint smoothing at folds. Each panel gets a minimum share of the 128 nodes and the rest follow panel length.

The physical-weight paths test the supplied coordinate nodes for affinity in unit coordinates, reuse one cofactor for an affine map, and also reuse its transformed gradient when that gradient is constant. In one dimension the cofactor is always one.

The active headers contain the ex47 data, graph/endpoint integration, fitting, quadrature rules, and their required polynomial and geometry operations. `FELevelSetMoments::LineIntegration` is the single LINE kernel class. The former empty derived wrapper is removed. The coefficient graph qualification and exact univariate validation used by ex47 are retained directly in the active planar integrator.

The 28 former native headers and their TODO are preserved byte-for-byte in `old/`. That directory is absent from the include paths and build sources. Application-only tangential factors belong to `applications/MultiPhase/includeLS/TangentialSurfaceFactors.hpp`.

For the public interface and migration validation, see `applications/MultiPhase/ex47/INTEGRATION.md` and `MIGRATION.md`.
