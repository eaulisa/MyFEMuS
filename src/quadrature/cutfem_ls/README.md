# Native level-set quadrature

`CutFemWeight_LS.hpp` is the global native weight class. `CutFemLevelSetData.hpp` infers the native FIRST, SERENDIPITY or SECOND space independently for level-set and geometry data from their FEMuS nodal counts. Each uses unit coordinates on the tensor cell, simplex or triangular prism. The implementation was promoted from ex47 at baseline `e7f9724713afcb6bab24d5ec388d84b244e14b3b`.

For HEX8/20/27 volume with tangential or signed normal weights, `rule.SetHexFallback(true,50000)` enables a single adaptive attempt on the preferred axis (disabled by default). A forecast above the limit or an exhausted budget switches directly to fixed quadrature. `rule.GetLastHexFallbackWork()` reports the adaptive axis (0–2, 3 unused), evaluation count, forecast that triggered fallback, and fixed-rule work.

The physical-weight paths test the supplied coordinate nodes for affinity in unit coordinates, reuse one cofactor for an affine map, and also reuse its transformed gradient when that gradient is constant. In one dimension the cofactor is always one.

The active headers contain the ex47 data, graph/endpoint integration, fitting, quadrature rules, and their required polynomial and geometry operations. `FELevelSetMoments::LineIntegration` is the single LINE kernel class. The former empty derived wrapper is removed. The coefficient graph qualification and exact univariate validation used by ex47 are retained directly in the active planar integrator.

The 28 former native headers and their TODO are preserved byte-for-byte in `old/`. That directory is absent from the include paths and build sources. Application-only tangential factors belong to `applications/MultiPhase/includeLS/TangentialSurfaceFactors.hpp`.

For the public interface and migration validation, see `applications/MultiPhase/ex47/INTEGRATION.md` and `MIGRATION.md`.
