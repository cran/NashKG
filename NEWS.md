# NashKG 0.11.0

- Renamed the package from RNANash to NashKG for its first CRAN submission.
- Added a package overview and linked the fixed-budget solver, the general
  finite-game solver, and the exact gap calculation from their help pages.
- Updated the software citation and the examples for the fixed-budget study.

# RNANash 0.10.0

- Added `solve_nash_kg()` for deterministic, single-fidelity search on
  two-player grids. The paper and its replay use this entry point.
- Added a matched equilibrium-probability acquisition option and an
  observation-based equilibrium stopping rule.

# RNANash 0.9.0

- Added action-tuple initialization and a single named cost for high-only runs.
- Added a warning when low fidelity was requested and the solver bought no low
  evaluations. The examples now show an active low-fidelity pilot and transfer.
- Added summary and history plot methods. Printed solutions display the bounds on
  the grid minimum alongside the verified gap of the recommendation.
- Reduced the default dense-grid threshold to 512 to limit dense factorization.
- Documented the conditional leave-one-out scores and grouped fixed model constants.
- Added a vignette, citation information, and maintainer contact details.

