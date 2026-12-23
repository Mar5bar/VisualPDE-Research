# 0004: The VisualPDE presets as a shared test corpus

**Status:** accepted (17 December 2026)

## Decision

Every VisualPDE preset is converted to a spec and committed under `fixtures/presets/`. `scripts/sync_fixtures.sh` regenerates them from a VisualPDE checkout. `fixtures/coverage.md` records which presets use features that the spec doesn't define yet.

Every backend's test suite runs over these fixtures:
- **Now:** every fixture validates against the schema, and every portable fixture (one whose `features` are supported) parses into a `Problem` (Python) or loads (MATLAB).
- **WP1:** portable 1D and 2D fixtures discretise and take a few steps without error, and the explicit schemes reproduce the web's behaviour (`provenance.web`).
- **Later:** a curated subset gets reference solutions and convergence checks.

## Rationale

- More than 200 real models, already curated, exercise the expression language, boundary conditions and cross-diffusion, at no cost.
- `coverage.md` is a ready-made, data-driven to-do list for spec features: implement whatever unlocks the most presets.
- If a web change breaks the converter, it shows up as a fixture diff when the fixtures are regenerated.
