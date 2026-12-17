# Known gaps and deferred work

These were found in the December 2026 setup audits and deliberately left for later. Remove an entry when it's done, and add new ones as they're found.

## Converter (`sim/scripts/RD/research_export.js` in the VisualPDE repo)

- **Noisy grid-step warning.** "The domain is not a whole number of grid steps" fires on about 1 in 5 presets, e.g. `heatEquation`. It's accurate, but it may need demoting to an informational note once the solvers define how they handle `L_x`.
- **Invalid species names.** Unnamed slots are filled with `u`, `v`, `w`, …, whereas the web uses placeholders, and the web resets invalid names (e.g. `2u`) to the defaults while the converter passes them through.
- **`outputs.plot`** is not scanned for web-only features.
- **No UI hook yet.** The "Export to VisualPDE Research" button and the code download are WP1 work. When wiring it up, pass the live `context.aspectRatio` (canvas height/width) and `context.domainScaleFactor` (`?sf=`). Without them the export assumes a square domain at scale factor 1.

## Spec

- **Masked domains:** the meaning of boundary conditions on the mask boundary isn't defined yet (the converter warns about this).
- **Web-only features** still to decide on, in order of how many presets they unlock (see `fixtures/coverage.md`): random initial conditions, images, explicit `dx`/`dy`/`dt`, one-sided derivatives, ghost BCs, white noise, non-local evaluation, `Int(...)`.
- **Anisotropic diffusion length** isn't checked against `domain.dimension` by the schema or by Python.

## Python

- `Problem` doesn't parse boundary-condition values, the mask indicator or substitutions, so the portable-fixture test doesn't cover them.
- **Bundle the schema into the wheel** before the first release (`spec.py:schema_path`). Hatch's `force-include` broke editable installs, so it needs another approach (e.g. a build hook that copies the schema in).
- A species named after a built-in function (e.g. `H`) shadows it, so calls to that function fail. The web reserves these names.
- `discretise` and `solve` are stubs (WP1).

## MATLAB

- No CI yet; add `matlab-actions/run-tests` once there's solver code.

## CI

- `ci.yml` runs on both `push` and `pull_request`, so PR branches run twice.

## Environment

- iCloud Drive syncs `~/Documents`, which causes hidden `.pth` files, "name 2.json" copies and slow cold reads. See the iCloud section of `CLAUDE.md`.
