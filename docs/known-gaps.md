# Known gaps and deferred work

These were found in the December 2026 setup audits and deliberately left for later. Remove an entry when it's done, and add new ones as they're found.

## Converter (`sim/scripts/RD/research_export.js` in the VisualPDE repo)

- **Noisy grid-step warning.** "The domain is not a whole number of grid steps" fires on about 1 in 5 presets, e.g. `heatEquation`. It's accurate, but it may need demoting to an informational note once the solvers define how they handle `L_x`.
- **Invalid species names.** Unnamed slots are filled with `u`, `v`, `w`, …, whereas the web uses placeholders, and the web resets invalid names (e.g. `2u`) to the defaults while the converter passes them through.
- **Periodic at one end.** `NavierStokes` and `differentialStiffness` export a species as periodic at only one end of an axis. The browser appears to clamp an unlisted side when the opposite one is given (`clampSpeciesToEdgeShader`), which is closer to a zero Neumann condition, so check what the converter should write.
- **`interior` and `exterior`**, which the web's shaders define, are not reported as web-only features.
- **`outputs.plot`** is not scanned for web-only features.
- **The export buttons are hidden.** "Research spec" and "Open in hub" sit in the developer tools and appear only after `?research` (ADR 0006). A visible "Export to VisualPDE Research" button, and a download of generated code, wait until the backends are ready for general users.

## Spec

- **Masked domains:** ADR 0010 defines the boundary conditions on a mask. `spec/README.md` should say the same at the next spec version, and the converter's warning about it can then go.
- **Web-only features** still to decide on, in order of how many presets they unlock (see `fixtures/coverage.md`): random initial conditions, images, explicit `dx`/`dy`/`dt`, one-sided derivatives, ghost BCs, white noise, non-local evaluation, `Int(...)`.
- **Anisotropic diffusion length** isn't checked against `domain.dimension` by the schema or by `Problem`; `discretise` checks it in both backends.

## Python

- `Problem` doesn't parse boundary-condition values, the mask indicator or substitutions. `discretise` parses all but the mask, so the portable fixtures are covered once they discretise.
- **Bundle the schema into the wheel** before the first release (`spec.py:schema_path`). Hatch's `force-include` broke editable installs, so it needs another approach (e.g. a build hook that copies the schema in).
- A species named after a built-in function (e.g. `H`) shadows it, so calls to that function fail. The web reserves these names.

## Solvers (both backends)

- `discretise` refuses 3D domains, masks that change in time (`FHNGrowingHeart`, `KellerSegelGrowingHeart`), periodic species on masked domains, Dirichlet conditions that differ between the sides of a masked domain, a species that is periodic at only one end of an axis (`NavierStokes`, `differentialStiffness`), and the web's undocumented `interior` and `exterior` (`heatEquationDrawDomain`). That leaves 121 of the 126 portable fixtures running (see the skips in `test_portable_fixtures_take_finite_steps_as_in_the_browser`).
- Algebraic species lag by one step in the browser but not in the backends, and the browser finds the edge of a mask slightly differently (ADR 0010).
- The web grid and schemes (ADR 0007) haven't been compared with output from the browser itself, which would need a way to export the browser's fields. Differences remain in single-precision arithmetic, and in how the browser discretises variable and cross-diffusion coefficients. The number of cells, $\lfloor L/h \rfloor$, is taken from the evaluated bounds, which can round to one more cell than the browser's `floor(domainWidth / h)` when $L/h$ is within rounding of a whole number (as can the converter's `webPoints`). In 1D the browser's `L_min` is the smaller of `L_x` and the canvas height, but the backends' is `L_x`.
- `^` with a negative base and a non-integer exponent, and `sqrt` or `log` of a negative number, give NaN in both backends. The web's `safepow` instead extends the power by parity. `^` chains also associate differently: right to left in Python, left to right in MATLAB.
- Boundary values can't use derivatives (`u_x`), and a Dirichlet value that depends on another species' Dirichlet value sees it before it is set.
- Convergence checks (ADR 0007, ADR 0009) refine only in space, comparing the final times; they don't measure the error in time on its own. The hub's checks halve the spacing at each level; other ratios lose the nesting of the grids (ADR 0009). Finer levels nest only when the spacing divides every side, and the comparison interpolates otherwise.
- Each finer level of a convergence check has 4 times the nodes of the one before in 2D. With RK45, whose stable step shrinks like $h^2$, it does about 16 times the work: the hub's Gray–Scott example takes about 3 s, and its runs at half and a quarter of the spacing about 40 s and 10 minutes. BDF's cost per step grows faster than the number of nodes, as Python factorises with SciPy's serial SuperLU (ADR 0008). A check's runs also start at once, competing for the CPU; running them one after the other would help.
- `atol = 0` works in Python but `ode15s` refuses it in MATLAB.

## MATLAB

- CI runs the MATLAB tests, but the Python–MATLAB comparison (`test_python_and_matlab_agree`) runs only locally, where both are installed.
- Species names become struct field names in `sol.fields`, so a name that isn't a valid MATLAB identifier (e.g. `end`) fails there.

## Run directory and hub (ADRs 0005 and 0006)

- Renaming a file into place while a reader holds it open fails on Windows; neither backend retries, and Windows is untested.
- `matlab -batch` cannot record its own cancellation (ADR 0005), and neither can Python on `SIGKILL`.
- The CI MATLAB job is skipped while the repository is private (setup-matlab is licence-free only in public repositories), so MATLAB is tested only locally until then.
- Progress is reported from the right-hand side's evaluation times, so implicit methods can report a time slightly ahead of the last accepted step.
- The hub's viewer shows species only: it can't yet evaluate `outputs.plot` when that is an expression, so it shows the first species instead. Its 1D plot has no axes beyond the value range.
- The hub stops its runs when it exits normally. If it is killed, its runs carry on and a new hub shows them as cancelled until they finish.
- The hub runs MATLAB only from a checkout of this repository (it adds `matlab/` to MATLAB's path); a packaged install has no MATLAB code yet.
- The launch scripts run the hub from a checkout of this repository, as the package isn't published. They have been tried on macOS only: `launch.ps1` (including how PowerShell passes `--port`) and Linux are untested, as is installing uv on a clean machine. On Windows, closing the hub's window may not stop its runs, as only Ctrl-C is handled there.
- The hub's equations show the system only, not the initial and boundary conditions. Its checks use the Python backend, so an expression MATLAB can't handle is only found when MATLAB runs. Errors found by evaluating an expression (rather than parsing it) are shown for the spec as a whole, not beside their field.
- The hub typesets names with SymPy, which reads suffixes as modifiers: `u__2` appears as $u^2$ and `xhat` as $\hat{x}$. Products written number-last show that way (`u 0.5`).
- Cancelling a run on Windows uses `taskkill /T`; Windows is untested.
- The hub chooses free ports from 8737, but the website tries only the port it last learnt from `?hubPort=` (default 8737). A hub on another port needs its Simulator button pressed once.
- The domain and boundary-condition editor waits on the spec's definition of boundary conditions on masks.
- The hub's editor keeps a problem's structure fixed. Adding, removing and renaming species and parameters, and changing the domain or its dimension, is planned for later.

## CI

- There is no CI budget, so jobs that cost minutes while the repository is private wait until it is public: MATLAB, and the hub's smoke test on macOS and Windows. Until then these are checked locally.
- `ci.yml` runs on both `push` and `pull_request`, so PR branches run twice.

## Environment

- iCloud Drive syncs `~/Documents`, which causes hidden `.pth` files, "name 2.json" copies and slow cold reads. See the iCloud section of `CLAUDE.md`.
