# Known gaps and deferred work

These were found in the December 2026 setup audits and deliberately left for later. Remove an entry when it's done, and add new ones as they're found.

## Converter (`sim/scripts/RD/research_export.js` in the VisualPDE repo)

- **The handoff between the real website and hub has no automated test.** The website's browser tests use a stand-in for the hub. Whether **Open in hub** brings the hub's tab to the front is up to the browser, and has been checked in none: try it in Chrome, Safari and Firefox, with `GrayScott`, and with `Alan`, which has an image.
- **Noisy grid-step warning.** "The domain is not a whole number of grid steps" fires on about 1 in 5 presets, e.g. `heatEquation`. It's accurate, but it may need demoting to an informational note once the solvers define how they handle `L_x`.
- **Names the web reserves.** The converter replaces unusable species names with the defaults, as the web does, but doesn't know the names that the web's shaders reserve. Exports from the page are unaffected, as the web has already replaced those.
- **Combinations of conditions on a masked domain.** The web applies them on the sides of the box, but the spec applies them on the mask's boundary (ADR 0010), and the converter doesn't warn. No preset has them.
- **`outputs.plot`** is not scanned for web-only features.
- **Old option names in the fixtures.** `getResolvedPreset` doesn't translate names such as `reactionStrQ`, so the fixture for `floodingOxford` has no reaction for `d`. Exports from the page are unaffected.
- **Unused substitutions count.** `features` lists what a substitution uses even if no equation uses that substitution, so a backend may refuse a model that it could run.
- **The Research button is hidden.** It appears only with `?research` (ADR 0006). Showing it to everyone, and a download of generated code, wait until the backends are ready for general users. It isn't on the live website at all yet, so the hub's help and `docs/getting-started.md` say that sending a model is on its way: update both when it is. The hub's **New run** page already describes it, but its Simulator link goes to the live website.

- **Saved initial states are untested in a browser.** The conversion has tests, but not the page's part: exporting a simulation that starts from a saved checkpoint, such as `Banner`.

## Spec

- **Not defined:** `Conway` is a cellular automaton whose algebraic species uses its own last value, which the spec doesn't allow.
- **Anisotropic diffusion length** isn't checked against `domain.dimension` by the schema or by `Problem`; `discretise` checks it in both backends.

## Python

- `Problem` doesn't parse boundary-condition values, the mask indicator or substitutions. `discretise` parses all but the mask, so the portable fixtures are covered once they discretise.
- **Bundle the schema into the wheel** before the first release (`spec.py:schema_path`). Hatch's `force-include` broke editable installs, so it needs another approach (e.g. a build hook that copies the schema in).
- A species named after a built-in function (e.g. `H`) shadows it, so calls to that function fail. The web reserves these names.

## Solvers (every backend)

- **Optimisation** (ADR 0019). In MATLAB, boundary values that change with time recompute even their parts that never change, which matters in `FlowBentPipe`, and there is no single loop for the equations as in the others. `BDF` spends most of its time factorising in MATLAB and Julia, and in Python for the models that `ETDRK4` doesn't suit, whose diffusion gives it no preconditioner. The parts of equations that are repeated are computed once in Python only. Python's compiled loop (`kernel.py`) doesn't cover masks, and is slightly slower than NumPy on the simplest models. Julia's single loop (`kernel.jl`) doesn't cover masks, algebraic species or species that disagree on which axes are periodic.
- `discretise` refuses 3D domains, periodic species and ghost conditions on masked domains, Dirichlet conditions that differ between the sides of a masked domain, and a species that is periodic at only one end of an axis (which the converter never writes).
- Spectral space and `ETDRK4` (ADR 0013) suit only some models. Stiffness that comes from fast reactions, varying diffusion or an algebraic species' diffusion isn't treated exactly. The comparisons of the backends cover them on the two examples only, not the presets.
- A constant divided by zero, such as `1/0`, is refused by name in Python. In Julia the solve fails, saying that it blew up.
- Python cancels a term whose coefficient is written as 0, but MATLAB and Julia still count the names in it. So a model that uses `dt` only in such a term (the presets `CatValAcoustic` and `CatValShockTube`) defaults to `RK45` in Python and `rungeKutta4` in the others, which refuse adaptive methods for it.
- Spectral space refuses derivatives of expressions, and of species beyond `u_x` and `u_xx` (ADR 0018).
- `symplectic` (ADR 0016) suits only models whose species split into two groups that drive each other, 6 of the presets as they stand. Hamiltonian models that don't split, such as the nonlinear Schrödinger equation, would need an implicit method. Unlike the other methods, its default time step can differ between the backends by rounding.
- In spectral space, integrals and means still use the trapezoidal rule, which is only second order for a species that is zero at the boundary. The hub's snapshots of a convergence check still interpolate linearly, so they overstate the differences between spectral solutions when the spacing doesn't divide every side.
- The comparison between Python and MATLAB doesn't cover images, which the fixtures leave out. Each backend's own tests do.
- `Int(...)` and white noise give a node on the edge of a mask its whole cell, whereas the finite differences treat a Neumann or Robin edge as passing through the last node. The mismatch is first order in the spacing, like the staircase itself (ADR 0010).
- A PNG that stores its transparency as a colour key (tRNS), rather than an alpha channel, may be read as opaque in MATLAB. The hub always writes an alpha channel.
- BDF ignores integrals and values elsewhere in its Jacobian (ADR 0011).
- Near a Robin side whose flux depends on the species, derivatives that reach two nodes away are only first order on the website, which evaluates the flux at the current node rather than on the side.
- Algebraic species lag by one step in the browser but not in the backends, and the browser finds the edge of a mask slightly differently (ADR 0010).
- **Values beyond a Dirichlet side.** The browser reflects oddly through the value on the side, whereas the backends extrapolate quadratically. Where another species' equation uses a derivative there, chiefly in the flow presets, the browser's slope is the first-order one-sided difference and the backends' the second-order one. In `scripts/compare_browser.py` this is the largest difference left (up to about 0.8 of a field's range after 20 steps from the flow presets' impulsive starts). With odd reflection in Python, nearly all of those presets agree with the browser to within 5e-4, so copying the rule on the web grid, in every backend, would close the gap. Odd reflection also keeps fourth derivatives, such as `(u)_xxxx`, damped with only a Dirichlet condition, which quadratic extrapolation doesn't.
- Other differences from the browser that the comparison found: it doesn't impose Dirichlet values on algebraic species; a coefficient that mixes a periodic species with one that isn't differs at the ends; and the edges of masks differ (ADR 0010). The comparison leaves out presets with images, and those with algebraic species unless they use forward Euler. White noise can't be compared.
- The number of cells on the web grid, $\lfloor L/h \rfloor$, is taken from the evaluated bounds, which can round to one more cell than the browser's `floor(domainWidth / h)` when $L/h$ is within rounding of a whole number (as can the converter's `webPoints`). In 1D the browser's `L_min` is the smaller of `L_x` and the canvas height, but the backends' is `L_x`.
- `^` with a negative base and a non-integer exponent, and `sqrt` or `log` of a negative number, give NaN in both backends. The web's `safepow` instead extends the power by parity. `^` chains also associate differently: right to left in Python, left to right in MATLAB.
- Boundary values can't use derivatives (`u_x`), integrals or values elsewhere, and a Dirichlet value that depends on another species' Dirichlet value sees it before it is set.
- Convergence checks (ADR 0007, ADR 0009) refine only in space, comparing the final times; the hub's check of the error in time (ADR 0015) is separate, and compares the final times too. The hub's checks halve the spacing at each level; other ratios lose the nesting of the grids (ADR 0009). Finer levels nest only when the spacing divides every side, and the comparison interpolates otherwise.
- Each finer level of a convergence check has 4 times the nodes of the one before in 2D. With RK45, whose stable step shrinks like $h^2$, it does about 16 times the work: the hub's Gray–Scott example takes about 3 s, and its runs at half and a quarter of the spacing about 40 s and 10 minutes. BDF's cost per step grows faster than the number of nodes, as Python factorises with SciPy's serial SuperLU (ADR 0008). A check's runs also start at once, competing for the CPU; running them one after the other would help.
- `atol = 0` works only with `ETDRK4`. SciPy's methods would never finish where the solution is zero, and MATLAB's refuse it.

## MATLAB

- CI runs the MATLAB tests, but the Python–MATLAB comparison (`test_python_and_matlab_agree`) runs only locally, where both are installed.
- Species names become struct field names in `sol.fields`, so a name that isn't a valid MATLAB identifier (e.g. `end`) fails there.

## Julia

- Only Python can evaluate an expression at every node of a state (`SemiDiscrete.expression`), which the hub's viewer uses.
- **Before publishing it in the General registry:** check whether the registry needs `[compat]` entries for standard libraries, choose a licence (the repository has none, and the registry needs one in `julia/`; the FFTW library that FFTW.jl installs is under the GPL), and write a documentation site.
- `load_spec` makes only the checks that `Problem` relies on, not those of the full schema. For example, it ignores keys that it doesn't know.
- A species can't be called `t` or `dt`, which Python allows.
- `julia/examples/gray-scott-2d.json` is a copy of the one in `spec/examples`, so that the package stands alone. A test checks that they match.
- The Python–Julia comparison runs only where both are installed. Windows and Linux are untested. Julia 1.10 passes the package's own tests on macOS.

## Run directory and hub (ADRs 0005 and 0006)

- Renaming a file into place while a reader holds it open fails on Windows; neither backend retries, and Windows is untested.
- `matlab -batch` cannot record its own cancellation (ADR 0005), and neither can Python on `SIGKILL`.
- Progress is reported from the right-hand side's evaluation times, so implicit methods can report a time slightly ahead of the last accepted step.
- The hub evaluates expressions on a stored result (`hub/results.py`) with the Python backend, even for MATLAB's runs. It can't show white noise, or expressions of a sweep's samples.
- Saving an animation records the page's canvas in real time, so it takes as long as the video lasts, and needs a browser with `MediaRecorder`. It has only been exercised with a stand-in for the recorder.
- The hub stops its runs when it exits normally. If it is killed, its runs carry on and a new hub shows them as cancelled until they finish.
- The hub runs MATLAB only from a checkout of this repository (it adds `matlab/` to MATLAB's path); a packaged install has no MATLAB code yet.
- The launch scripts run the hub from a checkout of this repository, as the package isn't published. The launch scripts and installers (ADR 0020) have been tried on macOS only, with PowerShell 7 there for the Windows ones. CI runs the installers, uninstallers and launch scripts on all three systems, but the prompts, the shortcuts and installing uv on a clean machine are untested. The macOS app hasn't been opened on a clean machine. On Windows, closing the hub's window may not stop its runs, as only Ctrl-C is handled there.
- The hub's front end has no automated tests in a real browser. Choosing an image (its conversion to PNG on a canvas) and the look of the Domain, Images and Randomness panels are unchecked.
- An image with transparent pixels loses their colour when it is chosen in the hub, as a canvas stores colours multiplied by alpha.
- The hub shows a species as its value outside a mask, rather than leaving the outside blank.
- The hub's equations show the system only, not the initial and boundary conditions. Its checks use the Python backend, so an expression MATLAB can't handle is only found when MATLAB runs. Errors found by evaluating an expression (rather than parsing it) are shown for the spec as a whole, not beside their field.
- The hub typesets names with SymPy, which reads suffixes as modifiers: `u__2` appears as $u^2$ and `xhat` as $\hat{x}$. Products written number-last show that way (`u 0.5`).
- The hub's sweep pages (ADR 0012) have been exercised only in a simulated browser, so their look is unchecked.
- A sweep's measures are fixed when it starts. Expressions of the final states could be evaluated afterwards without solving again.
- The hub's sweeps use equally spaced values only. Scripts can give any list.
- MATLAB reports a parallel sweep's progress in batches, of a fiftieth of the runs or more, and its time estimate in the hub ignores the Parallel Computing Toolbox.
- MATLAB sweeps may fail on a thread-based pool (`parpool("Threads")`), whose workers might not support HDF5 files. A process-based pool, the default, should work.
- A Julia sweep runs in one process, so running out of memory in one run stops them all. Resuming it solves the rest.
- Cancelling a sweep loses the samples in progress, which resuming solves again.
- Cancelling a run on Windows uses `taskkill /T`; Windows is untested.
- The hub chooses free ports from 8737, but the website tries only the port it last learnt from `?hubPort=` (default 8737). A hub on another port needs its Simulator button pressed once.
- The hub has no graphical editor for drawing a domain, which is given by an expression instead.
- The hub's editor can change a model's species, parameters, substitutions, domain and mask (ADR 0014), but can't switch a diffusion coefficient between isotropic and anisotropic, or edit a parameter's range.

## CI

- `ci.yml` runs on both `push` and `pull_request`, so PR branches run twice.

## Environment

- iCloud Drive syncs `~/Documents`, which causes hidden `.pth` files, "name 2.json" copies and slow cold reads. See the iCloud section of `CLAUDE.md`.
