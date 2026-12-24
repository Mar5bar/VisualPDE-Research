# visualpde-research (Python)

The Python implementation of VisualPDE Research.

```
cd python
uv sync
uv run pytest
uv run ruff format --check
uv run ruff check
uv run pyright
```

See `../docs/style.md` for the code style.

The extra `fast` installs [Numba](https://numba.pydata.org), which makes solving large problems about twice as fast (`../docs/decisions/0019-optimisation.md`). It is used whenever it is installed, and `uv sync` includes it. Without it, the results are the same but for rounding.

If `import visualpde_research` fails outside pytest on macOS, see the iCloud note in `../CLAUDE.md`.

The package loads and validates specs, discretises 1D and 2D box problems by second-order finite differences, and integrates them with SciPy or forward Euler, following the API in `../docs/decisions/0001-api-shape.md`. `visualpde-research run <dir>` solves a run directory (`../docs/decisions/0005-run-directory.md`). `visualpde-research hub` opens the hub (`../docs/decisions/0006-hub.md`), a local web page from which to edit a model, start runs on any backend, watch their progress and view the results.

A sweep solves a model for many parameter values, and compares the solutions by measures that you choose (`../docs/decisions/0012-parameter-sweeps.md`):

```python
import visualpde_research as vr

spec = vr.load_spec("spec.json")
samples = vr.grid_samples({"a": [0.03, 0.037], "b": [0.055, 0.06, 0.065]})
# or, for sensitivity indices (needs the "sensitivity" extra):
samples = vr.sensitivity_samples({"a": (0.03, 0.04), "b": (0.055, 0.065)}, method="sobol", n=256)
measures = {"pattern": {"expression": "v", "reduce": "std"}}
vr.write_sweep("my-sweep", spec, samples, measures, {"spacing": 1})
vr.run_sweep("my-sweep")  # or solve it in MATLAB, with visualpdeResearch.sweep

sweep = vr.read_sweep("my-sweep")
indices = vr.sensitivity_indices(sweep, sweep.measure("pattern", when="mean"))
```

`sensitivity_indices` takes any array with a number per run, so you can also judge sensitivity by a measure of your own.

`tests/test_run_directory.py::test_python_and_matlab_agree` runs every supported fixture through both backends when MATLAB is installed (found on PATH, in a standard location, or at `$VISUALPDE_RESEARCH_MATLAB`). It takes a few minutes; skip it with `-m "not matlab"`.
