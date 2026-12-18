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

If `import visualpde_research` fails outside pytest on macOS, see the iCloud note in `../CLAUDE.md`.

The package loads and validates specs, discretises 1D and 2D box problems by second-order finite differences, and integrates them with SciPy or forward Euler, following the API in `../docs/decisions/0001-api-shape.md`. `visualpde-research run <dir>` solves a run directory (`../docs/decisions/0005-run-directory.md`). `visualpde-research hub` opens the hub (`../docs/decisions/0006-hub.md`), a local web page from which to edit a model, start runs on any backend, watch their progress and view the results.

`tests/test_run_directory.py::test_python_and_matlab_agree` runs every supported fixture through both backends when MATLAB is installed (found on PATH, in a standard location, or at `$VISUALPDE_RESEARCH_MATLAB`). It takes a few minutes; skip it with `-m "not matlab"`.
