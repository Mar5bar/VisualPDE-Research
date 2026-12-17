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

The package loads and validates specs, discretises 1D and 2D box problems by second-order finite differences, and integrates them with SciPy or forward Euler, following the API in `../docs/decisions/0001-api-shape.md`.
