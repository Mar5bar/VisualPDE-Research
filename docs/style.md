# Code style

These rules apply to every backend and to anyone writing code here, human or agent. The aim is code that is clean, efficient and easy to maintain.

## Principles

- Write for a mathematician who knows the numerics but not this codebase.
- Write the least code that does the job clearly. Don't add options, parameters or hooks for needs that don't exist yet.
- An abstraction must earn its place, either by removing real duplication or by naming a real concept (a stencil, a boundary condition). Don't wrap a single library call. Don't write a base class, protocol or factory that has only one implementation. Prefer plain data (spec dicts and structs, dataclasses, arrays) to class hierarchies.
- The backends mirror each other. Keep the same structure and names (up to case convention), so that a change in one is easy to find in the others.
- Vectorise, and use sparse matrices for discrete operators. Profile before optimising anything further.
- Validate at the boundary (loading a spec) and trust internal data after that. Don't check for states that can't happen, and don't catch broad exceptions that hide errors. Error messages say what is wrong and include the offending value.
- No dead or commented-out code. Stubs raise `NotImplementedError` (or `error`) with a short reason. Record deferred work in `docs/known-gaps.md`, not in TODO comments.
- Use the mathematical symbol (`D`, `u`, `dx`) when it matches the documented notation, and a descriptive name otherwise. No `utils`, `helpers`, `manager`, `data` or `info`.

## Comments and docstrings

- Comments explain *why*: a non-obvious choice, a library quirk, the maths. If code needs a comment to say *what* it does, rename or restructure it instead.
- Keep comments short: usually one line, rarely more than three. No banners or section headers. Don't restate the code or the function name.
- Describe the code as it is. Don't mention its history, the people or agents who wrote it, or the changes made ("now", "new", "updated", "fixed", "as requested"). That belongs in commit messages.
- No filler: "robust", "comprehensive", "seamlessly", "leverage", "note that", "it's important to", "This function…".
- Comments may cite ADRs (`docs/decisions/NNNN`) and sections of `spec/README.md`, but not work packages or the proposal, which mean nothing to users.
- Use British spelling (discretisation, normalised, colour).
- Python: the public API (names in `__all__`) gets [NumPy-style](https://numpydoc.readthedocs.io/en/latest/format.html) docstrings with a one-line summary, then Parameters, Returns and Raises as needed. Private helpers get a single line or nothing.
- MATLAB: package functions start with an H1 line, followed by the usual help text.

## Python

- Start each module with `from __future__ import annotations`. Type-hint every function signature. Use `pathlib` and f-strings.
- Code must pass `ruff format`, `ruff check` and `pyright` cleanly. Lines are at most 100 characters.
- Organise modules by concept (`spec`, `expressions`, `problem`, …). `__all__` defines the public API.
- Tests are plain pytest functions, named for the behaviour they check. Test behaviour, not implementation. Drive tests from the fixtures (ADR 0004). Don't mock our own code.

## MATLAB

- Package functions live in `+visualpdeResearch`. Validate inputs with `arguments` blocks. Error identifiers have the form `visualpdeResearch:<topic>`. Local functions go at the end of the file.
- Vectorise. Don't use `eval`.
- The code must have no Code Analyzer issues (`CodeAnalyzerTest` checks this). Suppress a warning with `%#ok<...>` only on the line concerned, and give a reason if it isn't obvious.
- Tests are `matlab.unittest` classes that mirror the Python tests.

## Julia

- Follow the [Julia style guide](https://docs.julialang.org/en/v1/manual/style-guide/), and format with JuliaFormatter (`julia/.JuliaFormatter.toml`). Lines are at most 100 characters.
- Exported names get docstrings that start with the signature, then list the arguments or fields. Private helpers get a single line or nothing.
- The package must work without the rest of the repository (ADR 0017), so its tests and examples use no files outside `julia/`.
- In code that runs at every step, work in place and allocate nothing that grows with the grid.
- Tests mirror the Python tests, one file per topic.
