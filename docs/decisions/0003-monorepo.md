# 0003: One repository for the spec and all language backends

**Status:** accepted (17 December 2026)

## Decision

The spec, the fixtures, the docs and the `python/`, `matlab/` and (later) `julia/` implementations live in one repository. The VisualPDE website remains a separate repository, and its only coupling to this one is the converter and the fixture dump script.

## Rationale

- A spec change, its fixtures and every backend's adaptation land in one commit and pass one CI run.
- The docs and examples are shared across languages, as the API (ADR 0001) intends.
- Each backend can still be packaged separately (PyPI, MATLAB File Exchange/Toolbox, Julia General) from its own subdirectory.
