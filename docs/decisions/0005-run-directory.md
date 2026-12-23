# 0005: The run directory as the contract between front ends and backends

**Status:** accepted (17 December 2026)

## Context

The hub (ADR 0006) must drive Python, MATLAB and later Julia in the same way, show progress while a solve runs, and read the results without knowing which language produced them. Users also need to run models without the hub: in batch jobs, on HPC, or to archive a simulation alongside a paper.

## Decision

A run is a directory. Whoever starts the run (the hub, a script or a person) writes `spec.json` and `run.json`, then calls the backend with the directory as its only argument:

```
python -m visualpde_research run <dir>
matlab -batch "addpath('<repo>/matlab'); visualpdeResearch.run('<dir>')"
julia --project=<repo>/julia/app <repo>/julia/app/main.jl run <dir>
```

The backend writes everything else.

| File | Written by | Contents |
| --- | --- | --- |
| `spec.json` | caller | The problem, as in `spec/`. |
| `run.json` | caller | `{"backend", "spacing"?, "gridType"?, "space"?, "method"?, "tEnd"?, "outputTimes"?, "rtol"?, "atol"?, "dt"?, "parameters"?, "seed"?, "quantities"?, "fields"?}`. Omitted keys, and keys whose value is `null` or `[]`, fall back to the spec's hints, then the backend's defaults (ADR 0001: overrides win). `gridType` is `vertex` (the default) or `web` (ADR 0007), and `space` is `finiteDifference` (the default) or `spectral` (ADR 0013). The methods `BDF` and `RK45`, `ETDRK4` (ADR 0013), and the web's `forwardEuler`, `adamsBashforth2`, `midpoint` and `rungeKutta4` (ADR 0007), mean the same in every backend; other names are backend-specific. The last four serve sweeps (ADR 0012): `parameters` replaces the values of some of the spec's parameters and `seed` its random seed, `quantities` lists numbers to compute at every output time, and `"fields": "final"` stores only the final state. |
| `status.json` | backend | `{"state": "running" \| "done" \| "failed", "error"?: string}`. Written first as `running`, last as `done` or `failed`. |
| `progress.jsonl` | backend | One JSON object per line, appended: `{"t", "fraction", "wallTime", "message"?}`, where `fraction` is $(t - t_0)/(t_\mathrm{end} - t_0)$. At most a few lines per second. |
| `result.h5` | backend | The solution (below). Written only on success. |
| `log.txt` | caller | The backend's stdout and stderr. |

`result.h5` holds, with shapes as a row-major reader (h5py) sees them:

- `/t` of shape `[nt]`, and `/x`, `/y`, `/z` (as many as the dimension) of shape `[nx]`, `[ny]`, `[nz]`;
- `/species/<name>` of shape `[nt, (nz,) (ny,) nx]`, one dataset per species;
- `/quantities/t` and `/quantities/<name>` of shape `[nt]`, if `run.json` asks for quantities. These cover every output time even when only the final state is stored;
- root attributes `specVersion`, `backend`, `backendVersion`, `method`, `gridType`, `space`, `spacing`, `rtol`, `atol`, `dt` (those that apply) and `wallTime`. Strings and numbers; `spacing` has one entry per dimension. Readers must accept a number stored as an array of one element, which is how MATLAB writes them.

MATLAB and Julia are column-major, so they write `/species/<name>` as an array of size `[nx, ny, nt]`, which row-major readers see as `[nt, ny, nx]`.

A backend exits with status 0 exactly when `status.json` says `done`. A backend that is killed cannot always record it, so a caller that sees the process end while `status.json` still says `running` treats the run as cancelled.

Backends write each file beside its target and rename it into place, so a reader never sees a partial file. Readers open, read and close: on Windows a file held open cannot be replaced.

## Rationale

- One protocol for every language: adding a backend means implementing `run(<dir>)`, nothing in the hub.
- Files, not sockets: no ports or library bindings that vary across operating systems and MATLAB releases, and a run can be inspected, copied or rerun by hand.
- HDF5 is read and written natively by MATLAB, and by maintained libraries in Python and Julia. It handles large arrays, partial reads (one time slice for the viewer) and metadata. This settles the storage question in ADR 0001.

## Consequences

- The Python package depends on `h5py`.
- Cross-backend tests reduce to running two backends on one directory's inputs and comparing `result.h5` files.
- The layout is versioned with the spec: a breaking change to it needs a spec minor version.
