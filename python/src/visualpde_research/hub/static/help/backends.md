# Finding the backends

The hub lists the backends it has found under **Settings**. A backend it can't find appears as *not found* in the list of backends for a new run.

## Python

Python is always available: it is the Python that runs the hub.

## MATLAB

The hub runs each MATLAB job with `matlab -batch`, so you need a licensed MATLAB installation; no toolboxes are required. If you give a path under **Settings → MATLAB executable**, the hub uses that and nothing else. Otherwise it looks for:

1. A `matlab` command on your `PATH`.
2. The newest release in the standard place for your system:
   - macOS: `/Applications/MATLAB_R20xx.app`
   - Windows: `C:\Program Files\MATLAB\R20xx`
   - Linux: `/usr/local/MATLAB/R20xx`

If MATLAB is somewhere else, give its location under **Settings → MATLAB executable**. On macOS you can give the application itself (`/Applications/MATLAB_R2025b.app`); elsewhere, give the `matlab` program inside its `bin` folder, such as `C:\Program Files\MATLAB\R2025b\bin\matlab.exe`.

MATLAB takes a while to start, so a short MATLAB run spends most of its time starting up.

## Julia

The Julia backend is still being built. It solves the same models as Python, with finite differences. It can't yet use spectral methods, ETDRK4 or the symplectic method.

You need Julia 1.10 or later, from [julialang.org](https://julialang.org/downloads/). If you give a path under **Settings → Julia executable**, the hub uses that and nothing else. Otherwise it looks for:

1. A `julia` command on your `PATH`.
2. The one that Julia's installer, juliaup, puts in `.juliaup/bin` in your home folder.
3. The newest version in the standard place for your system, such as `/Applications/Julia-1.12.app` on macOS.

**The first run takes several minutes,** as Julia downloads and compiles the packages it needs. The run's log says so. After that, a run takes a second or two to start, or about four with BDF, so Julia suits long runs best.
