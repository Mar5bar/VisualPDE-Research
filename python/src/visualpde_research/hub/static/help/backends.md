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

A Julia backend is planned.
