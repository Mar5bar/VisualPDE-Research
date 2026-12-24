# Troubleshooting

## The page says to open the hub from the address it printed

The hub only answers the page it opened itself. Open the address printed in the terminal (it ends in `#token=…`) instead of typing the hub's address by hand.

## A model comes from a newer version of VisualPDE

VisualPDE.com can change before your copy of the hub does. Close the hub, run the command that the message gives, and open the model again.

## No free port

The hub uses the first free port from 8737 to 8746. If they are all taken, choose another with `--port`, for example `sh scripts/launch.sh --port 9000` in the installed folder.

## A run failed

The run's page shows the error. The full output of the backend is in `log.txt` in the run's folder. If MATLAB fails to start, check that it opens normally and that its licence is current.

## A Julia run doesn't seem to start

The first Julia run on a computer sets up its packages, which takes several minutes and needs an internet connection. The run's log says when this is happening. If it was interrupted, start the run again.

## A run is taking too long

Press **Cancel**. A finer grid or an explicit method on a stiff problem are the usual causes: see [Numerical choices](numerics.md).

## Installing uv fails

The installer downloads uv from `astral.sh`, and uv then downloads Python and the hub's packages. Behind a firewall or proxy, set `HTTPS_PROXY` before running it, or install uv by another route from [its documentation](https://docs.astral.sh/uv/getting-started/installation/).

## `import visualpde_research` fails in a folder synced by iCloud

On macOS, iCloud Drive can mark files in a synced folder as hidden, and Python then ignores the files that make the package importable. The launch script works around this. For your own scripts, run `chflags -R nohidden python/.venv` in the repository, or set `PYTHONPATH` to its `python/src` folder.
