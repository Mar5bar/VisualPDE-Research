# Getting started

The hub is a page in your browser, served by a small program on your own computer. It runs models exported from [VisualPDE](https://visualpde.com) with any of the research backends, shows their progress, and plots the results. Your models and results stay on your computer.

## Opening the hub

- **macOS:** double-click *Open VisualPDE Research* in `Applications/VisualPDE Research` in your home folder.
- **Windows:** choose *VisualPDE Research* from the Start menu.
- **Linux:** choose *VisualPDE Research* from your applications.

From a clone of the repository, run `scripts/launch.sh`, or `powershell -ExecutionPolicy Bypass -File scripts\launch.ps1` on Windows.

The hub opens in your browser. Keep the terminal open while you use it; closing it, or pressing Ctrl-C, stops the hub and any runs still going.

The hub tells you when there is a newer version, and gives you the command that updates it. Your runs and settings are kept. To stop it looking, use **Settings → Updates**.

To uninstall VisualPDE Research, use the command under **Settings → Uninstall**. It keeps your runs, and any files that you added to the installed folder, and asks whether to remove your settings. It leaves uv, which other programs may use, and says how to remove it.

## Solving large problems faster

The Python backend solves large problems about twice as fast if Numba is installed, which takes about 150 MB. The installer offers it, and you can add it at any time with **Settings → Install Numba**. To remove it, run the installer again and answer no.

## If you use uv

From a clone, you can also run `uv run --project python visualpde-research hub`.

## Your runs

The first time, the hub asks where to keep your runs. The default is a folder called *VisualPDE Research* in your home folder.

## Making a run

To see what the hub does before setting up a model of your own, press **Open an example** under **New run**. It opens VisualPDE's default model, the Gray–Scott equations, seeded with five spots that open into rings. Press **Start run**; it takes a few seconds with the Python backend. Then try **Check convergence** on the result. Its default runs, at double and half the spacing, take under a minute, and show that the rings' squarish shapes come largely from the grid: they become rounder as it is refined.

1. Choose a model. VisualPDE's own examples are in the `fixtures/presets` folder of your copy of VisualPDE Research, named as in their web addresses: `visualpde.com/sim/?preset=GrayScott` is `GrayScott.json`. Drop one onto **New run**, or press **Start from a blank model** and type in your own. Sending a model here straight from VisualPDE is on its way.
2. Give it an **end time** and something to start from. Simulations on VisualPDE run until you stop them, and many wait for you to click before anything happens. The hub can't click for you, so it tells you if a model starts the same everywhere, and offers to add a smooth bump.
3. Change anything you like: parameters, reactions, initial and boundary conditions, diffusion, and the numerical settings. If the model reads images (`I_S` or `I_T`), choose any it lacks under **Images**. The equations update as you type, and mistakes are pointed out as you go, mostly beside the field they are in.
4. Choose a backend and press **Start run**.

### Changing a model, or starting your own

**Start from a blank model**, under **New run**, gives you a single diffusing species to build on. In any model you can:

- **rename** a species, parameter or substitution by clicking its name. Every expression that uses it changes too;
- **add** parts with the buttons below each list, and **remove** them with ×. Expressions that still use something you removed are marked, so that you can decide what replaces it;
- change the **domain**: its ends, whether it is 1D or 2D, and whether the model is solved in the whole box or part of it;
- make a species **algebraic**, so that its equation gives its value directly rather than its rate of change.

**Undo** and **Redo** cover every change since you opened the model, except to the numerical settings. **Save as file** keeps a copy that you can share, or drop onto **New run** later.

The run's page shows its progress, and then the solution, which you can play or scrub through in time.

- **Show** chooses a species, or any expression in the model's own language, such as `u^2 + v^2` or `u_x`.
- **Save image** gives the solution at the shown time with axes and a colour scale, **Save animation** gives every time as a video, and **Export current time** gives the values of every variable then, as a CSV file. **Export all values** does so for all the output times: a ZIP archive with a CSV file for each, and `times.csv`, which says when each file is. The video uses one colour scale throughout, and is recorded as it plays, so keep the page in view.
- **Over time** plots the mean, integral or extremes of what is shown. If your model should conserve something, such as its total mass, show it here to see how well the solution does.

**Edit and rerun** opens a copy of a run's model and settings; starting it makes a new run, so earlier results are never changed. To solve the model for many parameter values, see [Sweeps and sensitivity](sweeps.md).

## What a run leaves behind

Each run is a folder in your runs folder, named after the time it started and the model. It holds everything needed to reproduce or reanalyse it:

| File | What it holds |
| --- | --- |
| `spec.json` | The model, exactly as it was solved |
| `run.json` | The numerical choices: backend, spacing, method, end time |
| `result.h5` | The solution, in HDF5, with the grid, the times and the settings used |
| `progress.jsonl`, `status.json` | How far the run got, and whether it finished |
| `log.txt` | Everything the backend printed |

You can open `result.h5` in Python (`visualpde_research.read_result`), MATLAB (`visualpdeResearch.readResult`) or any HDF5 tool.

The hub isn't needed to solve a run folder: `visualpde-research run <folder>` does it in Python, and `visualpdeResearch.run(folder)` in MATLAB. This is handy on a cluster.
