# Getting started with VisualPDE Research

[VisualPDE.com](https://visualpde.com) lets anyone explore partial differential equations in their browser. You pick a model, click to disturb it, change a parameter, and immediately see what happens. It has over 80,000 users, and more than 35 papers have cited it.

**VisualPDE Research is for what comes next**: turning something you spotted in the browser into a result that you can rely on.

## Why have both?

VisualPDE is fast because it makes compromises. It uses simple methods with a fixed time step, in single precision, and doesn't estimate its own error. That is ideal for exploring, but suppose that you've found an interesting pattern. Is it really a solution of your equations, or did the grid create it? Would it survive a slightly different parameter?

VisualPDE Research takes the same model and helps you to answer those questions:

| On VisualPDE.com you can… | With VisualPDE Research you can… |
| --- | --- |
| explore a model live, and change it as it runs | solve it with established methods that control their error |
| see roughly what a model does | measure the error from the grid and from the time stepping |
| try one parameter value after another | sweep over many at once, and find which parameters matter most |
| share a link to a simulation | save the model, the settings, and the results, so that others can reproduce them |

We also want you to understand the numerics, not just run them. The tools explain what each choice does, and what the results do and don't tell you, using your own model as the example.

You don't need to write any code. Everything happens in **the hub**, a page in your browser that looks like VisualPDE but runs on your own computer. If you do write code, the same models run from Python, MATLAB and Julia scripts.

> **VisualPDE Research is in early development.** Expect changes, and please [tell us](https://github.com/Mar5bar/VisualPDE-Research/issues) about anything that goes wrong or doesn't make sense.

## Install it

On macOS or Linux, open a terminal (on a Mac, the Terminal app), paste this and press Enter:

```bash
curl -LsSf https://raw.githubusercontent.com/Mar5bar/VisualPDE-Research/main/scripts/install.sh | sh
```

On Windows, do the same in PowerShell:

```powershell
powershell -ExecutionPolicy Bypass -c "irm https://raw.githubusercontent.com/Mar5bar/VisualPDE-Research/main/scripts/install.ps1 | iex"
```

The installer asks before each optional step:

- **uv.** [uv](https://docs.astral.sh/uv/) is a small tool that fetches Python and everything else the hub needs. If you don't have it, the installer needs your permission to install it. It doesn't change any Python that you already have.
- **Numba.** This makes solving large problems in Python about twice as fast, and takes about 150 MB. If you aren't sure, you can say no and add it later: press **Settings** in the hub, then **Install Numba**.

**To open the hub,** open *VisualPDE Research* from your Applications folder or with Spotlight (macOS), or choose *VisualPDE Research* from the Start menu (Windows) or your applications (Linux). It opens in your browser, and asks where to keep your results. If you close its tab, do the same again to bring it back.

**To update,** close the hub and run the same command again. The hub tells you when there is a newer version. Your runs and settings are kept, and so are any files that you added to the installed folder. Changes that you made to its own files are not.

**To uninstall,** press **Settings** in the hub and look under **Uninstall**, which gives you a command to run. Your runs are kept.

Keep the terminal open whilst you use the hub. Closing it stops the hub, and any runs that haven't finished.

**If you use git,** you can clone the repository instead, open the hub with `sh scripts/launch.sh` (or `powershell -ExecutionPolicy Bypass -File scripts\launch.ps1` on Windows), and update with `git pull`.

**MATLAB and Julia are optional.** If you have either, the hub normally finds it for you, and you can choose which to use for each run. The first Julia run takes several minutes to set up.

## Your first run

We'll start with the Gray–Scott model, in which two reacting chemicals form patterns. You can see it live [on VisualPDE](https://visualpde.com/sim/?preset=GrayScott): click anywhere to set it off.

1. In the hub, press **Open an example**. The equations appear at the top, with everything that you can change below them.
2. Press **Start run**. It takes a few seconds.
3. Press **Play**. Five spots open into rings, which turn into squares and then into something like a four-leaf clover.

So far, this is much like VisualPDE. Now for the new part: should we believe it? Curiously, nothing in the equations prefers squares…

4. Under **Error in time**, press **Check the error in time**. The hub solves the model again with stricter settings, and compares the two. The error is about one part in a million, so the time stepping isn't to blame.
5. Under **Convergence**, press **Check convergence**. The hub solves the model again on a coarser grid and a finer one, which takes about a minute.

This time, the pictures don't match. Here is the end of the run on each grid, with the spacing halved each time (1, 0.5, and 0.25):

![Five shapes on each of three grids: spiky squares on the coarsest, four-leaf clovers on the middle one, and rounder, gently rippled rings on the finest.](images/gray-scott-grids.png)

The finer the grid, the rounder the rings. The squares and clovers owe their shape to the grid, not to the chemistry! The middle picture uses the website's own spacing, and even the finest grid isn't fine enough to settle the details. That is hard to spot whilst exploring, but well worth knowing before you publish a figure.

## Bring a model from VisualPDE

Exporting your own model straight from VisualPDE.com is **on its way**, but isn't available on the website yet. Until then, there are two ways to begin.

**Start from a VisualPDE example.** The `fixtures/presets` folder, inside the folder that the installer names, holds the website's built-in examples. The names match: the simulation at `visualpde.com/sim/?preset=GrayScott` is the file `GrayScott.json`. Drop the file onto **New run**, and check two things before you start:

- **The end time.** Simulations on the website run until you stop them, so you need to choose when to finish.
- **The initial condition.** Many website examples start out blank, and wait for you to click. The hub can't click for you, so it warns you when nothing would happen, and offers to add a smooth bump in the middle. Try it with `GrayScott.json` and an end time of 3000: press **Add a bump to u**, then **Start run**.

Some examples use features that aren't supported yet, or need an image that you must supply. The hub tells you if so.

**Type in your own model.** Press **Start from a blank model**, and write the equations just as you would on VisualPDE. The hub uses the same notation, such as `u^2*v` and `u_x`.

## Where next?

- **Explore the parameters.** From a finished run, you can solve the model for many parameter values, and measure how sensitive it is to each.
- **Read the help.** Press **Help** in the hub for explanations of the methods, the error checks, and sweeps, along with solutions to common problems.
- **Find your results.** Each run is a folder with the model, the settings, and the solution in a standard format (HDF5), ready to archive alongside a paper.
- **Use a script.** This solves a similar model from Python, if you save it as `first.py` in the installed folder and, from there, type `uv run --project python python first.py`:

  ```python
  import visualpde_research as vr

  spec = vr.load_spec("spec/examples/gray-scott-2d.json")
  ode = vr.discretise(vr.Problem(spec))
  solution = vr.solve(ode)
  print(solution.fields["v"][-1].max())
  ```

  and this does the same in MATLAB, from the installed folder:

  ```matlab
  addpath("matlab")
  spec = visualpdeResearch.loadSpec("spec/examples/gray-scott-2d.json");
  ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec));
  solution = visualpdeResearch.solve(ode);
  max(solution.fields.v(:, :, end), [], "all")
  ```

Above all, keep going back to [VisualPDE](https://visualpde.com). It is still the quickest way to build intuition and find something interesting. VisualPDE Research is there for when you want to be sure.
