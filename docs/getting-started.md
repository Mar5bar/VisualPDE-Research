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

1. **Get the code.** On [the GitHub page](https://github.com/Mar5bar/VisualPDE-Research), choose **Code → Download ZIP** and unzip it. If you use git, clone it instead:

   ```bash
   git clone https://github.com/Mar5bar/VisualPDE-Research.git
   ```

2. **Open the hub** by running the launch script.

   On macOS or Linux, open a terminal in the unzipped folder and type:

   ```bash
   sh scripts/launch.sh
   ```

   On Windows, open PowerShell in that folder and type:

   ```powershell
   powershell -ExecutionPolicy Bypass -File scripts\launch.ps1
   ```

The first time, the script offers to install [uv](https://docs.astral.sh/uv/), a small tool that fetches Python and everything else the hub needs. It doesn't change any Python that you already have. The hub then opens in your browser, and asks where to keep your results.

Keep the terminal open whilst you use the hub. Closing it stops the hub, and any runs that haven't finished.

**MATLAB and Julia are optional.** If you have either, the hub normally finds it for you, and you can choose which to use for each run. The Julia backend is still being built, and its first run takes several minutes to set up.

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

**Start from a VisualPDE example.** The `fixtures/presets` folder holds the website's built-in examples. The names match: the simulation at `visualpde.com/sim/?preset=GrayScott` is the file `GrayScott.json`. Drop the file onto **New run**, and check two things before you start:

- **The end time.** Simulations on the website run until you stop them, so you need to choose when to finish.
- **The initial condition.** Many website examples start out blank, and wait for you to click. The hub can't click for you, so it warns you when nothing would happen, and offers to add a smooth bump in the middle. Try it with `GrayScott.json` and an end time of 3000: press **Add a bump to u**, then **Start run**.

Some examples use features that aren't supported yet, or need an image that you must supply. The hub tells you if so.

**Type in your own model.** Press **Start from a blank model**, and write the equations just as you would on VisualPDE. The hub uses the same notation, such as `u^2*v` and `u_x`.

## Where next?

- **Explore the parameters.** From a finished run, you can solve the model for many parameter values, and measure how sensitive it is to each.
- **Read the help.** Press **Help** in the hub for explanations of the methods, the error checks, and sweeps, along with solutions to common problems.
- **Find your results.** Each run is a folder with the model, the settings, and the solution in a standard format (HDF5), ready to archive alongside a paper.
- **Use a script.** This solves a similar model from Python, if you save it as `first.py` in the main folder and type `uv run --project python python first.py`:

  ```python
  import visualpde_research as vr

  spec = vr.load_spec("spec/examples/gray-scott-2d.json")
  ode = vr.discretise(vr.Problem(spec))
  solution = vr.solve(ode)
  print(solution.fields["v"][-1].max())
  ```

  and this does the same in MATLAB, from the main folder:

  ```matlab
  addpath("matlab")
  spec = visualpdeResearch.loadSpec("spec/examples/gray-scott-2d.json");
  ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec));
  solution = visualpdeResearch.solve(ode);
  max(solution.fields.v(:, :, end), [], "all")
  ```

Above all, keep going back to [VisualPDE](https://visualpde.com). It is still the quickest way to build intuition and find something interesting. VisualPDE Research is there for when you want to be sure.
